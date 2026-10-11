"""
CELL-RESET v8.0
================

Phase 3 (DEF-006/GRN-004): prunes the dense Gate D GRN, compares
pruning-parameter sensitivity, evaluates regulator-ranking stability
before/after pruning, and re-scores discovery-stage candidates with
the DEF-034 evidence-wiring fix applied. Reads the original
`grn_network_edges.csv` (never modified). Writes:

  - results/reports/grn/grn_network_edges_pruned_top20.csv  (new, pruned network)
  - results/reports/grn/grn_pruning_report_2026-10-11.json  (full machine-readable report)

Usage: python scripts/run_grn_pruning_analysis.py
"""

from __future__ import annotations

import json
import logging

import pandas as pd
from scipy.stats import spearmanr

from cellreset.constants import RESULTS_DIR
from cellreset.grn.candidate_scoring import score_candidates
from cellreset.grn.network_qc import summarize_network
from cellreset.grn.priority_targets import build_priority_target_genes
from cellreset.grn.pruning import prune_percentile_per_target, prune_top_k_per_target
from cellreset.grn.types import PruningConfig
from cellreset.validation.types import TFPanelConfig

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger("grn_pruning_analysis")

GRN_DIR = RESULTS_DIR / "reports" / "grn"
CHOSEN_K = 20
SWEEP_K_VALUES = [10, 15, 20, 30]


def _full_ranking(network: pd.DataFrame) -> dict[str, dict]:
    """Full (not top-N-truncated) regulator -> {rank, summed_importance, n_targets} mapping."""
    n_regulators = int(network["TF"].nunique())
    qc = summarize_network(network, top_n=n_regulators)
    return {
        entry["TF"]: {"rank": i + 1, "summed_importance": entry["summed_importance"], "n_targets": entry["n_targets"]}
        for i, entry in enumerate(qc["top_regulators_by_summed_importance"])
    }, qc


def _rank_comparison(before: dict[str, dict], after: dict[str, dict], top_n: int = 30) -> dict:
    common = sorted(set(before) & set(after))
    before_ranks = [before[tf]["rank"] for tf in common]
    after_ranks = [after[tf]["rank"] for tf in common]
    rho, pval = spearmanr(before_ranks, after_ranks) if len(common) > 1 else (None, None)

    top_before = {tf for tf, v in before.items() if v["rank"] <= top_n}
    top_after = {tf for tf, v in after.items() if v["rank"] <= top_n}

    return {
        "n_regulators_common_to_both": len(common),
        "n_regulators_only_before": len(set(before) - set(after)),
        "n_regulators_only_after": len(set(after) - set(before)),
        "spearman_rho_full_ranking": rho,
        "spearman_pvalue": pval,
        f"top_{top_n}_overlap_count": len(top_before & top_after),
        f"top_{top_n}_overlap_fraction": len(top_before & top_after) / top_n,
        f"top_{top_n}_dropped_out": sorted(top_before - top_after),
        f"top_{top_n}_newly_entered": sorted(top_after - top_before),
    }


def _concentration_check(ranking: dict[str, dict], top_n: int = 15) -> dict:
    ranked = sorted(ranking.items(), key=lambda kv: kv[1]["rank"])[:top_n]
    values = [v["summed_importance"] for _, v in ranked]
    total = sum(values)
    return {
        "top_1_share_of_top_n_summed_importance": values[0] / total if total else None,
        "top_3_share_of_top_n_summed_importance": sum(values[:3]) / total if total else None,
        f"top_{top_n}_total_summed_importance": total,
    }


def main() -> None:
    network_path = GRN_DIR / "grn_network_edges.csv"
    network = pd.read_csv(network_path)
    logger.info("Loaded original (unpruned) network: %d edges", len(network))

    baseline_ranking, baseline_qc = _full_ranking(network)
    logger.info("Baseline: %d regulators, %d targets, median out-degree %.0f",
                baseline_qc["n_unique_regulators"], baseline_qc["n_unique_targets"],
                baseline_qc["regulator_out_degree_distribution"]["median"])

    # 1. Parameter-sensitivity sweep across K.
    sweep_results = {}
    pruned_networks = {}
    for k in SWEEP_K_VALUES:
        pruned_k, meta_k = prune_top_k_per_target(network, PruningConfig(top_k_per_target=k))
        ranking_k, qc_k = _full_ranking(pruned_k)
        pruned_networks[k] = (pruned_k, meta_k, ranking_k, qc_k)
        sweep_results[k] = {
            "pruning_metadata": meta_k,
            "network_qc": {kk: vv for kk, vv in qc_k.items() if kk != "top_regulators_by_summed_importance"},
            "rank_comparison_vs_baseline": _rank_comparison(baseline_ranking, ranking_k),
            "hes6_rank": ranking_k.get("HES6", {}).get("rank"),
            "concentration_top15": _concentration_check(ranking_k, top_n=15),
        }
        logger.info("K=%d: %d edges (%.1f%% retained), HES6 rank=%s, top30 overlap vs baseline=%s",
                     k, meta_k["n_edges_after_pruning"], meta_k["pct_edges_retained"],
                     sweep_results[k]["hes6_rank"], sweep_results[k]["rank_comparison_vs_baseline"]["top_30_overlap_count"])

    # 2. Chosen network (K=20) -- cross-method robustness check against a different pruning philosophy.
    chosen_pruned, chosen_meta, chosen_ranking, chosen_qc = pruned_networks[CHOSEN_K]
    percentile_pruned, percentile_meta = prune_percentile_per_target(network, percentile=90.0)
    percentile_ranking, percentile_qc = _full_ranking(percentile_pruned)
    cross_method_comparison = _rank_comparison(chosen_ranking, percentile_ranking)
    logger.info("Cross-method (top-%d-per-target vs. 90th-percentile-per-target) top-30 overlap: %s",
                 CHOSEN_K, cross_method_comparison["top_30_overlap_count"])

    # 3. Re-score candidates on the chosen pruned network with the DEF-034 evidence-wiring fix.
    priority_genes, provenance = build_priority_target_genes()
    by_source = provenance.get("gene_sets_by_source", {})
    de_evidence_genes = set(by_source.get("cluster5_vs_7_pseudobulk_de_top", []))
    trajectory_evidence_genes = set(by_source.get("trajectory_associated_genes", []))
    sclc_priority_tfs = set(TFPanelConfig().sclc_priority_tfs)

    chosen_qc_top30 = summarize_network(chosen_pruned, top_n=30)
    candidates_pruned = score_candidates(
        chosen_pruned, chosen_qc_top30,
        de_evidence_genes=de_evidence_genes, trajectory_evidence_genes=trajectory_evidence_genes,
        sclc_priority_tfs=sclc_priority_tfs, top_n=30,
    )

    # 4. Persist pruned network + full report.
    pruned_network_path = GRN_DIR / f"grn_network_edges_pruned_top{CHOSEN_K}.csv"
    chosen_pruned.to_csv(pruned_network_path, index=False)
    logger.info("Wrote pruned network (%d edges) to %s", len(chosen_pruned), pruned_network_path)

    report = {
        "chosen_method": "top_k_per_target", "chosen_k": CHOSEN_K,
        "baseline_network_qc": {k: v for k, v in baseline_qc.items() if k != "top_regulators_by_summed_importance"},
        "baseline_top_30_regulators": list(baseline_ranking.items())[:30],
        "parameter_sensitivity_sweep": sweep_results,
        "chosen_network_pruning_metadata": chosen_meta,
        "chosen_network_top_30_regulators_after_pruning": sorted(chosen_ranking.items(), key=lambda kv: kv[1]["rank"])[:30],
        "cross_method_robustness_check": {
            "alternative_method": "percentile_per_target (90th percentile)",
            "alternative_pruning_metadata": percentile_meta,
            "comparison_vs_chosen_method": cross_method_comparison,
            "what_this_addresses": (
                "Whether the top-ranked regulators are an artifact of the specific top-K-per-target "
                "selection rule, by comparing against a differently-shaped selection rule (percentile "
                "threshold, which allows variable retained-count per target) applied to the SAME fitted "
                "network edges."
            ),
            "what_this_does_not_address": (
                "Whether the underlying ExtraTrees fit itself (the edge weights, before any pruning "
                "rule is applied) is stable under a different random seed or cell/gene resampling -- "
                "see the separate seed=1 refit check (run_grn_refit_stability_check.py) for that."
            ),
        },
        "hes6_rank_before_pruning": baseline_ranking.get("HES6", {}).get("rank"),
        "hes6_rank_after_pruning_chosen_k": chosen_ranking.get("HES6", {}).get("rank"),
        "hes6_rank_after_percentile_pruning": percentile_ranking.get("HES6", {}).get("rank"),
        "concentration_check_chosen_k": _concentration_check(chosen_ranking, top_n=15),
        "rescored_candidates_pruned_network_def034_fixed": candidates_pruned,
        "priority_gene_panel_provenance": provenance,
    }

    report_path = GRN_DIR / "grn_pruning_report_2026-10-11.json"
    with open(report_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, default=str)
    logger.info("Wrote full pruning report to %s", report_path)


if __name__ == "__main__":
    main()
