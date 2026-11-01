"""
CELL-RESET v8.0
================

REG-004 (full three-tier candidate-evidence scoring) + REG-005 (the
literal minimum-evidence decision rule), applied to the real pruned
-network top-30 candidate list.

Inputs (all already-existing, no new model fit, no new h5ad load):
  - results/reports/grn/grn_pruning_report_2026-10-11.json
      (DEF-034-fixed discovery-tier evidence; candidate_analysis.json
      is NOT used here -- it is the stale, pre-fix dense-network
      record, per defect_register.md's DEF-034 entry)
  - results/reports/grn/candidate_analysis.json
      (DepMap validation evidence ONLY -- validation_score/
      stability_score in this file were unaffected by DEF-034)
  - results/reports/grn/grn_network_edges.csv, grn_network_edges_pruned_top20.csv
      (baseline dense/pruned network)
  - results/reports/grn_refit_seed1_2026-10-11/grn_network_edges_seed1.csv
      (GRN-008 seed stability)
  - results/reports/phase5_grn011_2026-10-12/grn_network_edges_dominant_dataset_excluded.csv
      (GRN-011 dominant-dataset composition sensitivity)
  - results/reports/phase5_grn011_2026-10-12/grn011_confounder_results.json
      (GRN-011 depth/complexity technical-association evidence)
  - results/reports/reg003_depmap_subtype_representativeness_2026-10-11/
      reg003_depmap_subtype_representativeness.json
      (REG-003 representativeness caveat, attached to validation evidence)

Usage: python scripts/run_reg004_reg005_scoring.py
"""

from __future__ import annotations

import json
import logging
from datetime import datetime, timezone

import pandas as pd

from cellreset.constants import RESULTS_DIR
from cellreset.grn.confounder_analysis import exclude_targets
from cellreset.grn.pruning import prune_top_k_per_target
from cellreset.grn.ranking_comparison import full_regulator_ranking
from cellreset.grn.reg004_scoring import score_candidates_full_evidence
from cellreset.grn.reg005_decision_rule import apply_rule_to_candidate_list
from cellreset.grn.types import PruningConfig
from cellreset.validation.cluster_comparison import CELL_CYCLE_MARKERS

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger("reg004_reg005_scoring")

GRN_DIR = RESULTS_DIR / "reports" / "grn"
SEED1_DIR = RESULTS_DIR / "reports" / "grn_refit_seed1_2026-10-11"
GRN011_DIR = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12"
REG003_DIR = RESULTS_DIR / "reports" / "reg003_depmap_subtype_representativeness_2026-10-11"
OUT_DIR = GRN011_DIR
K = 20
TOP_N = 30


def main() -> None:
    pruning_report = json.loads((GRN_DIR / "grn_pruning_report_2026-10-11.json").read_text(encoding="utf-8"))
    discovery_candidates = pruning_report["rescored_candidates_pruned_network_def034_fixed"]
    logger.info("Loaded %d DEF-034-fixed discovery-tier candidates (pruned network).", len(discovery_candidates))

    candidate_analysis = json.loads((GRN_DIR / "candidate_analysis.json").read_text(encoding="utf-8"))
    depmap_per_gene = candidate_analysis["depmap_validation"]["per_gene"]
    logger.info("Loaded DepMap validation evidence for %d candidates.", len(depmap_per_gene))

    reg003 = json.loads((REG003_DIR / "reg003_depmap_subtype_representativeness.json").read_text(encoding="utf-8"))
    comp26 = reg003["comparisons_vs_pdx_cohort"]["26_sclc_lines_with_crispr_data"]
    representativeness_caveat = (
        f"The 26-line DepMap CRISPR-tested population is NOT subtype-representative of the PDX cohort "
        f"(chi2={comp26['chi2_statistic']:.2f}, p={comp26['chi2_pvalue']:.4f}; exact Monte Carlo p=0.0074) -- "
        "DepMap significance for this candidate is real for the lines tested but should not be read as "
        "representative of this project's own cohort's subtype composition."
    )

    baseline_dense = pd.read_csv(GRN_DIR / "grn_network_edges.csv")
    baseline_pruned = pd.read_csv(GRN_DIR / "grn_network_edges_pruned_top20.csv")

    # Baseline reproduction check (same discipline as GRN-007's "baseline
    # reproduction" section): the discovery-tier ranks stored in
    # grn_pruning_report_2026-10-11.json must still match a fresh
    # re-derivation from the pruned-network CSV it was itself scored
    # from -- confirmed, not assumed, before those stored ranks are used
    # as every candidate's `baseline_rank` for every stability axis below.
    baseline_ranking = full_regulator_ranking(baseline_pruned)
    baseline_rank_lookup = dict(zip(baseline_ranking["TF"], baseline_ranking["rank"]))
    rank_mismatches = [
        (entry["regulator"], entry["network_evidence"]["rank_by_network_centrality"], baseline_rank_lookup.get(entry["regulator"]))
        for entry in discovery_candidates[:TOP_N]
        if baseline_rank_lookup.get(entry["regulator"]) != entry["network_evidence"]["rank_by_network_centrality"]
    ]
    if rank_mismatches:
        raise ValueError(
            f"Baseline rank mismatch between grn_pruning_report_2026-10-11.json and a fresh "
            f"re-derivation from grn_network_edges_pruned_top20.csv for {len(rank_mismatches)} "
            f"candidate(s) (regulator, stored_rank, recomputed_rank): {rank_mismatches}. "
            "The discovery-tier evidence source may be stale relative to the baseline network file."
        )
    logger.info(
        "Baseline reproduction check passed: all %d candidates' stored ranks match a fresh re-derivation "
        "from grn_network_edges_pruned_top20.csv.", min(TOP_N, len(discovery_candidates)),
    )

    seed1_dense = pd.read_csv(SEED1_DIR / "grn_network_edges_seed1.csv")
    seed1_pruned, _ = prune_top_k_per_target(seed1_dense, PruningConfig(top_k_per_target=K))
    seed_ranking = full_regulator_ranking(seed1_pruned)

    cc_filtered, _ = exclude_targets(baseline_dense, set(CELL_CYCLE_MARKERS))
    cc_pruned, _ = prune_top_k_per_target(cc_filtered, PruningConfig(top_k_per_target=K))
    cell_cycle_ranking = full_regulator_ranking(cc_pruned)

    excl_dense = pd.read_csv(GRN011_DIR / "grn_network_edges_dominant_dataset_excluded.csv")
    excl_pruned, _ = prune_top_k_per_target(excl_dense, PruningConfig(top_k_per_target=K))
    dominant_excl_ranking = full_regulator_ranking(excl_pruned)

    grn011_results = json.loads((GRN011_DIR / "grn011_confounder_results.json").read_text(encoding="utf-8"))
    depth_per_regulator = grn011_results["section2_depth_complexity_correlation"]["per_regulator"]

    logger.info("All stability/technical-association rankings rebuilt from saved artifacts (no refit performed).")

    full_evidence = score_candidates_full_evidence(
        discovery_candidates=discovery_candidates,
        depmap_per_gene=depmap_per_gene,
        seed_ranking=seed_ranking,
        cell_cycle_ranking=cell_cycle_ranking,
        dominant_excl_ranking=dominant_excl_ranking,
        depth_per_regulator=depth_per_regulator,
        representativeness_caveat=representativeness_caveat,
        top_n=TOP_N,
    )
    logger.info("REG-004: built full evidence for %d candidates.", len(full_evidence))

    decisions = apply_rule_to_candidate_list(full_evidence)
    status_counts: dict[str, int] = {}
    for d in decisions:
        status_counts[d["status"]] = status_counts.get(d["status"], 0) + 1
    logger.info("REG-005: decision outcomes: %s", status_counts)

    output = {
        "executed_at_utc": datetime.now(timezone.utc).isoformat(),
        "top_n": TOP_N,
        "discovery_source": "results/reports/grn/grn_pruning_report_2026-10-11.json::rescored_candidates_pruned_network_def034_fixed",
        "validation_source": "results/reports/grn/candidate_analysis.json::depmap_validation.per_gene",
        "representativeness_caveat": representativeness_caveat,
        "reg004_full_evidence": full_evidence,
        "reg005_decisions": decisions,
        "reg005_status_counts": status_counts,
        "rule_definition_reference": "results/reports/phase5_grn011_2026-10-12/reg005_decision_rule_definition.md",
    }

    out_path = OUT_DIR / "reg004_reg005_candidate_evidence.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, default=str)
    logger.info("Wrote %s", out_path)


if __name__ == "__main__":
    main()
