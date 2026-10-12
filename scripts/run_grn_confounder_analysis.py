"""
CELL-RESET v8.0
================

Phase 4A (GRN-007): dissociation-stress confounder sensitivity for the
Phase 3 pruned GRN regulator ranking. All variants operate on the
already-fitted, unmodified `grn_network_edges.csv` -- no model refit
is performed (see `confounder_analysis.py`'s module docstring for why,
and `phase4_grn_confounder_report.md` for the resource evidence).

Baseline: the Phase 3 pruned (K=20) network, reloaded directly from
the preserved artifact (`grn_network_edges_pruned_top20.csv`), not
recomputed -- this is a reproduction check as much as a baseline.

Variants (each re-prunes with the SAME K=20 config as baseline, so
every comparison is against a network pruned the same way):
  1. Stress-regulator exclusion, broad set (19 genes, van den Brink et al. 2017)
  2. Stress-regulator exclusion, narrow set (8 genes, named explicitly in the Phase 4 spec)
  3. Stress-target exclusion, broad set

Usage: python scripts/run_grn_confounder_analysis.py
"""

from __future__ import annotations

import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from cellreset.constants import RESULTS_DIR
from cellreset.grn.confounder_analysis import (
    STRESS_GENE_SET_BROAD, STRESS_GENE_SET_NARROW, exclude_regulators, exclude_targets,
)
from cellreset.grn.pruning import prune_top_k_per_target
from cellreset.grn.ranking_comparison import compare_rankings, full_regulator_ranking, regulator_detail
from cellreset.grn.types import PruningConfig

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger("grn_confounder_analysis")

GRN_DIR = RESULTS_DIR / "reports" / "grn"
PHASE4_DIR = RESULTS_DIR / "reports" / "phase4_grn_robustness_2026-10-11"
K = 20
CANDIDATES_OF_INTEREST = ("HES6", "FOS", "JUN", "JUNB", "FOSB", "EGR1", "ATF3", "KLF4", "KLF6", "YBX1", "SOX4")


def _candidate_table(baseline: pd.DataFrame, variant: pd.DataFrame) -> dict:
    return {
        gene: {"baseline": regulator_detail(baseline, gene), "variant": regulator_detail(variant, gene)}
        for gene in CANDIDATES_OF_INTEREST
    }


def main() -> None:
    PHASE4_DIR.mkdir(parents=True, exist_ok=True)

    original_dense = pd.read_csv(GRN_DIR / "grn_network_edges.csv")
    baseline_pruned = pd.read_csv(GRN_DIR / "grn_network_edges_pruned_top20.csv")
    logger.info("Loaded original dense network (%d edges) and Phase 3 baseline pruned network (%d edges)",
                len(original_dense), len(baseline_pruned))

    baseline_ranking = full_regulator_ranking(baseline_pruned)
    logger.info("Baseline ranking: %d regulators, top-3 = %s", len(baseline_ranking), list(baseline_ranking["TF"].head(3)))

    variants = {}

    for variant_name, excluded_set, exclusion_fn in [
        ("stress_regulator_exclusion_broad", STRESS_GENE_SET_BROAD, exclude_regulators),
        ("stress_regulator_exclusion_narrow", STRESS_GENE_SET_NARROW, exclude_regulators),
        ("stress_target_exclusion_broad", STRESS_GENE_SET_BROAD, exclude_targets),
    ]:
        filtered_dense, exclusion_meta = exclusion_fn(original_dense, excluded_set)
        pruned_variant, pruning_meta = prune_top_k_per_target(filtered_dense, PruningConfig(top_k_per_target=K))
        variant_ranking = full_regulator_ranking(pruned_variant)

        comparison_top10 = compare_rankings(baseline_ranking, variant_ranking, top_n=10)
        comparison_top30 = compare_rankings(baseline_ranking, variant_ranking, top_n=30)

        variants[variant_name] = {
            "exclusion_metadata": exclusion_meta,
            "pruning_metadata": pruning_meta,
            "n_regulators_in_variant_ranking": len(variant_ranking),
            "comparison_vs_baseline_top10": comparison_top10,
            "comparison_vs_baseline_top30": comparison_top30,
            "candidate_detail": _candidate_table(baseline_ranking, variant_ranking),
        }
        logger.info(
            "%s: %d genes excluded (%d actually present), %d edges after exclusion+pruning, "
            "top-30 Spearman rho=%s, top-30 overlap=%d/30",
            variant_name, len(excluded_set),
            len(exclusion_meta.get("genes_actually_present_as_regulators", exclusion_meta.get("genes_actually_present_as_targets", []))),
            pruning_meta["n_edges_after_pruning"], comparison_top30["spearman_rho_common_universe"], comparison_top30["top_n_overlap_count"],
        )

    output = {
        "executed_at_utc": datetime.now(timezone.utc).isoformat(),
        "baseline_source": "grn_network_edges_pruned_top20.csv (Phase 3 output, reloaded unmodified)",
        "baseline_n_regulators": len(baseline_ranking),
        "baseline_top_30": baseline_ranking.head(30).to_dict("records"),
        "stress_gene_set_broad": list(STRESS_GENE_SET_BROAD),
        "stress_gene_set_narrow": list(STRESS_GENE_SET_NARROW),
        "variants": variants,
        "scope_note": (
            "All variants exclude genes from the already-FITTED edge table before re-pruning; "
            "none re-fit the ExtraTreesRegressor ensemble. See confounder_analysis.py's module "
            "docstring and phase4_grn_confounder_report.md for what this does and does not establish."
        ),
    }

    out_path = PHASE4_DIR / "phase4_confounder_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, default=str)
    logger.info("Wrote %s", out_path)


if __name__ == "__main__":
    main()
