"""
CELL-RESET v8.0
================

Phase 5 (GRN-011): confounder testing beyond dissociation-stress for
the pruned-network regulator ranking -- cell-cycle, sequencing-depth/
library-complexity, dataset_name (batch) composition, and cell_line/
source_hint (PDX-source/cohort) composition. See
`results/reports/phase5_grn011_2026-10-12/grn011_analysis_plan.md` for
the full plan, fixed BEFORE this script was run.

Sections implemented here, in the plan's order:
  1. Cell-cycle target-exclusion sensitivity (post-hoc, reuses
     confounder_analysis.exclude_targets -- same mechanism as GRN-007,
     regulator-exclusion is N/A per the plan's structural finding).
  2. Sequencing-depth / complexity residual correlation (Gate A+B
     rebuild only, no Gate D refit -- cheap).
  3. dataset_name composition/dominance characterization (obs-only,
     no refit). The contingent bounded leave-dominant-dataset-out
     refit is NOT run by this script -- see
     scripts/run_grn011_dominant_dataset_refit.py and the completion
     report for the separate resource decision made about it.
  4. cell_line / source_hint composition chi-square vs. the malignant
     pool (obs-only, no refit).

Usage: python scripts/run_grn011_confounder_analysis.py
"""

from __future__ import annotations

import json
import logging
from datetime import datetime, timezone

import anndata as ad
import numpy as np
import pandas as pd

from cellreset.constants import RESULTS_DIR
from cellreset.grn.cell_scope import build_grn_cell_scope
from cellreset.grn.confounder_analysis import exclude_targets
from cellreset.grn.gene_panel import build_grn_input_matrix
from cellreset.grn.grn011_confounders import (
    categorical_composition_chisquare, dataset_composition, regulator_depth_correlation,
)
from cellreset.grn.pipeline import DEFAULT_INPUT_PATH
from cellreset.grn.priority_targets import build_priority_target_genes
from cellreset.grn.pruning import prune_top_k_per_target
from cellreset.grn.ranking_comparison import compare_rankings, full_regulator_ranking, regulator_detail
from cellreset.grn.types import CellScopeConfig, PruningConfig
from cellreset.validation.cluster_comparison import CELL_CYCLE_MARKERS

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger("grn011_confounder_analysis")

GRN_DIR = RESULTS_DIR / "reports" / "grn"
OUT_DIR = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12"
K = 20
CANDIDATES_OF_INTEREST = ("HES6", "FOS", "JUN", "JUNB", "FOSB", "EGR1", "ATF3", "KLF4", "KLF6", "YBX1", "SOX4", "ASCL1")


def section1_cell_cycle_target_exclusion(baseline_ranking: pd.DataFrame) -> dict:
    original_dense = pd.read_csv(GRN_DIR / "grn_network_edges.csv")
    tf_pool = set(original_dense["TF"].unique())
    target_pool = set(original_dense["target"].unique())
    cc_in_tf_pool = sorted(set(CELL_CYCLE_MARKERS) & tf_pool)
    cc_in_target_pool = sorted(set(CELL_CYCLE_MARKERS) & target_pool)

    result: dict = {
        "cell_cycle_marker_set": list(CELL_CYCLE_MARKERS),
        "cell_cycle_markers_in_tf_pool": cc_in_tf_pool,
        "cell_cycle_markers_in_target_pool": cc_in_target_pool,
        "regulator_exclusion_applicable": len(cc_in_tf_pool) > 0,
    }

    if not cc_in_tf_pool:
        result["regulator_exclusion_note"] = (
            "0/5 cell-cycle markers are in the 1,378-TF regulator panel -- "
            "regulator-exclusion is structurally not applicable (fixed in the analysis plan "
            "before this script ran), not merely skipped for resource reasons."
        )

    filtered_dense, exclusion_meta = exclude_targets(original_dense, set(CELL_CYCLE_MARKERS))
    pruned_variant, pruning_meta = prune_top_k_per_target(filtered_dense, PruningConfig(top_k_per_target=K))
    variant_ranking = full_regulator_ranking(pruned_variant)

    comparison_top10 = compare_rankings(baseline_ranking, variant_ranking, top_n=10)
    comparison_top30 = compare_rankings(baseline_ranking, variant_ranking, top_n=30)

    result["target_exclusion"] = {
        "exclusion_metadata": exclusion_meta,
        "pruning_metadata": pruning_meta,
        "n_regulators_in_variant_ranking": len(variant_ranking),
        "comparison_vs_baseline_top10": comparison_top10,
        "comparison_vs_baseline_top30": comparison_top30,
        "candidate_detail": {
            gene: {"baseline": regulator_detail(baseline_ranking, gene), "variant": regulator_detail(variant_ranking, gene)}
            for gene in CANDIDATES_OF_INTEREST
        },
    }
    logger.info(
        "Section 1 (cell-cycle target exclusion): top-30 Spearman rho=%s, top-30 overlap=%d/30",
        comparison_top30["spearman_rho_common_universe"], comparison_top30["top_n_overlap_count"],
    )
    return result


def _minimal_scoped_adata(adata: "ad.AnnData", cell_indices: np.ndarray, extra_obs_cols: tuple[str, ...]) -> "ad.AnnData":
    import scipy.sparse as sp

    counts = adata.layers["counts"]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    counts_sub = counts[cell_indices].tocsr()

    base_cols = ("dataset_name", "leiden", "treatment_class", "is_malignant", "total_counts")
    cols = [c for c in (base_cols + extra_obs_cols) if c in adata.obs.columns]
    obs_sub = adata.obs.iloc[cell_indices][list(dict.fromkeys(cols))].copy()

    scoped = ad.AnnData(X=counts_sub, obs=obs_sub, var=adata.var[[]].copy())
    scoped.layers["counts"] = counts_sub
    return scoped


def section2_depth_correlation(scoped_adata: "ad.AnnData") -> dict:
    restrict_targets_to, _ = build_priority_target_genes()
    grn_adata, gene_panel_stats = build_grn_input_matrix(scoped_adata, config=None, restrict_targets_to=restrict_targets_to)

    tf_mask = grn_adata.var["is_tf"].to_numpy()
    tf_names = grn_adata.var_names[tf_mask]

    baseline_pruned = pd.read_csv(GRN_DIR / "grn_network_edges_pruned_top20.csv")
    baseline_ranking = full_regulator_ranking(baseline_pruned)
    top30_regulators = [tf for tf in baseline_ranking["TF"].head(30) if tf in set(tf_names)]
    missing = [tf for tf in baseline_ranking["TF"].head(30) if tf not in set(tf_names)]

    expr_df = pd.DataFrame(np.asarray(grn_adata[:, top30_regulators].X), columns=top30_regulators)
    covariates = {
        "total_counts": scoped_adata.obs["total_counts"].to_numpy().astype(float),
        "complexity": scoped_adata.obs["complexity"].to_numpy().astype(float),
    }

    result = regulator_depth_correlation(expr_df, covariates, threshold=0.3)
    result["top30_regulators_tested"] = top30_regulators
    result["top30_regulators_missing_from_grn_input_matrix"] = missing
    result["gene_panel_stats_note"] = "Gate A+B rebuild only (library-size normalization), no Gate D tree-ensemble refit."
    logger.info("Section 2 (depth/complexity correlation): %d/30 regulators tested, %d flagged (|rho|>=0.3)",
                len(top30_regulators), len(result["flagged_regulators"]))
    return result


def section3_dataset_composition_from_obs(adata_backed: "ad.AnnData", cell_indices: np.ndarray) -> dict:
    dataset_names = adata_backed.obs.iloc[cell_indices]["dataset_name"]
    result = dataset_composition(dataset_names, dominance_threshold=0.25)
    logger.info("Section 3 (dataset composition): most dominant=%s, share=%.3f, flagged=%s",
                result["most_dominant_dataset"], result["most_dominant_dataset_share"], result["is_composition_dominant"])
    return result


def section4_cell_line_source_hint_composition_from_obs(adata_backed: "ad.AnnData", cell_indices: np.ndarray) -> dict:
    scoped_obs = adata_backed.obs.iloc[cell_indices]
    malignant_obs = adata_backed.obs[adata_backed.obs["is_malignant"]]

    cell_line_pool = malignant_obs["cell_line"].astype(str).value_counts().to_dict()
    source_hint_pool = malignant_obs["source_hint"].astype(str).value_counts().to_dict()

    cell_line_result = categorical_composition_chisquare(scoped_obs["cell_line"], cell_line_pool)
    source_hint_result = categorical_composition_chisquare(scoped_obs["source_hint"], source_hint_pool)

    logger.info("Section 4: cell_line chi2 p=%s, source_hint chi2 p=%s",
                cell_line_result["chi2_pvalue"], source_hint_result["chi2_pvalue"])
    return {"cell_line": cell_line_result, "source_hint": source_hint_result}


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    baseline_pruned = pd.read_csv(GRN_DIR / "grn_network_edges_pruned_top20.csv")
    baseline_ranking = full_regulator_ranking(baseline_pruned)

    s1 = section1_cell_cycle_target_exclusion(baseline_ranking)

    # Single full load (not backed): section 2 needs layers["counts"] for the
    # scoped cells regardless, so a separate backed-mode-only pass first would
    # just load the 4.1GB file twice. Gate A load itself has never been the
    # resource-risk step in this project's history (only Gate D tree-fitting
    # has failed) -- see grn011_analysis_plan.md.
    logger.info("Loading %s (single full load; reused for cell scope, composition, and Gate A+B)...", DEFAULT_INPUT_PATH)
    adata_full = ad.read_h5ad(DEFAULT_INPUT_PATH)
    cell_indices, cell_scope_stats = build_grn_cell_scope(adata_full, CellScopeConfig(target_n_cells=2000))
    logger.info("Reproduced GRN cell scope: %d cells (expected 2141, matching grn_pipeline_summary.json).", len(cell_indices))

    s3 = {
        "cell_scope_stats": cell_scope_stats,
        **section3_dataset_composition_from_obs(adata_full, cell_indices),
    }

    s4 = section4_cell_line_source_hint_composition_from_obs(adata_full, cell_indices)

    logger.info("Building minimal scoped AnnData (counts layer, %d cells) for Gate A+B gene-panel rebuild...", len(cell_indices))
    scoped_adata = _minimal_scoped_adata(adata_full, cell_indices, extra_obs_cols=("complexity",))
    del adata_full

    s2 = section2_depth_correlation(scoped_adata)

    output = {
        "executed_at_utc": datetime.now(timezone.utc).isoformat(),
        "plan_reference": "results/reports/phase5_grn011_2026-10-12/grn011_analysis_plan.md",
        "baseline_source": "grn_network_edges_pruned_top20.csv (Phase 3 output, reloaded unmodified)",
        "section1_cell_cycle_target_exclusion": s1,
        "section2_depth_complexity_correlation": s2,
        "section3_dataset_composition": s3,
        "section4_cell_line_source_hint_composition": s4,
    }

    out_path = OUT_DIR / "grn011_confounder_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, default=str)
    logger.info("Wrote %s", out_path)


if __name__ == "__main__":
    main()
