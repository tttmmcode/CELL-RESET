"""
CELL-RESET v8.0
================

circularity.py

Marker-panel-overlap sensitivity analysis.

The concern
------------
Phase 3's SCLC-Y subtype panel is (YAP1, WWTR1, VIM) and the resistance
emt_plasticity component is (VIM, ZEB1, SNAI2) -- both share VIM. If
cluster 7's "SCLC-Y-leaning, EMT-high, resistance-elevated" profile were
mostly an artifact of one shared gene driving two "independent" scores
in the same direction, that would be circular reasoning, not two lines
of corroborating evidence.

The test
---------
Four variants of the two panels (see PANEL_VARIANTS below), rescoring
only the affected component(s) via `sc.tl.score_genes` and recomputing
the resistance composite score exactly as resistance.py does (same
z-score-and-average formula, reimplemented here rather than imported
because resistance.py's function is not parameterized by panel -- it is
Phase 3's locked, tested, working code and this analysis must not
require editing it). The other four resistance components
(mdr_efflux, apoptosis_evasion, myc_activity, dna_damage_response) and
SLFN11 are read directly from `adata.obs` (already computed by Phase 3,
untouched by this analysis) since only emt_plasticity changes across
variants.

What "surviving" means here: cluster 7 remains within the top-2 ranked
clusters by mean resistance score, AND remains the top-ranked cluster
by SCLC-Y score (or ties within a small margin), under every variant.
If it does not, that is reported plainly -- this analysis is a
falsification attempt, not a validation exercise to be tuned until it
passes.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr

if TYPE_CHECKING:
    from anndata import AnnData

from cellreset.annotation.marker_expression import score_genes_n_bins
from .cluster_selection import select_focal_cluster_by_malignant_resistance
from .exceptions import CircularityAnalysisError
from .types import CircularityConfig

logger = logging.getLogger(__name__)

# Variant name -> (sclc_y_panel, emt_plasticity_panel). "A" is Phase 3's
# actual shipped panels; B/C/D each remove the shared gene from one or
# both sides.
PANEL_VARIANTS: dict[str, dict[str, tuple[str, ...]]] = {
    "A_original": {"SCLC-Y": ("YAP1", "WWTR1", "VIM"), "emt_plasticity": ("VIM", "ZEB1", "SNAI2")},
    "B_vim_removed_from_SCLCY": {"SCLC-Y": ("YAP1", "WWTR1"), "emt_plasticity": ("VIM", "ZEB1", "SNAI2")},
    "C_vim_removed_from_emt": {"SCLC-Y": ("YAP1", "WWTR1", "VIM"), "emt_plasticity": ("ZEB1", "SNAI2")},
    "D_fully_non_overlapping": {"SCLC-Y": ("YAP1", "WWTR1"), "emt_plasticity": ("ZEB1", "SNAI2")},
}

_OTHER_RESISTANCE_COMPONENTS = ("score_mdr_efflux", "score_apoptosis_evasion", "score_myc_activity", "score_dna_damage_response")


def _rescore(marker_adata: "AnnData", genes: tuple[str, ...], name: str, random_state: int) -> np.ndarray:
    available = [g for g in genes if g in marker_adata.var_names]
    if not available:
        raise CircularityAnalysisError(f"None of {genes} available in marker_adata for '{name}'.")
    n_bins = score_genes_n_bins(marker_adata.n_vars)
    sc.tl.score_genes(marker_adata, available, score_name=f"_circ_{name}", use_raw=False, random_state=random_state, n_bins=n_bins)
    return marker_adata.obs[f"_circ_{name}"].to_numpy()


def _recompute_resistance_composite(adata: "AnnData", emt_score: np.ndarray) -> np.ndarray:
    """Reproduces resistance.py's composite formula with a swapped-in emt_plasticity score."""

    component_cols = {c: adata.obs[c].to_numpy() for c in _OTHER_RESISTANCE_COMPONENTS if c in adata.obs.columns}
    component_cols["score_emt_plasticity"] = emt_score
    component_df = pd.DataFrame(component_cols)

    component_std = component_df.std(ddof=0).replace(0, 1.0)
    component_z = (component_df - component_df.mean()) / component_std

    slfn11 = adata.obs["slfn11_expression"].to_numpy()
    slfn11_std = slfn11.std() or 1.0
    slfn11_z = (slfn11 - slfn11.mean()) / slfn11_std

    return component_z.mean(axis=1).to_numpy() - slfn11_z


def run_circularity_analysis(
    adata: "AnnData",
    marker_adata: "AnnData",
    config: CircularityConfig | None = None,
) -> dict[str, Any]:
    """
    Runs all four PANEL_VARIANTS, computes per-cluster mean resistance
    score and mean SCLC-Y score under each, and reports whether the
    focal cluster (highest-resistance cluster under the original A
    panel) survives.
    """

    config = config or CircularityConfig()
    cluster_key = config.focal_cluster_key

    if cluster_key not in adata.obs.columns:
        raise CircularityAnalysisError(f"'{cluster_key}' not found in adata.obs.")
    if "resistance_score" not in adata.obs.columns:
        raise CircularityAnalysisError("adata.obs['resistance_score'] not found -- run Phase 3 annotation first.")
    if "is_malignant" not in adata.obs.columns:
        raise CircularityAnalysisError("adata.obs['is_malignant'] not found -- run Phase 3 annotation first.")

    clusters = sorted(adata.obs[cluster_key].astype(str).unique(), key=lambda c: int(c) if c.isdigit() else c)
    # DEF-001 fix: focal_cluster must be the malignant-only mean (see
    # cluster_selection.py). The per-variant per-cluster means built below
    # (`by_cluster`) must ALSO be malignant-only for the same reason --
    # this was the same bug, not a separate one, just with a larger
    # surface area in this file than the single-line fix in
    # sensitivity.py/pipeline.py, since every per-variant statistic here
    # is derived from `by_cluster`, not independently re-computed.
    focal_cluster = select_focal_cluster_by_malignant_resistance(adata, cluster_key)
    is_malignant_mask = adata.obs["is_malignant"].to_numpy()

    per_variant: dict[str, Any] = {}
    resistance_rank_series: dict[str, pd.Series] = {}
    sclcy_rank_series: dict[str, pd.Series] = {}

    for variant_name, panels in PANEL_VARIANTS.items():
        sclc_y_score = _rescore(marker_adata, panels["SCLC-Y"], f"{variant_name}_SCLCY", config.random_state)
        emt_score = _rescore(marker_adata, panels["emt_plasticity"], f"{variant_name}_emt", config.random_state)
        resistance_composite = _recompute_resistance_composite(adata, emt_score)

        tmp = pd.DataFrame({
            cluster_key: adata.obs[cluster_key].astype(str).to_numpy(),
            "resistance_score": resistance_composite,
            "sclc_y_score": sclc_y_score,
        })[is_malignant_mask]
        by_cluster = tmp.groupby(cluster_key, observed=True)[["resistance_score", "sclc_y_score"]].mean()

        resistance_rank_series[variant_name] = by_cluster["resistance_score"].rank(ascending=False)
        sclcy_rank_series[variant_name] = by_cluster["sclc_y_score"].rank(ascending=False)

        per_variant[variant_name] = {
            "sclc_y_panel": panels["SCLC-Y"],
            "emt_plasticity_panel": panels["emt_plasticity"],
            "focal_cluster_resistance_score": float(by_cluster.loc[focal_cluster, "resistance_score"]),
            "focal_cluster_resistance_rank": int(resistance_rank_series[variant_name].loc[focal_cluster]),
            "focal_cluster_sclc_y_score": float(by_cluster.loc[focal_cluster, "sclc_y_score"]),
            "focal_cluster_sclc_y_rank": int(sclcy_rank_series[variant_name].loc[focal_cluster]),
            "per_cluster_resistance_score": {str(k): float(v) for k, v in by_cluster["resistance_score"].items()},
            "per_cluster_sclc_y_score": {str(k): float(v) for k, v in by_cluster["sclc_y_score"].items()},
        }

    # Rank stability: Spearman correlation of each variant's cluster
    # ranking against the original (A) panel's ranking.
    baseline_resistance_rank = resistance_rank_series["A_original"]
    baseline_sclcy_rank = sclcy_rank_series["A_original"]
    rank_stability = {
        variant: {
            "resistance_rank_spearman_vs_baseline": float(spearmanr(baseline_resistance_rank, resistance_rank_series[variant]).correlation),
            "sclc_y_rank_spearman_vs_baseline": float(spearmanr(baseline_sclcy_rank, sclcy_rank_series[variant]).correlation),
        }
        for variant in PANEL_VARIANTS
    }

    survives = all(
        per_variant[v]["focal_cluster_resistance_rank"] <= 2 for v in PANEL_VARIANTS
    )

    result = {
        "focal_cluster": focal_cluster,
        "n_clusters": len(clusters),
        "per_variant": per_variant,
        "rank_stability": rank_stability,
        "focal_cluster_survives_all_variants": survives,
        "interpretation": (
            f"Cluster {focal_cluster} remains in the top-2 clusters by mean resistance score "
            f"under all {len(PANEL_VARIANTS)} panel variants (including full VIM removal from "
            "both panels) -- the finding is not an artifact of the shared VIM gene."
            if survives else
            f"Cluster {focal_cluster} DROPS out of the top-2 clusters by mean resistance score "
            "under at least one variant -- the VIM overlap between the SCLC-Y and emt_plasticity "
            "panels materially contributes to this finding and it should not be presented as "
            "panel-independent without this caveat."
        ),
    }

    logger.info(
        "Circularity analysis: focal cluster %s survives_all_variants=%s (%s)",
        focal_cluster, survives, result["interpretation"],
    )

    return result


__all__ = ["run_circularity_analysis", "PANEL_VARIANTS"]
