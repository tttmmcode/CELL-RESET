"""
CELL-RESET v8.0
================

dimensionality.py

Part 2 of the Phase 3 checklist: PCA variance analysis.

Phase 2 already computed and saved `X_pca` (pre-Harmony) and
`X_pca_harmony` (post-Harmony) on the integrated object -- that
expensive work (including the ~13-minute Harmony correction) is not
repeated here. What Phase 2 did NOT preserve is the per-PC variance
(`.uns["pca"]`): its pipeline copied only the embedding array back onto
the integrated object, not the variance diagnostics scanpy computed
along the way. This module recomputes PCA on the exact same
HVG-subset + scaled input, using the same deterministic random_state,
purely to recover that variance information for the elbow / "optimal
number of PCs" analysis this checklist requires -- and, as a bonus
reproducibility cross-check, verifies the recomputed embedding matches
the one Phase 2 already saved.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from cellreset.config import load_preprocessing_config
from cellreset.preprocessing.normalization import scale as phase2_scale
from cellreset.preprocessing.types import NormalizationConfig

from .exceptions import DimensionalityReductionError
from .types import PCAConfig

logger = logging.getLogger(__name__)


def compute_pca_diagnostics(
    integrated: "AnnData",
    config: PCAConfig | None = None,
) -> dict[str, Any]:
    """
    Recompute PCA on the HVG-subset/scaled input (matching Phase 2's
    pipeline.py exactly) to recover per-PC variance, determine the
    elbow-optimal number of PCs, and cross-check reproducibility
    against the `X_pca` Phase 2 already saved. Does not modify
    `integrated` in place.

    Reads Phase 2's actual config/preprocessing.yaml (not a hardcoded
    default) so this stays faithful to whatever `normalization.max_value`
    Phase 2 was really run with -- a drift here would otherwise silently
    show up only as `reproduces_phase2_X_pca: False` in the report rather
    than as an obvious error.
    """

    config = config or PCAConfig()

    if "highly_variable" not in integrated.var.columns:
        raise DimensionalityReductionError("integrated.var is missing 'highly_variable' -- run HVG selection first.")

    hvg_mask = integrated.var["highly_variable"].to_numpy()
    n_hvg = int(hvg_mask.sum())
    if n_hvg == 0:
        raise DimensionalityReductionError("Zero HVGs flagged -- cannot compute PCA.")

    phase2_norm_raw = load_preprocessing_config().get("normalization", {}) or {}
    phase2_norm_config = NormalizationConfig(max_value=phase2_norm_raw.get("max_value", 10.0))

    embedding_source = integrated[:, hvg_mask].copy() if n_hvg < integrated.n_vars else integrated.copy()
    embedding_source = phase2_scale(embedding_source, phase2_norm_config)

    n_comps = max(2, min(config.max_pcs, embedding_source.n_obs - 1, embedding_source.n_vars - 1))

    try:
        sc.pp.pca(embedding_source, n_comps=n_comps, random_state=config.random_state)
    except Exception as exc:
        raise DimensionalityReductionError(f"PCA computation failed: {exc}") from exc

    variance_ratio = np.asarray(embedding_source.uns["pca"]["variance_ratio"], dtype=float)
    variance = np.asarray(embedding_source.uns["pca"]["variance"], dtype=float)
    cumulative_variance = np.cumsum(variance_ratio)

    # Elbow: first PC whose variance ratio drops below a fixed fraction of
    # PC1's variance ratio -- a standard, simple scree-plot heuristic.
    threshold = config.elbow_relative_threshold * variance_ratio[0]
    below_threshold = np.flatnonzero(variance_ratio < threshold)
    optimal_n_pcs = int(below_threshold[0]) + 1 if below_threshold.size else n_comps

    reproduces_existing = None
    max_diff_vs_existing = None
    if "X_pca" in integrated.obsm and integrated.obsm["X_pca"].shape == embedding_source.obsm["X_pca"].shape:
        max_diff_vs_existing = float(np.max(np.abs(integrated.obsm["X_pca"] - embedding_source.obsm["X_pca"])))
        reproduces_existing = max_diff_vs_existing < 1e-3

    n_pcs_used_by_phase2 = int(integrated.obsm["X_pca"].shape[1]) if "X_pca" in integrated.obsm else None

    stats: dict[str, Any] = {
        "n_hvg_input": n_hvg,
        "n_pcs_computed": n_comps,
        "variance_ratio": variance_ratio.tolist(),
        "variance": variance.tolist(),
        "cumulative_variance_explained": cumulative_variance.tolist(),
        "optimal_n_pcs_elbow": optimal_n_pcs,
        "variance_explained_at_elbow": float(cumulative_variance[optimal_n_pcs - 1]),
        "variance_explained_at_n_pcs_used": float(cumulative_variance[n_pcs_used_by_phase2 - 1]) if n_pcs_used_by_phase2 else None,
        "n_pcs_used_by_phase2": n_pcs_used_by_phase2,
        "reproduces_phase2_X_pca": reproduces_existing,
        "max_diff_vs_phase2_X_pca": max_diff_vs_existing,
    }

    logger.info(
        "PCA diagnostics: elbow at %d PCs (%.1f%% variance explained); Phase 2 used %d PCs (%.1f%% variance explained); reproduces Phase 2 embedding: %s",
        optimal_n_pcs, stats["variance_explained_at_elbow"] * 100,
        n_pcs_used_by_phase2 or -1, (stats["variance_explained_at_n_pcs_used"] or 0) * 100,
        reproduces_existing,
    )

    return stats


__all__ = ["compute_pca_diagnostics"]
