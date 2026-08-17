"""
CELL-RESET v8.0
================

subset.py

Builds the malignant-cell-only subset trajectory analysis runs on, with
a freshly rebuilt neighbor graph (see types.NeighborsRebuildConfig for
why: Phase 3's full-121K-cell induced subgraph can fragment when
restricted to malignant cells only).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc
import anndata as ad

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import TrajectoryError
from .types import NeighborsRebuildConfig

logger = logging.getLogger(__name__)

_CARRY_OBS_COLUMNS = (
    "leiden", "dataset_name", "cell_line", "treatment", "treatment_class",
    "sclc_subtype", "resistance_score", "resistance_class", "cell_type",
    "score_SCLC-A", "score_SCLC-N", "score_SCLC-P", "score_SCLC-Y", "score_NE",
    "score_emt_plasticity", "score_mdr_efflux", "score_apoptosis_evasion",
    "score_myc_activity", "score_dna_damage_response", "slfn11_expression",
)


def build_malignant_subset(adata: "AnnData", config: NeighborsRebuildConfig | None = None) -> tuple["AnnData", dict[str, Any]]:
    """
    Returns a fresh AnnData of malignant cells only, with `X_pca_harmony`
    carried over (Phase 2/3's real batch-corrected embedding -- not
    recomputed) and a freshly built neighbor graph on that embedding.
    """

    config = config or NeighborsRebuildConfig()

    if "is_malignant" not in adata.obs.columns:
        raise TrajectoryError("adata.obs['is_malignant'] not found -- run Phase 3 annotation first.")
    if config.use_rep not in adata.obsm:
        raise TrajectoryError(f"adata.obsm['{config.use_rep}'] not found.")

    mask = adata.obs["is_malignant"].to_numpy()
    idx = np.flatnonzero(mask)
    if idx.size < 50:
        raise TrajectoryError(f"Only {idx.size} malignant cells -- too few for a meaningful trajectory analysis.")

    cols = [c for c in _CARRY_OBS_COLUMNS if c in adata.obs.columns]
    obs_sub = adata.obs.iloc[idx][cols].copy()

    malignant = ad.AnnData(
        X=np.zeros((idx.size, 1), dtype=np.float32),  # placeholder -- trajectory works entirely in embedding space
        obs=obs_sub, var=None,
    )
    malignant.obsm[config.use_rep] = adata.obsm[config.use_rep][idx].copy()

    logger.info("Rebuilding neighbor graph on %d malignant cells (n_neighbors=%d, use_rep=%s)...", idx.size, config.n_neighbors, config.use_rep)
    try:
        sc.pp.neighbors(malignant, n_neighbors=config.n_neighbors, use_rep=config.use_rep, random_state=config.random_state)
    except Exception as exc:
        raise TrajectoryError(f"sc.pp.neighbors failed on malignant subset: {exc}") from exc

    from scipy.sparse.csgraph import connected_components
    n_components, labels = connected_components(malignant.obsp["connectivities"], directed=False)
    component_sizes = np.bincount(labels)
    largest_component_frac = float(component_sizes.max() / idx.size)

    stats = {
        "n_malignant_cells": int(idx.size),
        "n_malignant_fraction_of_cohort": float(idx.size / adata.n_obs),
        "n_neighbors": config.n_neighbors,
        "n_connected_components": int(n_components),
        "largest_component_fraction": largest_component_frac,
    }
    logger.info(
        "Malignant-subset neighbor graph: %d component(s), largest holds %.1f%% of cells",
        n_components, largest_component_frac * 100,
    )

    return malignant, stats


__all__ = ["build_malignant_subset"]
