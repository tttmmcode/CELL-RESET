"""
CELL-RESET v8.0
================

cell_scope.py

Part F: a principled, documented, reproducible malignant-cell subsample
for GRN inference -- not the full 113,382 malignant cells (impractical
for tree-based per-gene regression at ~1,390 TFs x ~9,300+ targets on
this machine's memory/runtime budget), and NOT a naive random
subsample (which would dilute or eliminate small populations like
cluster 7's 608 malignant cells).

Method: stratify by (leiden cluster x dataset_name x treatment_class),
proportionally allocate the target cell count across strata, but
NEVER drop a stratum to zero if it has cells -- every (cluster,
dataset, treatment_class) combination that exists keeps at least 1
cell, and small strata (<= min_cells_per_stratum_to_keep_whole) are
kept in full rather than downsampled further. This guarantees cluster
7 (and every other rare population) remains represented.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import CellScopeError
from .types import CellScopeConfig

logger = logging.getLogger(__name__)


def build_grn_cell_scope(adata: "AnnData", config: CellScopeConfig | None = None) -> tuple[np.ndarray, dict[str, Any]]:
    """
    Returns (cell_indices, stats). `cell_indices` are positional indices
    into `adata` (not obs_names) for the stratified subsample.
    """

    config = config or CellScopeConfig()

    if config.malignant_only and "is_malignant" not in adata.obs.columns:
        raise CellScopeError("adata.obs['is_malignant'] not found.")

    base_mask = adata.obs["is_malignant"].to_numpy() if config.malignant_only else np.ones(adata.n_obs, dtype=bool)
    base_idx = np.flatnonzero(base_mask)
    n_available = base_idx.size

    if n_available == 0:
        raise CellScopeError("No cells available for the requested scope (malignant_only filter left zero cells).")

    if config.target_n_cells >= n_available:
        logger.info(
            "target_n_cells (%d) >= available cells (%d) -- using all available cells, no subsampling needed.",
            config.target_n_cells, n_available,
        )
        stats = {
            "n_available_cells": int(n_available), "n_selected_cells": int(n_available),
            "subsampled": False, "random_state": config.random_state,
        }
        return base_idx, stats

    obs = adata.obs.iloc[base_idx]
    strata_key = obs["leiden"].astype(str) + "|" + obs["dataset_name"].astype(str) + "|" + obs["treatment_class"].astype(str)

    rng = np.random.default_rng(config.random_state)
    keep_positions: list[int] = []
    stratum_sizes: dict[str, dict[str, int]] = {}

    strata_groups = pd.Series(np.arange(n_available), index=obs.index).groupby(strata_key.to_numpy())
    fraction = config.target_n_cells / n_available

    for stratum_label, positions in strata_groups:
        positions = positions.to_numpy()
        n_stratum = positions.size

        if n_stratum <= config.min_cells_per_stratum_to_keep_whole:
            selected = positions  # keep small strata in full -- never eliminate rare populations
        else:
            n_target_here = max(1, int(round(n_stratum * fraction)))
            selected = rng.choice(positions, size=min(n_target_here, n_stratum), replace=False)

        keep_positions.extend(selected.tolist())
        stratum_sizes[str(stratum_label)] = {"n_available": int(n_stratum), "n_selected": int(len(selected))}

    keep_positions_arr = np.array(sorted(keep_positions))
    selected_global_idx = base_idx[keep_positions_arr]

    selected_obs = adata.obs.iloc[selected_global_idx]
    cluster_counts = selected_obs["leiden"].astype(str).value_counts().to_dict()
    dataset_counts = selected_obs["dataset_name"].astype(str).nunique()

    stats = {
        "n_available_cells": int(n_available),
        "n_selected_cells": int(selected_global_idx.size),
        "subsampled": True,
        "target_n_cells": config.target_n_cells,
        "random_state": config.random_state,
        "n_strata": len(stratum_sizes),
        "min_cells_per_stratum_to_keep_whole": config.min_cells_per_stratum_to_keep_whole,
        "cells_per_cluster_selected": {str(k): int(v) for k, v in cluster_counts.items()},
        "n_distinct_datasets_selected": int(dataset_counts),
        "cluster_7_cells_selected": int(cluster_counts.get("7", 0)),
        "cluster_5_cells_selected": int(cluster_counts.get("5", 0)),
        "cluster_9_cells_selected": int(cluster_counts.get("9", 0)),
    }

    logger.info(
        "GRN cell scope: %d/%d cells selected across %d strata (cluster 7: %d cells preserved, cluster 9: %d, cluster 5: %d)",
        stats["n_selected_cells"], stats["n_available_cells"], stats["n_strata"],
        stats["cluster_7_cells_selected"], stats["cluster_9_cells_selected"], stats["cluster_5_cells_selected"],
    )

    return selected_global_idx, stats


__all__ = ["build_grn_cell_scope"]
