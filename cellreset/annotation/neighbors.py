"""
CELL-RESET v8.0
================

neighbors.py

Part 3 of the Phase 3 checklist: nearest-neighbor graph construction on
the Harmony-corrected embedding, plus a parameter comparison used to
justify the chosen `n_neighbors`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc
from scipy.sparse.csgraph import connected_components

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import NeighborsError
from .types import NeighborsConfig

logger = logging.getLogger(__name__)


def _graph_connectivity_stats(adata: "AnnData") -> dict[str, Any]:
    """
    Connectivity diagnostics for a just-computed kNN graph: number of
    connected components and fraction of isolated (degree-0) cells --
    a healthy graph has ~1 component and ~0 isolated cells.
    """

    connectivities = adata.obsp["connectivities"]
    n_components, labels = connected_components(connectivities, directed=False)
    degree = np.asarray((connectivities > 0).sum(axis=1)).ravel()
    n_isolated = int((degree == 0).sum())

    return {
        "n_connected_components": int(n_components),
        "n_isolated_cells": n_isolated,
        "isolated_fraction": n_isolated / adata.n_obs,
    }


def compute_neighbor_graph(
    adata: "AnnData",
    config: NeighborsConfig | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Compares `config.candidate_n_neighbors` on the full dataset for a
    connectivity-based "optimal parameters" diagnostic, then computes
    the final kNN graph (stored in `adata.obsp`/`adata.uns["neighbors"]`)
    using `config.n_neighbors`. Operates in place (matches scanpy's own
    `sc.pp.neighbors` convention) and returns `(adata, stats)`.
    """

    config = config or NeighborsConfig()

    if config.use_rep not in adata.obsm:
        raise NeighborsError(f"adata.obsm['{config.use_rep}'] not found -- run PCA/batch correction first.")

    comparison: dict[int, dict[str, Any]] = {}
    for k in config.candidate_n_neighbors:
        try:
            probe = adata.copy()
            sc.pp.neighbors(probe, n_neighbors=k, use_rep=config.use_rep, metric=config.metric, random_state=config.random_state)
            comparison[k] = _graph_connectivity_stats(probe)
            del probe
        except Exception as exc:
            raise NeighborsError(f"Neighbor-graph parameter comparison failed at n_neighbors={k}: {exc}") from exc

    # Prefer the smallest candidate that is fully (or near-fully) connected
    # -- fewer neighbors preserves finer local structure for clustering,
    # provided it doesn't fragment the graph.
    well_connected = [k for k, s in comparison.items() if s["n_connected_components"] == 1]
    recommended_n_neighbors = min(well_connected) if well_connected else min(
        comparison, key=lambda k: comparison[k]["n_connected_components"]
    )

    try:
        sc.pp.neighbors(
            adata,
            n_neighbors=config.n_neighbors,
            use_rep=config.use_rep,
            metric=config.metric,
            random_state=config.random_state,
        )
    except Exception as exc:
        raise NeighborsError(f"Neighbor graph construction failed: {exc}") from exc

    final_stats = _graph_connectivity_stats(adata)

    stats: dict[str, Any] = {
        "use_rep": config.use_rep,
        "n_neighbors_used": config.n_neighbors,
        "metric": config.metric,
        "parameter_comparison": {str(k): v for k, v in comparison.items()},
        "recommended_n_neighbors": recommended_n_neighbors,
        "final_graph": final_stats,
    }

    logger.info(
        "Neighbor graph built: n_neighbors=%d, %d connected component(s), %.3f%% isolated cells (recommended n_neighbors from sweep: %d)",
        config.n_neighbors, final_stats["n_connected_components"], final_stats["isolated_fraction"] * 100,
        recommended_n_neighbors,
    )

    return adata, stats


__all__ = ["compute_neighbor_graph"]
