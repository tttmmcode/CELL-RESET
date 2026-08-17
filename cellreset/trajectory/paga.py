"""
CELL-RESET v8.0
================

paga.py

PAGA (Partition-based Graph Abstraction, Wolf et al. 2019 Genome
Biology) connectivity among malignant-cell Leiden clusters -- tests
whether cluster-to-cluster topology actually supports any proposed
transition (e.g. cluster 9 -> cluster 7/5) rather than assuming it.

A PAGA edge weight is a connectivity strength between two clusters
(roughly: how much more connected they are than expected under random
attachment), not a directed "A becomes B" claim -- PAGA is
undirected. Direction, where claimed at all, comes only from combining
this topology with diffusion pseudotime (pseudotime.py) and even then
is a computational inference, not proof of biological time (see that
module's docstring).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import PAGAError
from .types import PAGAConfig

logger = logging.getLogger(__name__)


def compute_paga(malignant: "AnnData", config: PAGAConfig | None = None) -> tuple["AnnData", dict[str, Any]]:
    """Runs sc.tl.paga on the malignant subset and summarizes cluster connectivity."""

    config = config or PAGAConfig()

    if config.groups not in malignant.obs.columns:
        raise PAGAError(f"'{config.groups}' not found in malignant.obs.")
    if "connectivities" not in malignant.obsp:
        raise PAGAError("malignant.obsp['connectivities'] not found -- build the neighbor graph first (subset.build_malignant_subset).")

    try:
        sc.tl.paga(malignant, groups=config.groups)
    except Exception as exc:
        raise PAGAError(f"sc.tl.paga failed: {exc}") from exc

    conn = malignant.uns["paga"]["connectivities"].toarray()
    cluster_ids = malignant.obs[config.groups].cat.categories.tolist() if hasattr(malignant.obs[config.groups], "cat") else sorted(malignant.obs[config.groups].unique())

    edges = []
    for i in range(len(cluster_ids)):
        for j in range(i + 1, len(cluster_ids)):
            weight = float(conn[i, j])
            if weight > 0:
                edges.append({"cluster_a": str(cluster_ids[i]), "cluster_b": str(cluster_ids[j]), "connectivity": weight})
    edges.sort(key=lambda e: -e["connectivity"])

    connectivity_threshold = float(np.quantile(conn[conn > 0], 0.75)) if (conn > 0).any() else 0.0
    strong_edges = [e for e in edges if e["connectivity"] >= connectivity_threshold]

    stats: dict[str, Any] = {
        "groups": config.groups,
        "cluster_ids": [str(c) for c in cluster_ids],
        "n_edges_total": len(edges),
        "edges_by_connectivity_desc": edges,
        "strong_edges_top_quartile": strong_edges,
        "connectivity_threshold_p75": connectivity_threshold,
    }

    logger.info("PAGA: %d cluster pairs with nonzero connectivity; top edge: %s", len(edges), edges[0] if edges else None)

    return malignant, stats


def paga_supports_transition(paga_stats: dict[str, Any], cluster_a: str, cluster_b: str) -> dict[str, Any]:
    """Looks up whether a specific proposed cluster_a<->cluster_b transition has above-median PAGA support."""

    edge = next(
        (e for e in paga_stats["edges_by_connectivity_desc"]
         if {e["cluster_a"], e["cluster_b"]} == {str(cluster_a), str(cluster_b)}),
        None,
    )
    if edge is None:
        return {"cluster_a": str(cluster_a), "cluster_b": str(cluster_b), "connectivity": 0.0, "is_strong_edge": False, "rank": None}

    rank = paga_stats["edges_by_connectivity_desc"].index(edge) + 1
    return {
        "cluster_a": str(cluster_a), "cluster_b": str(cluster_b), "connectivity": edge["connectivity"],
        "is_strong_edge": edge in paga_stats["strong_edges_top_quartile"],
        "rank": rank, "n_edges_total": paga_stats["n_edges_total"],
    }


__all__ = ["compute_paga", "paga_supports_transition"]
