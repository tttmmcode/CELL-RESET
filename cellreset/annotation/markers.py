"""
CELL-RESET v8.0
================

markers.py

Part 10 of the Phase 3 checklist: differential expression / marker gene
analysis. A thin, generic wrapper around scanpy's rank_genes_groups so
it can be reused for any grouping -- Leiden clusters (the primary use),
but also SCLC subtype calls or resistance classes, satisfying the
checklist's "cluster comparisons" requirement without a second
implementation.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import pandas as pd
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import MarkerAnalysisError
from .types import MarkerAnalysisConfig

logger = logging.getLogger(__name__)


def rank_group_markers(
    adata: "AnnData",
    groupby: str,
    config: MarkerAnalysisConfig | None = None,
    uns_key: str | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Ranks marker genes per group of `adata.obs[groupby]` via
    `sc.tl.rank_genes_groups`. Stores the full scanpy result under
    `adata.uns[uns_key or f"rank_genes_{groupby}"]` and returns a
    filtered, JSON-serializable marker table (top `config.n_genes` per
    group, thresholded by `min_log2fc`/`max_pval_adj`) alongside it.
    """

    config = config or MarkerAnalysisConfig()
    uns_key = uns_key or f"rank_genes_{groupby}"

    if groupby not in adata.obs.columns:
        raise MarkerAnalysisError(f"adata.obs is missing grouping column '{groupby}'.")

    n_groups = adata.obs[groupby].nunique()
    if n_groups < 2:
        raise MarkerAnalysisError(f"'{groupby}' has fewer than 2 groups -- cannot rank markers.")

    try:
        sc.tl.rank_genes_groups(adata, groupby=groupby, method=config.method, use_raw=False, key_added=uns_key)
    except Exception as exc:
        raise MarkerAnalysisError(f"rank_genes_groups failed for groupby='{groupby}': {exc}") from exc

    result = adata.uns[uns_key]
    groups = list(result["names"].dtype.names)

    marker_tables: dict[str, list[dict[str, Any]]] = {}
    n_significant: dict[str, int] = {}

    for group in groups:
        df = pd.DataFrame({
            "gene": result["names"][group],
            "score": result["scores"][group],
            "log2fc": result["logfoldchanges"][group],
            "pval": result["pvals"][group],
            "pval_adj": result["pvals_adj"][group],
        })

        significant = df[(df["log2fc"].abs() >= config.min_log2fc) & (df["pval_adj"] <= config.max_pval_adj)]
        top = significant.head(config.n_genes)

        marker_tables[str(group)] = top.round({"score": 4, "log2fc": 4, "pval": 6, "pval_adj": 6}).to_dict("records")
        n_significant[str(group)] = int(len(significant))

    stats: dict[str, Any] = {
        "groupby": groupby,
        "method": config.method,
        "n_groups": n_groups,
        "n_genes_reported": config.n_genes,
        "min_log2fc": config.min_log2fc,
        "max_pval_adj": config.max_pval_adj,
        "n_significant_markers_per_group": n_significant,
        "marker_tables": marker_tables,
    }

    logger.info(
        "Ranked markers for groupby='%s': %d groups, median %d significant markers/group",
        groupby, n_groups, int(pd.Series(n_significant).median()) if n_significant else 0,
    )

    return adata, stats


__all__ = ["rank_group_markers"]
