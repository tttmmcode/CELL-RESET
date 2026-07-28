"""
CELL-RESET v8.0
================

hvg.py

Highly-variable-gene (HVG) selection.

Uses scanpy's standard sc.pp.highly_variable_genes -- flavor="seurat"
operates directly on log-normalized data (no extra dependency, no raw
counts required), which keeps this step compatible with any dataset that
has already been through normalization.normalize().
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import HVGError
from .types import HVGConfig

logger = logging.getLogger(__name__)


def select_hvgs(adata: "AnnData", config: HVGConfig | None = None) -> tuple["AnnData", dict[str, Any]]:
    """
    Flag highly variable genes on `adata` (adds `adata.var["highly_variable"]`
    and, depending on flavor, dispersion/variance ranking columns).

    Genes are never physically dropped here -- downstream steps that need
    an HVG-only view (e.g. PCA for batch correction) subset a copy
    themselves, so the full gene set is always preserved in the returned
    AnnData for GRN/trajectory stages that need it.

    Returns a *new* AnnData (input is never modified) plus a stats dict.
    """

    config = config or HVGConfig()
    adata = adata.copy()

    batch_key = config.batch_key if config.batch_key in (adata.obs.columns if config.batch_key else []) else None

    n_top_genes = min(config.n_top_genes, adata.n_vars)

    try:
        sc.pp.highly_variable_genes(
            adata,
            n_top_genes=n_top_genes,
            flavor=config.flavor,
            batch_key=batch_key,
        )
    except Exception as exc:
        raise HVGError(f"HVG selection failed: {exc}") from exc

    n_hvg = int(adata.var["highly_variable"].sum())

    ranking_column = next(
        (c for c in ("dispersions_norm", "variances_norm", "highly_variable_rank") if c in adata.var.columns),
        None,
    )

    top_genes: list[str] = []
    if ranking_column is not None:
        ascending = ranking_column == "highly_variable_rank"
        top_genes = (
            adata.var.loc[adata.var["highly_variable"]]
            .sort_values(ranking_column, ascending=ascending)
            .head(20)
            .index.tolist()
        )

    stats = {
        "flavor": config.flavor,
        "n_top_genes_requested": n_top_genes,
        "n_highly_variable": n_hvg,
        "batch_key_used": batch_key,
        "top_20_genes": top_genes,
    }

    logger.info("HVG selection: %d/%d genes flagged highly variable", n_hvg, adata.n_vars)

    return adata, stats


__all__ = ["select_hvgs"]
