"""
CELL-RESET v8.0
================

filtering.py

Configurable cell and gene filtering.

Design principle
-----------------
Filtering NEVER mutates its input: every function here returns a new
AnnData (a `.copy()`), so the Phase 1 output an AnnData was loaded from
is never altered on disk or in memory. Every threshold is independently
configurable via FilterConfig; a threshold set to None disables that
particular check.
"""

from __future__ import annotations

from typing import TYPE_CHECKING
import logging

import numpy as np

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import FilteringError
from .qc import compute_cell_qc_metrics
from .types import FilterConfig, FilterStats

logger = logging.getLogger(__name__)


# =============================================================================
# Cell filtering
# =============================================================================

def filter_cells(adata: "AnnData", config: FilterConfig | None = None) -> tuple["AnnData", dict[str, int]]:
    """
    Apply configurable cell-level QC filters.

    Returns a *new* AnnData (input is never modified) plus a dict of how
    many cells each individual criterion removed (criteria overlap, so
    these do not necessarily sum to the total removed).
    """

    config = config or FilterConfig()
    adata = adata.copy()

    if "total_counts" not in adata.obs.columns:
        compute_cell_qc_metrics(adata)

    n_before = adata.n_obs
    keep = np.ones(n_before, dtype=bool)
    reasons: dict[str, int] = {}

    def _apply(mask: np.ndarray, reason: str) -> None:
        nonlocal keep
        removed_by_this = int(np.sum(keep & ~mask))
        reasons[reason] = removed_by_this
        keep &= mask

    if config.min_genes_per_cell is not None:
        _apply(adata.obs["n_genes_by_counts"].to_numpy() >= config.min_genes_per_cell, "min_genes_per_cell")

    if config.min_counts_per_cell is not None:
        _apply(adata.obs["total_counts"].to_numpy() >= config.min_counts_per_cell, "min_counts_per_cell")

    if config.max_counts_per_cell is not None:
        _apply(adata.obs["total_counts"].to_numpy() <= config.max_counts_per_cell, "max_counts_per_cell")

    if config.max_pct_mito is not None:
        _apply(adata.obs["pct_counts_mt"].to_numpy() <= config.max_pct_mito, "max_pct_mito")

    if config.max_pct_ribo is not None:
        _apply(adata.obs["pct_counts_ribo"].to_numpy() <= config.max_pct_ribo, "max_pct_ribo")

    if config.min_complexity is not None:
        _apply(adata.obs["complexity"].to_numpy() >= config.min_complexity, "min_complexity")

    if config.drop_mad_outliers:
        _apply(~adata.obs["is_mad_outlier"].to_numpy(), "mad_outlier")

    n_after = int(np.sum(keep))

    if n_after == 0:
        raise FilteringError(
            f"Cell filtering removed all {n_before} cells -- thresholds are too strict for this dataset."
        )

    filtered = adata[keep].copy()

    logger.info("Cell filtering: %d -> %d cells (%d removed)", n_before, n_after, n_before - n_after)

    return filtered, reasons


# =============================================================================
# Gene filtering
# =============================================================================

def filter_genes(adata: "AnnData", config: FilterConfig | None = None) -> tuple["AnnData", dict[str, int]]:
    """
    Apply configurable gene-level QC filters.

    Returns a *new* AnnData (input is never modified) plus a dict of how
    many genes each individual criterion removed.
    """

    config = config or FilterConfig()
    adata = adata.copy()

    n_before = adata.n_vars
    keep = np.ones(n_before, dtype=bool)
    reasons: dict[str, int] = {}

    def _apply(mask: np.ndarray, reason: str) -> None:
        nonlocal keep
        removed_by_this = int(np.sum(keep & ~mask))
        reasons[reason] = removed_by_this
        keep &= mask

    counts_per_gene = np.asarray(adata.X.sum(axis=0)).ravel()
    cells_per_gene = np.asarray((adata.X > 0).sum(axis=0)).ravel()

    if config.min_cells_per_gene is not None:
        _apply(cells_per_gene >= config.min_cells_per_gene, "min_cells_per_gene")

    if config.min_counts_per_gene is not None:
        _apply(counts_per_gene >= config.min_counts_per_gene, "min_counts_per_gene")

    if config.drop_constant_genes:
        # A gene with zero variance across all remaining cells (in a raw
        # count matrix this reduces to "expressed nowhere", since any
        # nonzero entry in a real count matrix already makes the column
        # non-constant across cells).
        _apply(cells_per_gene > 0, "constant_gene")

    # Duplicate gene names: keep the first occurrence only. Phase 1's
    # loaders already call var_names_make_unique(), so this is expected
    # to remove 0 genes on real data -- kept here as a defensive check,
    # not a rewrite of Phase 1 behavior.
    duplicated = adata.var_names.duplicated(keep="first")
    if duplicated.any():
        _apply(~duplicated, "duplicate_gene_name")

    n_after = int(np.sum(keep))

    if n_after == 0:
        raise FilteringError(
            f"Gene filtering removed all {n_before} genes -- thresholds are too strict for this dataset."
        )

    filtered = adata[:, keep].copy()

    logger.info("Gene filtering: %d -> %d genes (%d removed)", n_before, n_after, n_before - n_after)

    return filtered, reasons


# =============================================================================
# Combined
# =============================================================================

def filter_dataset(adata: "AnnData", config: FilterConfig | None = None, dataset_name: str = "") -> tuple["AnnData", FilterStats]:
    """
    Apply cell filtering followed by gene filtering, returning the
    filtered AnnData and a FilterStats record summarizing what changed.
    """

    config = config or FilterConfig()

    cells_before, genes_before = adata.n_obs, adata.n_vars

    filtered, cell_reasons = filter_cells(adata, config)
    filtered, gene_reasons = filter_genes(filtered, config)

    stats = FilterStats(
        dataset_name=dataset_name,
        cells_before=cells_before,
        cells_after=filtered.n_obs,
        cells_removed=cells_before - filtered.n_obs,
        genes_before=genes_before,
        genes_after=filtered.n_vars,
        genes_removed=genes_before - filtered.n_vars,
        removal_reasons={**cell_reasons, **gene_reasons},
    )

    return filtered, stats


__all__ = [
    "filter_cells",
    "filter_genes",
    "filter_dataset",
]
