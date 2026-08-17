"""
CELL-RESET v8.0
================

marker_expression.py

Sources normalized expression for a curated marker-gene panel directly
from Phase 1's raw per-dataset outputs, for the cells that survived into
Phase 2's integrated object.

Why this exists
-----------------
Phase 2's integrated object (`integrated.h5ad`) only carries 9,306 genes
-- the strict intersection of each dataset's independently per-sample-QC
-filtered gene set (see cellreset/preprocessing/integration.py). A Phase
3 audit found that several genes this checklist requires (POU2F3, YAP1,
SLFN11, MYC, PTPRC, CD3D, CD68, ABCB1, ...) are absent from that
9,306-gene space -- not because they don't exist in the data, but because
Phase 2's per-sample min-cells-per-gene filter (threshold=3) drops a
sparsely-expressed gene in whichever individual dataset(s) happen to have
too few expressing cells, and the global intersection then propagates
that single dataset's dropout to every other dataset.

Confirmed by direct inspection: every one of these genes IS present in
Phase 1's raw (pre-QC) output for all 24 datasets that made it into the
integration (the sole per-27-dataset "missing" case in each was
GSE281740_sclc_cellranger, which is already excluded from integration
for the same reason -- see config/preprocessing.yaml). The one genuine
exception is PECAM1 (missing from Phase 1 raw in 19/24 datasets, i.e.
truly undetected in most of this PDX-derived cohort, not a filtering
artifact) -- CELL_TYPE_MARKERS uses CLDN5 for endothelial identity
instead.

This module does not modify Phase 1 or Phase 2 in any way. It reads
Phase 1's already-existing, unmodified single-cell h5ad files a second
time, for marker-scoring purposes only -- clustering, UMAP, and batch
correction all continue to run on Phase 2's real integrated embedding.

Normalization
--------------
Uses `integrated.obs["total_counts"]` (already computed by Phase 2's QC
step over each cell's per-sample-filtered gene set, ~17-21k genes) as the
per-cell size factor -- the same library-size-normalization convention
Phase 2's normalization.py uses, just applied to this marker-only slice
with the best available size-factor estimate rather than a noisy one
re-derived from ~70 genes.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Sequence
import logging

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

if TYPE_CHECKING:
    from anndata import AnnData
    from pathlib import Path

from cellreset.constants import PROCESSED_DIR, SINGLE_CELL_SUBDIR
from .exceptions import MarkerExpressionError
from .types import ALL_MARKER_GENES

logger = logging.getLogger(__name__)

# A marker gene missing from more than this fraction of a dataset's cells
# (i.e. absent from that many datasets' raw Phase 1 output) is dropped
# from the panel entirely rather than partially zero-imputed.
_MAX_MISSING_FRACTION = 0.5


def score_genes_n_bins(n_background_genes: int) -> int:
    """
    A safe `n_bins` for `sc.tl.score_genes()` given a small background
    gene pool (the marker-expression companion object has ~60 genes
    total, not the whole transcriptome). scanpy's default n_bins=25
    quantile-bins the *entire* gene pool and draws each target gene's
    control genes from its own bin; with few genes spread across 25
    bins, some bins end up with zero non-target candidates and
    score_genes raises "No control genes found in any cut."

    Scaling at ~10 genes/bin (rather than dividing evenly) leaves real
    margin: expression-level binning is inherently uneven (quantile ties,
    correlated marker panels sharing an expression regime), so a formula
    that only just clears "one gene per bin" on average still fails in
    practice. Below 30 background genes, expression-level control
    matching is not doing much useful work anyway (too few genes to bin
    meaningfully) -- collapse to effectively one dominant bin (n_bins=2;
    scanpy's own binning internally divides by `n_bins - 1`, so 1 is a
    guaranteed ZeroDivisionError, not a valid "single bin" request),
    which puts nearly every gene together and makes an eligible control
    gene overwhelmingly likely for any target gene.
    """

    if n_background_genes < 30:
        return 2
    return max(2, min(25, n_background_genes // 10))


def load_marker_expression(
    integrated: "AnnData",
    marker_genes: Sequence[str] = ALL_MARKER_GENES,
    single_cell_dir: "Path" = PROCESSED_DIR / SINGLE_CELL_SUBDIR,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Build a small companion AnnData (same obs_names/order as `integrated`)
    holding log-normalized expression for `marker_genes`, sourced from
    Phase 1 raw output. Suitable as input to `sc.tl.score_genes`.
    """

    if "dataset_name" not in integrated.obs.columns:
        raise MarkerExpressionError("integrated.obs is missing 'dataset_name' -- cannot map cells back to Phase 1 sources.")
    if "total_counts" not in integrated.obs.columns:
        raise MarkerExpressionError("integrated.obs is missing 'total_counts' -- cannot size-factor-normalize marker expression.")

    marker_genes = list(dict.fromkeys(marker_genes))  # de-dup, preserve order
    n_cells = integrated.n_obs
    n_genes = len(marker_genes)

    raw = np.full((n_cells, n_genes), np.nan, dtype=np.float32)
    gene_col = {g: i for i, g in enumerate(marker_genes)}

    obs_names = integrated.obs_names.to_numpy()
    dataset_of_cell = integrated.obs["dataset_name"].to_numpy()

    per_dataset_stats: dict[str, Any] = {}

    for dataset_name in pd.unique(dataset_of_cell):
        cell_mask = dataset_of_cell == dataset_name
        cell_rows = np.flatnonzero(cell_mask)

        source_path = single_cell_dir / f"{dataset_name}.h5ad"
        if not source_path.exists():
            raise MarkerExpressionError(f"Phase 1 raw output not found for {dataset_name!r}: {source_path}")

        source = ad.read_h5ad(source_path)

        # Recover each cell's original Phase 1 barcode: integrate_datasets()
        # (Phase 2) built obs_names as f"{original_barcode}-{dataset_name}"
        # via anndata.concat(index_unique="-", keys=dataset_names).
        suffix = f"-{dataset_name}"
        suffix_len = len(suffix)
        original_barcodes = [obs_names[i][:-suffix_len] for i in cell_rows]

        try:
            source_row_idx = source.obs_names.get_indexer(original_barcodes)
        except Exception as exc:
            raise MarkerExpressionError(f"Failed to map {dataset_name!r} cell barcodes back to Phase 1 output: {exc}") from exc

        if (source_row_idx < 0).any():
            n_unmatched = int((source_row_idx < 0).sum())
            raise MarkerExpressionError(
                f"{n_unmatched} cell(s) from {dataset_name!r} could not be matched back to Phase 1's raw barcodes."
            )

        genes_present = [g for g in marker_genes if g in source.var_names]
        genes_absent = [g for g in marker_genes if g not in source.var_names]

        if genes_present:
            gene_col_idx = source.var_names.get_indexer(genes_present)
            block = source.X[source_row_idx][:, gene_col_idx]
            block = np.asarray(block.todense()) if sp.issparse(block) else np.asarray(block)

            for local_j, gene in enumerate(genes_present):
                raw[cell_rows, gene_col[gene]] = block[:, local_j]

        per_dataset_stats[dataset_name] = {
            "n_cells": int(cell_mask.sum()),
            "genes_present": len(genes_present),
            "genes_absent": genes_absent,
        }

        del source

    # Genes absent from too large a share of cells are dropped outright;
    # the rest are zero-imputed for the (documented) minority of cells
    # whose source dataset never captured that gene.
    missing_fraction = np.isnan(raw).mean(axis=0)
    keep_mask = missing_fraction <= _MAX_MISSING_FRACTION
    dropped_genes = [g for g, keep in zip(marker_genes, keep_mask) if not keep]
    kept_genes = [g for g, keep in zip(marker_genes, keep_mask) if keep]

    if dropped_genes:
        logger.warning(
            "Dropping %d marker gene(s) missing from >%.0f%% of cells' source datasets: %s",
            len(dropped_genes), _MAX_MISSING_FRACTION * 100, dropped_genes,
        )

    kept = raw[:, keep_mask]
    imputed_mask = np.isnan(kept)
    n_imputed = int(imputed_mask.sum())
    kept = np.nan_to_num(kept, nan=0.0)

    # Size-factor normalization using Phase 2's already-computed
    # total_counts (library size over each cell's per-sample-filtered
    # gene set), then log1p -- same convention as normalization.py.
    total_counts = integrated.obs["total_counts"].to_numpy().astype(np.float64)
    total_counts = np.where(total_counts <= 0, 1.0, total_counts)  # guard against div-by-zero
    median_counts = float(np.median(total_counts))
    size_factor = (median_counts / total_counts).astype(np.float32)

    normalized = kept * size_factor[:, None]
    normalized = np.log1p(normalized).astype(np.float32)

    marker_adata = ad.AnnData(
        X=normalized,
        obs=pd.DataFrame(index=integrated.obs_names),
        var=pd.DataFrame(index=kept_genes),
    )

    stats: dict[str, Any] = {
        "n_markers_requested": len(marker_genes),
        "n_markers_kept": len(kept_genes),
        "markers_dropped": dropped_genes,
        "n_cells_gene_imputed": n_imputed,
        "per_dataset": per_dataset_stats,
    }

    logger.info(
        "Marker expression sourced from Phase 1 raw output: %d/%d markers kept, %d cell-gene entries zero-imputed",
        len(kept_genes), len(marker_genes), n_imputed,
    )

    return marker_adata, stats


__all__ = ["load_marker_expression"]
