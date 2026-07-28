"""
CELL-RESET v8.0
================

normalization.py

Library-size normalization, log1p transformation, and scaling.

Design principle
-----------------
Raw counts are never discarded: normalize() preserves them in
`adata.layers["counts"]`. Unlike the common scanpy tutorial convention,
this pipeline does NOT physically subset the gene dimension to HVGs
anywhere (hvg.py only flags `adata.var["highly_variable"]`, see its
docstring), so there is no risk of losing non-HVG genes and therefore no
need to additionally freeze a pre-subsetting snapshot in `adata.raw`
-- doing so would just duplicate the full matrix on disk for no benefit.
scale() is a separate, opt-in step that returns its own copy (z-scored,
clipped data is useful as PCA input but is not itself a biologically
interpretable expression value, so it's never allowed to silently become
the dataset's primary `.X`).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import NormalizationError
from .types import NormalizationConfig

logger = logging.getLogger(__name__)


def normalize(adata: "AnnData", config: NormalizationConfig | None = None) -> tuple["AnnData", dict[str, Any]]:
    """
    Library-size normalize (+log1p) an AnnData, preserving raw counts.

    Returns a *new* AnnData (input is never modified) plus a stats dict.
    """

    config = config or NormalizationConfig()
    adata = adata.copy()

    if adata.n_obs == 0:
        raise NormalizationError("Cannot normalize a dataset with zero cells.")

    counts_before = np.asarray(adata.X.sum(axis=1)).ravel()
    median_counts_before = float(np.median(counts_before))

    adata.layers["counts"] = adata.X.copy()

    try:
        sc.pp.normalize_total(adata, target_sum=config.target_sum)

        if config.log_transform:
            sc.pp.log1p(adata)

    except Exception as exc:
        raise NormalizationError(f"Normalization failed: {exc}") from exc

    counts_after = np.asarray(adata.layers["counts"].sum(axis=1)).ravel()

    stats = {
        "target_sum": config.target_sum,
        "log_transform": config.log_transform,
        "median_counts_before": median_counts_before,
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "raw_counts_preserved": bool(np.allclose(counts_after, counts_before)),
    }

    logger.info(
        "Normalized %d cells x %d genes (median counts before=%.1f)",
        adata.n_obs,
        adata.n_vars,
        median_counts_before,
    )

    return adata, stats


def scale(adata: "AnnData", config: NormalizationConfig | None = None) -> "AnnData":
    """
    Z-score genes and clip at `config.max_value`, returning a *new*
    AnnData intended for use as PCA input -- not a replacement for the
    normalized (log1p) data used everywhere else in the pipeline.
    """

    config = config or NormalizationConfig()
    adata = adata.copy()

    try:
        sc.pp.scale(adata, max_value=config.max_value)
    except Exception as exc:
        raise NormalizationError(f"Scaling failed: {exc}") from exc

    return adata


__all__ = [
    "normalize",
    "scale",
]
