"""
CELL-RESET v8.0
================

Metadata extraction and attachment.

Purpose
-------
Build a standardized Metadata record for a loaded dataset (AnnData or a
reference-table DataFrame), and attach that record to AnnData objects so
provenance travels with the data (dataset name, source path, format,
shape, timing) rather than living only in a separate JSON file.

This module never loads or discovers datasets -- see loaders.py and
discover.py.
"""

from __future__ import annotations

from datetime import datetime
from typing import Any, TYPE_CHECKING, Union
import logging

import pandas as pd

if TYPE_CHECKING:
    from anndata import AnnData

from .types import DatasetInfo, Metadata

logger = logging.getLogger(__name__)


# ============================================================================
# Metadata Extraction
# ============================================================================

def extract_metadata(
    dataset: DatasetInfo,
    data: Union["AnnData", pd.DataFrame],
    load_time_seconds: float = 0.0,
) -> Metadata:
    """
    Build a standardized Metadata record for a loaded dataset.

    For an AnnData object: cells/genes = n_obs/n_vars.
    For a reference-table DataFrame: cells/genes = n_rows/n_columns
    (the field names are reused for schema simplicity; `additional`
    marks it explicitly as a reference table).
    """

    is_dataframe = isinstance(data, pd.DataFrame)

    n_rows, n_cols = data.shape

    additional: dict[str, Any] = {
        "category": dataset.category.value,
        "is_reference_table": is_dataframe,
        "source_hint": dataset.source_hint,
    }

    metadata = Metadata(
        dataset_name=dataset.name,
        # .resolve() normalizes drive-letter/path-segment casing to the OS's
        # canonical form (DEF-013/REPRO-007) -- without it, source_path's
        # exact string varies depending on how the pipeline was invoked
        # (e.g. "c:\..." vs "C:\...", confirmed identical after resolution),
        # a spurious inconsistency with no scientific meaning.
        source_path=str(dataset.path.resolve()),
        file_type=dataset.file_type.value,
        file_size=dataset.size_bytes,
        cells=n_rows,
        genes=n_cols,
        load_time_seconds=load_time_seconds,
        timestamp=datetime.now().isoformat(timespec="seconds"),
        additional=additional,
    )

    logger.info(
        "Extracted metadata for %s: %d x %d (%s)",
        dataset.name,
        n_rows,
        n_cols,
        "reference table" if is_dataframe else "AnnData",
    )

    return metadata


# ============================================================================
# Metadata Attachment (AnnData only)
# ============================================================================

def attach_metadata_to_anndata(adata: "AnnData", metadata: Metadata) -> "AnnData":
    """
    Attach a Metadata record to an AnnData object's `.uns`, so provenance
    travels with the data itself.
    """

    adata.uns["cellreset_metadata"] = {
        "dataset_name": metadata.dataset_name,
        "source_path": metadata.source_path,
        "file_type": metadata.file_type,
        "file_size": metadata.file_size,
        "cells": metadata.cells,
        "genes": metadata.genes,
        "load_time_seconds": metadata.load_time_seconds,
        "processing_time_seconds": metadata.processing_time_seconds,
        "timestamp": metadata.timestamp,
        **metadata.additional,
    }

    return adata


__all__ = [
    "extract_metadata",
    "attach_metadata_to_anndata",
]
