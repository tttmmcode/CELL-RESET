"""
CELL-RESET v8.0
================

qc.py

Quality-control metric computation for Phase 2 preprocessing.

Responsibilities
----------------
- Cell QC: gene counts, UMI counts, mitochondrial/ribosomal percentage,
  complexity ("novelty") score, MAD-based outlier flagging.
- Gene QC: low-abundance, duplicated, constant, invalid genes.
- Dataset QC: shape/missing-values/duplicate/corruption checks (delegates
  to the already-tested cellreset.ingestion.validate module rather than
  re-implementing the same structural checks).

This module never removes cells or genes -- see filtering.py. It only
computes and annotates.
"""

from __future__ import annotations

from dataclasses import asdict
from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from cellreset.ingestion.validate import validate_anndata

from .exceptions import QCError
from .types import QCConfig, QCSummary

logger = logging.getLogger(__name__)


# =============================================================================
# Cell QC
# =============================================================================

def compute_cell_qc_metrics(adata: "AnnData", config: QCConfig | None = None) -> "AnnData":
    """
    Annotate `adata.obs` with per-cell QC metrics, in place, and return it.

    Adds:
    - n_genes_by_counts, total_counts (via scanpy)
    - pct_counts_mt, pct_counts_ribo
    - complexity: log10(n_genes) / log10(total_counts), the standard
      "novelty score" used to flag low-complexity cells (debris/empty
      droplets look like few genes explaining a lot of counts)
    - is_mad_outlier: True if n_genes_by_counts, total_counts, or
      pct_counts_mt is more than `config.n_mads` MADs from the median
      (sc-best-practices adaptive QC convention)
    """

    config = config or QCConfig()

    adata.var["mt"] = adata.var_names.str.upper().str.startswith(config.mito_prefixes)
    adata.var["ribo"] = adata.var_names.str.upper().str.startswith(config.ribo_prefixes)

    try:
        sc.pp.calculate_qc_metrics(
            adata,
            qc_vars=["mt", "ribo"],
            percent_top=None,
            log1p=False,
            inplace=True,
        )
    except Exception as exc:
        raise QCError(f"Failed to compute QC metrics: {exc}") from exc

    with np.errstate(divide="ignore", invalid="ignore"):
        complexity = np.log10(adata.obs["n_genes_by_counts"].to_numpy() + 1) / np.log10(
            adata.obs["total_counts"].to_numpy() + 1
        )
    adata.obs["complexity"] = np.nan_to_num(complexity, nan=0.0, posinf=0.0, neginf=0.0)

    adata.obs["is_mad_outlier"] = _mad_outlier_mask(
        adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt"]],
        n_mads=config.n_mads,
    )

    return adata


def _mad_outlier_mask(metrics: pd.DataFrame, n_mads: float) -> np.ndarray:
    """
    True for any row where at least one column is more than `n_mads`
    median-absolute-deviations from that column's median. Operates on
    log1p of count-like metrics (n_genes_by_counts, total_counts) so the
    (typically right-skewed) distribution is roughly symmetric first,
    matching the standard scanpy/sc-best-practices recipe; pct_counts_mt
    is used as-is.
    """

    outlier = np.zeros(len(metrics), dtype=bool)

    for column in metrics.columns:
        values = metrics[column].to_numpy(dtype=float)
        transformed = np.log1p(values) if column != "pct_counts_mt" else values

        median = np.median(transformed)
        mad = np.median(np.abs(transformed - median))

        if mad == 0:
            continue

        deviation = np.abs(transformed - median) / (mad * 1.4826)  # 1.4826 -> consistent with std for normal data
        outlier |= deviation > n_mads

    return outlier


# =============================================================================
# Gene QC
# =============================================================================

def compute_gene_qc(adata: "AnnData", min_cells: int = 3) -> dict[str, int]:
    """
    Count (without removing) genes flagged by common gene-level QC checks.
    """

    n_cells_expressing = np.asarray((adata.X > 0).sum(axis=0)).ravel()

    low_abundance = int(np.sum(n_cells_expressing < min_cells))
    duplicated = int(adata.var_names.duplicated().sum())
    invalid = int(sum(1 for name in adata.var_names if not str(name).strip()))

    # Constant genes: identical value in every cell. Column max == column
    # min in dense terms; for sparse data a gene is constant only if it's
    # all-zero (any nonzero entry makes a real single-cell count matrix
    # non-constant across cells), so this reduces to the all-zero check.
    constant = int(np.sum(n_cells_expressing == 0))

    return {
        "n_low_abundance_genes": low_abundance,
        "n_duplicate_genes": duplicated,
        "n_constant_genes": constant,
        "n_invalid_genes": invalid,
    }


# =============================================================================
# Dataset QC
# =============================================================================

def compute_dataset_qc(adata: "AnnData", dataset_name: str) -> dict[str, Any]:
    """
    Structural dataset-level QC: shape, missing values, duplicate
    cells/genes, corrupted-matrix checks. Delegates to the existing,
    already-tested cellreset.ingestion.validate.validate_anndata rather
    than re-implementing the same checks.
    """

    report = validate_anndata(adata, dataset_name=dataset_name)

    return {
        "is_valid": report.is_valid,
        "n_cells": report.n_cells,
        "n_genes": report.n_genes,
        "missing_values_pct": report.missing_values_pct,
        "duplicate_cells": report.duplicate_cells,
        "duplicate_genes": report.duplicate_genes,
        "warnings": list(report.warnings),
        "errors": list(report.errors),
    }


# =============================================================================
# Combined QC Summary
# =============================================================================

def generate_qc_summary(adata: "AnnData", dataset_name: str, config: QCConfig | None = None) -> QCSummary:
    """
    Run cell QC, gene QC, and dataset QC, returning one combined,
    JSON-serializable summary. Does not modify `adata` beyond the
    QC annotations added by compute_cell_qc_metrics.
    """

    config = config or QCConfig()

    compute_cell_qc_metrics(adata, config)
    gene_qc = compute_gene_qc(adata)
    dataset_qc = compute_dataset_qc(adata, dataset_name)

    obs = adata.obs

    summary = QCSummary(
        dataset_name=dataset_name,
        n_cells=adata.n_obs,
        n_genes=adata.n_vars,
        median_genes_per_cell=float(obs["n_genes_by_counts"].median()) if adata.n_obs else 0.0,
        median_counts_per_cell=float(obs["total_counts"].median()) if adata.n_obs else 0.0,
        median_pct_mito=float(obs["pct_counts_mt"].median()) if adata.n_obs else 0.0,
        median_pct_ribo=float(obs["pct_counts_ribo"].median()) if adata.n_obs else 0.0,
        median_complexity=float(obs["complexity"].median()) if adata.n_obs else 0.0,
        n_mad_outlier_cells=int(obs["is_mad_outlier"].sum()) if adata.n_obs else 0,
        n_low_abundance_genes=gene_qc["n_low_abundance_genes"],
        n_duplicate_genes=gene_qc["n_duplicate_genes"],
        n_constant_genes=gene_qc["n_constant_genes"],
        n_invalid_genes=gene_qc["n_invalid_genes"],
        n_duplicate_cells=dataset_qc["duplicate_cells"],
        missing_values_pct=dataset_qc["missing_values_pct"],
        warnings=dataset_qc["warnings"],
        errors=dataset_qc["errors"],
    )

    logger.info(
        "QC summary for %s: %d cells, %d genes, %d MAD outliers",
        dataset_name,
        summary.n_cells,
        summary.n_genes,
        summary.n_mad_outlier_cells,
    )

    return summary


def qc_summary_to_dict(summary: QCSummary) -> dict[str, Any]:
    return asdict(summary)


__all__ = [
    "compute_cell_qc_metrics",
    "compute_gene_qc",
    "compute_dataset_qc",
    "generate_qc_summary",
    "qc_summary_to_dict",
]
