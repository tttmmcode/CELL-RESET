"""
CELL-RESET v8.0
================

Validation Engine for biological datasets.

Purpose:
--------
Ensures datasets are structurally and biologically valid BEFORE preprocessing.

This module does NOT modify data.
Only checks + reports issues.

Designed for:
- scRNA-seq (AnnData-compatible)
- bulk RNA-seq
- 10x Genomics outputs
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Dict, List, Optional, Tuple
import importlib
import logging

try:
    import numpy as np  # type: ignore
except ImportError:
    np = None

if TYPE_CHECKING:
    from anndata import AnnData

# Optional dependency handling (important for robustness)
try:
    pd = importlib.import_module("pandas")
except ImportError:
    pd = None

try:
    sp = importlib.import_module("scipy.sparse")
except ImportError:
    sp = None


logger = logging.getLogger(__name__)


def _require_numpy():
    if np is None:
        raise ImportError("NumPy is required for dataset validation")
    return np


# ============================================================
# Validation Report Object
# ============================================================

@dataclass
class ValidationReport:
    dataset_name: str
    is_valid: bool

    n_cells: int
    n_genes: int

    missing_values_pct: float
    duplicate_genes: int
    duplicate_cells: int

    constant_genes: int
    constant_cells: int

    warnings: List[str]
    errors: List[str]

    def summary(self) -> str:
        return (
            f"{self.dataset_name} | "
            f"VALID={self.is_valid} | "
            f"{self.n_cells} cells | "
            f"{self.n_genes} genes | "
            f"{self.missing_values_pct:.2f}% missing"
        )


# ============================================================
# Core Validation Functions
# ============================================================

def _is_sparse(matrix) -> bool:
    return sp is not None and sp.issparse(matrix)


def validate_shape(matrix) -> Tuple[int, int]:
    """Return (cells, genes)."""

    if matrix is None:
        raise ValueError("Matrix is None")

    return matrix.shape[0], matrix.shape[1]


def validate_missing(matrix) -> float:
    """
    Compute missing value percentage.
    Works for dense and sparse matrices.
    """

    if _is_sparse(matrix):
        # sparse matrices: missing assumed as implicit zeros
        return 0.0

    total = matrix.size
    missing = np.isnan(matrix).sum()

    return float((missing / total) * 100) if total > 0 else 0.0


# Row/column exact-duplicate and constant-feature checks require an
# O(rows x cols) dense comparison (np.unique(..., axis=...) sorts whole
# rows/columns lexicographically). For scRNA-seq-scale matrices (thousands
# of cells x tens of thousands of genes) that's both slow and memory-heavy
# once densified, so it's skipped above this many elements -- a QC nicety,
# not a correctness requirement.
MAX_DENSE_VALIDATION_ELEMENTS = 5_000_000


def validate_duplicates(matrix, axis: int = 0) -> int:
    """
    Detect duplicate rows or columns.

    axis=0 → cells
    axis=1 → genes
    """

    if matrix.shape[0] * matrix.shape[1] > MAX_DENSE_VALIDATION_ELEMENTS:
        logger.info(
            "Skipping exact duplicate check on a %sx%s matrix (too large)",
            matrix.shape[0],
            matrix.shape[1],
        )
        return 0

    if _is_sparse(matrix):
        matrix = matrix.toarray()

    try:
        _, counts = np.unique(matrix, axis=axis, return_counts=True)
        return int(np.sum(counts > 1))
    except (TypeError, ValueError, MemoryError) as exc:
        # Narrowed from a bare `except Exception` (DEF-026/STAT-006): these
        # are the expected ways np.unique can fail on a real matrix (dtype
        # incompatibility, degenerate shape, out-of-memory on the dense
        # array). Logged explicitly so "0" here is legible as "check could
        # not run," never confused with a genuine zero-duplicates result.
        # Anything else (e.g. AttributeError from a real bug) propagates.
        logger.warning(
            "Duplicate check on a %sx%s matrix (axis=%d) could not run (%s: %s) -- "
            "returning 0, which means 'not verified,' not 'confirmed zero duplicates.'",
            matrix.shape[0], matrix.shape[1], axis, type(exc).__name__, exc,
        )
        return 0


def validate_constant_features(matrix, axis: int = 0) -> int:
    """
    Detect constant rows/columns.
    """

    if matrix.shape[0] == 0 or matrix.shape[1] == 0:
        # An empty matrix has no rows/columns to index into (matrix[[0], :]
        # below would raise IndexError) and trivially has no constant
        # features either way.
        return 0

    if matrix.shape[0] * matrix.shape[1] > MAX_DENSE_VALIDATION_ELEMENTS:
        logger.info(
            "Skipping exact constant-feature check on a %sx%s matrix (too large)",
            matrix.shape[0],
            matrix.shape[1],
        )
        return 0

    if _is_sparse(matrix):
        matrix = matrix.toarray()

    if axis == 0:
        return int(np.sum(np.all(matrix == matrix[:, [0]], axis=1)))
    else:
        return int(np.sum(np.all(matrix == matrix[[0], :], axis=0)))


def validate_matrix_basic(matrix) -> Dict[str, float]:
    """
    Basic numeric validation for expression matrix.

    For sparse matrices, checks only the stored (nonzero) entries --
    implicit zeros can never be negative/inf/nan, so this avoids
    densifying large matrices just to scan mostly-zero values.
    """

    if _is_sparse(matrix):
        values = matrix.tocoo().data
    else:
        values = matrix

    issues = {
        "negative_values": float(np.sum(values < 0)),
        "inf_values": float(np.sum(np.isinf(values))),
        "nan_values": float(np.sum(np.isnan(values))),
    }

    return issues


# ============================================================
# Main Validation Pipeline
# ============================================================

def validate_dataset(
    dataset_name: str,
    matrix,
    gene_names: Optional[List[str]] = None,
    cell_names: Optional[List[str]] = None,
    strict: bool = False,
) -> ValidationReport:
    """
    Full validation pipeline for a dataset.

    Parameters
    ----------
    dataset_name
        Name of dataset

    matrix
        Expression matrix (numpy or sparse)

    gene_names
        Optional gene list

    cell_names
        Optional cell list

    strict
        If True → raise errors on invalid structure

    Returns
    -------
    ValidationReport
    """

    warnings: List[str] = []
    errors: List[str] = []

    # -------------------------
    # Shape validation
    # -------------------------
    try:
        n_cells, n_genes = validate_shape(matrix)
    except Exception as e:
        raise ValueError(f"Invalid matrix shape: {e}")

    # -------------------------
    # Missing values
    # -------------------------
    missing_pct = validate_missing(matrix)

    if missing_pct > 20:
        warnings.append("High missing value percentage detected")

    # -------------------------
    # Duplicates
    # -------------------------
    dup_cells = validate_duplicates(matrix, axis=0)
    dup_genes = validate_duplicates(matrix, axis=1)

    if dup_cells > 0:
        warnings.append(f"{dup_cells} duplicate cell profiles detected")

    if dup_genes > 0:
        warnings.append(f"{dup_genes} duplicate genes detected")

    # -------------------------
    # Constant features
    # -------------------------
    const_cells = validate_constant_features(matrix, axis=0)
    const_genes = validate_constant_features(matrix, axis=1)

    if const_genes > 0:
        warnings.append("Constant gene expression detected")

    # -------------------------
    # Numeric sanity checks
    # -------------------------
    numeric_issues = validate_matrix_basic(matrix)

    if numeric_issues["negative_values"] > 0:
        warnings.append("Negative expression values detected")

    if numeric_issues["inf_values"] > 0:
        errors.append("Infinite values found in dataset")

    if numeric_issues["nan_values"] > 0:
        errors.append("NaN values found in dataset")

    # -------------------------
    # Gene / cell name checks
    # -------------------------
    if gene_names is not None:
        if len(set(gene_names)) != len(gene_names):
            warnings.append("Duplicate gene names found")

    if cell_names is not None:
        if len(set(cell_names)) != len(cell_names):
            warnings.append("Duplicate cell IDs found")

    # -------------------------
    # Final decision
    # -------------------------
    is_valid = len(errors) == 0

    if strict and not is_valid:
        raise ValueError(f"Dataset {dataset_name} failed validation: {errors}")

    report = ValidationReport(
        dataset_name=dataset_name,
        is_valid=is_valid,
        n_cells=n_cells,
        n_genes=n_genes,
        missing_values_pct=missing_pct,
        duplicate_genes=dup_genes,
        duplicate_cells=dup_cells,
        constant_genes=const_genes,
        constant_cells=const_cells,
        warnings=warnings,
        errors=errors,
    )

    logger.info(report.summary())

    return report


# ============================================================
# AnnData Convenience Wrapper
# ============================================================

def validate_anndata(
    adata: "AnnData",
    dataset_name: str,
    strict: bool = False,
) -> ValidationReport:
    """
    Validate an AnnData object directly, without the caller having to
    pull `.X`/`.obs_names`/`.var_names` out by hand.

    This is the entry point pipeline.py uses; validate_dataset() above
    remains the lower-level, matrix-based API for callers that don't
    have (or want) an AnnData object.
    """

    _require_numpy()

    return validate_dataset(
        dataset_name=dataset_name,
        matrix=adata.X,
        gene_names=list(adata.var_names),
        cell_names=list(adata.obs_names),
        strict=strict,
    )


__all__ = [
    "ValidationReport",
    "validate_shape",
    "validate_missing",
    "validate_duplicates",
    "validate_constant_features",
    "validate_matrix_basic",
    "validate_dataset",
    "validate_anndata",
]