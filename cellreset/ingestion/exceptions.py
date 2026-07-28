"""
CELL-RESET v8.0
================

Centralized exception system for the CELL-RESET pipeline.

Purpose
-------
Provides structured, interpretable, and biologically meaningful
exceptions throughout the project.

Used by:
- discover.py
- detection.py
- loaders.py
- validate.py
- metadata.py
- save.py
- pipeline.py
"""

from __future__ import annotations


# ============================================================================
# BASE EXCEPTION
# ============================================================================

class CellResetError(Exception):
    """
    Base exception for all CELL-RESET exceptions.
    """
    pass


# ============================================================================
# INGESTION ERRORS
# ============================================================================

class DiscoveryError(CellResetError):
    """
    Raised when dataset discovery fails.
    """
    pass


class LoaderError(CellResetError):
    """
    Raised when dataset loading fails.
    """
    pass


class MetadataError(CellResetError):
    """
    Raised when metadata collection fails.
    """
    pass


class SaveError(CellResetError):
    """
    Raised when processed outputs cannot be saved.
    """
    pass


# ============================================================================
# DATASET ERRORS
# ============================================================================

class DatasetNotFoundError(CellResetError):
    """
    Raised when a dataset path cannot be found.
    """
    pass


class UnsupportedFormatError(CellResetError):
    """
    Raised when a file format is unsupported.
    """
    pass


class CorruptedDatasetError(CellResetError):
    """
    Raised when a dataset is malformed or unreadable.
    """
    pass


class EmptyDatasetError(CellResetError):
    """
    Raised when a dataset contains zero cells or genes.
    """
    pass


class InvalidMatrixError(CellResetError):
    """
    Raised when an expression matrix is invalid.
    """
    pass


# ============================================================================
# VALIDATION ERRORS
# ============================================================================

class ValidationError(CellResetError):
    """
    Base class for validation failures.
    """
    pass


class ShapeMismatchError(ValidationError):
    """
    Raised when matrix dimensions are inconsistent.
    """
    pass


class MissingValuesError(ValidationError):
    """
    Raised when missing values exceed acceptable thresholds.
    """
    pass


class DuplicateFeatureError(ValidationError):
    """
    Raised when genes or cells are duplicated.
    """
    pass


class ConstantFeatureError(ValidationError):
    """
    Raised when features exhibit zero variance.
    """
    pass


# ============================================================================
# PIPELINE ERRORS
# ============================================================================

class PipelineError(CellResetError):
    """
    Raised when the pipeline encounters a fatal error.
    """
    pass


class StageExecutionError(PipelineError):
    """
    Raised when an individual pipeline stage fails.
    """
    pass


class ConfigurationError(PipelineError):
    """
    Raised when configuration values are invalid.
    """
    pass


# ============================================================================
# FILE SYSTEM ERRORS
# ============================================================================

class FileReadError(CellResetError):
    """
    Raised when a file cannot be read safely.
    """
    pass


class FileWriteError(CellResetError):
    """
    Raised when a file cannot be written safely.
    """
    pass


class DirectoryStructureError(CellResetError):
    """
    Raised when the expected project structure is invalid.
    """
    pass


# ============================================================================
# BIOLOGICAL / SCIENTIFIC ERRORS
# ============================================================================

class BiologicalValidationError(CellResetError):
    """
    Raised when biological assumptions are violated.
    """
    pass


class GeneMappingError(BiologicalValidationError):
    """
    Raised when gene identifiers cannot be mapped.
    """
    pass


class LowQualityDataError(BiologicalValidationError):
    """
    Raised when datasets fail predefined QC thresholds.
    """
    pass


# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

def format_error(error: Exception) -> str:
    """
    Convert an exception into a clean log-friendly string.

    Parameters
    ----------
    error
        The exception to format.

    Returns
    -------
    str
        Human-readable error message.
    """

    return f"{error.__class__.__name__}: {error}"