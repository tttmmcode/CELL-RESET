"""
CELL-RESET v8.0
================

Exceptions for the Phase 2 preprocessing pipeline.

Reuses cellreset.ingestion.exceptions.CellResetError as the single
project-wide exception root (Phase 1 owns that module and is locked --
this module only adds preprocessing-specific leaves under the same
hierarchy, it does not duplicate or move it).
"""

from __future__ import annotations

from cellreset.ingestion.exceptions import CellResetError


# ============================================================================
# PREPROCESSING ERRORS
# ============================================================================

class PreprocessingError(CellResetError):
    """
    Base exception for all Phase 2 preprocessing errors.
    """
    pass


class QCError(PreprocessingError):
    """
    Raised when quality-control metric computation fails.
    """
    pass


class FilteringError(PreprocessingError):
    """
    Raised when cell or gene filtering fails or removes an entire dataset.
    """
    pass


class NormalizationError(PreprocessingError):
    """
    Raised when normalization or log-transformation fails.
    """
    pass


class HVGError(PreprocessingError):
    """
    Raised when highly-variable-gene selection fails.
    """
    pass


class IntegrationError(PreprocessingError):
    """
    Raised when multi-dataset harmonization/integration fails.
    """
    pass


class BatchCorrectionError(PreprocessingError):
    """
    Raised when batch correction fails.
    """
    pass


__all__ = [
    "CellResetError",
    "PreprocessingError",
    "QCError",
    "FilteringError",
    "NormalizationError",
    "HVGError",
    "IntegrationError",
    "BatchCorrectionError",
]
