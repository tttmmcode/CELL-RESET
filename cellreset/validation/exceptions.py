"""
CELL-RESET v8.0
================

Exceptions for the Phase 3 rigor / statistical-validation layer
(pseudobulk DE, circularity sensitivity, threshold sensitivity, TF
panel coverage, DepMap interface).

Reuses cellreset.ingestion.exceptions.CellResetError as the single
project-wide exception root, same pattern as cellreset.annotation.exceptions.
"""

from __future__ import annotations

from cellreset.ingestion.exceptions import CellResetError


class ValidationError(CellResetError):
    """Base exception for all Phase 3 rigor/validation errors."""
    pass


class PseudobulkError(ValidationError):
    """Raised when pseudobulk aggregation or pseudobulk DE fails."""
    pass


class CircularityAnalysisError(ValidationError):
    """Raised when the marker-panel-overlap sensitivity analysis fails."""
    pass


class SensitivityAnalysisError(ValidationError):
    """Raised when the threshold-perturbation sensitivity analysis fails."""
    pass


class TFPanelError(ValidationError):
    """Raised when TF panel loading or coverage analysis fails."""
    pass


class DepMapInterfaceError(ValidationError):
    """Raised when the DepMap reference-data interface fails."""
    pass


__all__ = [
    "CellResetError",
    "ValidationError",
    "PseudobulkError",
    "CircularityAnalysisError",
    "SensitivityAnalysisError",
    "TFPanelError",
    "DepMapInterfaceError",
]
