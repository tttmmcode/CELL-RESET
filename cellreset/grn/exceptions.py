"""
CELL-RESET v8.0
================

Exceptions for the Phase 5 GRN / master-regulator-discovery layer.
"""

from __future__ import annotations

from cellreset.ingestion.exceptions import CellResetError


class GRNError(CellResetError):
    """Base exception for all Phase 5 GRN errors."""
    pass


class GenePanelError(GRNError):
    """Raised when building the GRN input gene panel (TF + target recovery) fails."""
    pass


class CellScopeError(GRNError):
    """Raised when the stratified GRN cell-scope subsample cannot be built."""
    pass


class NetworkInferenceError(GRNError):
    """Raised when GRN network inference (ExtraTreesRegressor, the GENIE3-equivalent GRNBoost2/arboreto was replaced with) fails."""
    pass


class CandidateScoringError(GRNError):
    """Raised when candidate-regulator multi-evidence scoring fails."""
    pass


class PruningError(GRNError):
    """Raised when network edge pruning cannot proceed (malformed input, invalid parameters)."""
    pass


class DepMapSubtypeCheckError(GRNError):
    """Raised when the DepMap-vs-PDX subtype representativeness check cannot proceed."""
    pass


__all__ = [
    "CellResetError", "GRNError", "GenePanelError", "CellScopeError", "NetworkInferenceError",
    "CandidateScoringError", "PruningError", "DepMapSubtypeCheckError",
]
