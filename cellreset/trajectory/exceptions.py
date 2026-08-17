"""
CELL-RESET v8.0
================

Exceptions for the Phase 4 trajectory (PAGA / diffusion pseudotime) layer.
"""

from __future__ import annotations

from cellreset.ingestion.exceptions import CellResetError


class TrajectoryError(CellResetError):
    """Base exception for all Phase 4 trajectory errors."""
    pass


class PAGAError(TrajectoryError):
    """Raised when PAGA graph construction fails."""
    pass


class PseudotimeError(TrajectoryError):
    """Raised when diffusion map / diffusion pseudotime computation fails."""
    pass


class TrajectoryGeneError(TrajectoryError):
    """Raised when trajectory-associated gene analysis fails."""
    pass


__all__ = ["CellResetError", "TrajectoryError", "PAGAError", "PseudotimeError", "TrajectoryGeneError"]
