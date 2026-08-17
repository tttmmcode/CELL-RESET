"""
CELL-RESET v8.0
================

cellreset.trajectory

Phase 4: PAGA topology + diffusion pseudotime on the malignant-cell
compartment, with explicit root-choice sensitivity and pseudobulk
-level (not per-cell) trajectory-associated gene testing. RNA velocity
is intentionally not implemented -- Phase 1 never captured spliced/
unspliced counts.

Pseudotime is not biological time -- see pseudotime.py's module
docstring, repeated in every report this package produces.
"""

from __future__ import annotations

from .exceptions import TrajectoryError
from .pipeline import run_trajectory_pipeline
from .types import TrajectoryConfig

__all__ = ["run_trajectory_pipeline", "TrajectoryError", "TrajectoryConfig"]
