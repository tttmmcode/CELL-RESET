"""
CELL-RESET v8.0
================

cellreset.grn

Phase 5: GRN input construction (TF panel + Phase-1-raw-recovered
expression), a principled malignant-cell subsample, and GRNBoost2
(arboreto) network inference -- smoke-tested before any full run.

Does not modify cellreset.annotation, cellreset.validation, or
cellreset.trajectory -- reads their saved outputs and reuses their
tested infrastructure (marker_expression.py, tf_panel.py) directly.
"""

from __future__ import annotations

from .exceptions import GRNError
from .types import GRNConfig

__all__ = ["GRNError", "GRNConfig"]
