"""
CELL-RESET v8.0
================

cellreset.validation

Phase 3 rigor / statistical-validation layer: pseudobulk differential
expression (fixes cell-level pseudoreplication), marker-panel-overlap
circularity sensitivity, threshold-perturbation sensitivity, TF
gene-space coverage for Phase 5 readiness, and a DepMap external
-validation interface.

Does not modify cellreset.annotation (Phase 3) in any way -- reads its
saved output (`annotated.h5ad`) and adds a confirmatory analysis layer
on top.
"""

from __future__ import annotations

from .exceptions import ValidationError
from .pipeline import run_validation_pipeline
from .types import (
    CircularityConfig,
    DepMapConfig,
    PseudobulkConfig,
    SensitivityConfig,
    TFPanelConfig,
    ValidationConfig,
)

__all__ = [
    "run_validation_pipeline",
    "ValidationError",
    "ValidationConfig",
    "PseudobulkConfig",
    "CircularityConfig",
    "SensitivityConfig",
    "TFPanelConfig",
    "DepMapConfig",
]
