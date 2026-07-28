"""
CELL-RESET v8.0
================

Preprocessing Module (Phase 2)
-------------------------------

Public interface to the CELL-RESET Phase 2 preprocessing pipeline:
quality control, cell/gene filtering, normalization, highly-variable-gene
selection, multi-dataset harmonization/integration, and Harmony batch
correction.

Reads Phase 1 ingestion outputs (data/processed/single_cell/*.h5ad) and
never modifies them -- see cellreset.ingestion for Phase 1, which is
locked and untouched by this module.

Internal logic lives in submodules:
- qc.py
- filtering.py
- normalization.py
- hvg.py
- integration.py
- batch_correction.py
- reports.py
- visualization.py
- pipeline.py
- types.py
- exceptions.py
"""

from __future__ import annotations


# ============================================================
# PUBLIC API
# ============================================================

from .pipeline import run_preprocessing_pipeline

from .types import (
    PreprocessingConfig,
    QCConfig,
    FilterConfig,
    NormalizationConfig,
    HVGConfig,
    BatchCorrectionConfig,
)

from .exceptions import PreprocessingError


# ============================================================
# EXPORTS
# ============================================================

__all__ = [
    "run_preprocessing_pipeline",
    "PreprocessingConfig",
    "QCConfig",
    "FilterConfig",
    "NormalizationConfig",
    "HVGConfig",
    "BatchCorrectionConfig",
    "PreprocessingError",
]


__version__ = "8.0.0"
