"""
CELL-RESET v8.0
================

Cell-State Annotation Module (Phase 3)
----------------------------------------

Public interface to the CELL-RESET Phase 3 pipeline: PCA variance
diagnostics, neighbor graph + UMAP, Leiden clustering, malignant/immune/
stromal cell-type annotation, SCLC molecular subtype annotation
(ASCL1/NEUROD1/POU2F3/YAP1), therapy-resistance annotation, marker gene
analysis, and biological discovery synthesis.

Reads Phase 2 preprocessing outputs (data/processed/preprocessed/integrated/
integrated.h5ad) and Phase 1 raw single-cell outputs (for marker genes
absent from Phase 2's integrated gene space -- see marker_expression.py)
and never modifies either -- see cellreset.ingestion (Phase 1) and
cellreset.preprocessing (Phase 2), both locked and untouched by this module.

Internal logic lives in submodules:
- verification.py       (Part 1)
- dimensionality.py      (Part 2)
- neighbors.py           (Part 3)
- embedding.py           (Part 4)
- clustering.py          (Part 5)
- celltype.py            (Part 6)
- subtype.py             (Part 7)
- resistance.py          (Part 8)
- discovery.py           (Part 9)
- markers.py             (Part 10)
- visualization.py       (Part 11)
- reports.py             (Part 12)
- marker_expression.py   (shared infrastructure for Parts 6/7/8)
- pipeline.py            (orchestrator)
- types.py / exceptions.py
"""

from __future__ import annotations


# ============================================================
# PUBLIC API
# ============================================================

from .pipeline import run_annotation_pipeline

from .types import (
    AnnotationConfig,
    PCAConfig,
    NeighborsConfig,
    UMAPConfig,
    ClusteringConfig,
    MarkerAnalysisConfig,
    CellTypeConfig,
    SubtypeConfig,
    ResistanceConfig,
)

from .exceptions import AnnotationError


# ============================================================
# EXPORTS
# ============================================================

__all__ = [
    "run_annotation_pipeline",
    "AnnotationConfig",
    "PCAConfig",
    "NeighborsConfig",
    "UMAPConfig",
    "ClusteringConfig",
    "MarkerAnalysisConfig",
    "CellTypeConfig",
    "SubtypeConfig",
    "ResistanceConfig",
    "AnnotationError",
]


__version__ = "8.0.0"
