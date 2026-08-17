"""
CELL-RESET v8.0
================

Exceptions for the Phase 3 cell-state annotation pipeline.

Reuses cellreset.ingestion.exceptions.CellResetError as the single
project-wide exception root (Phase 1 owns that module and is locked --
this module only adds annotation-specific leaves under the same
hierarchy, it does not duplicate or move it).
"""

from __future__ import annotations

from cellreset.ingestion.exceptions import CellResetError


# ============================================================================
# ANNOTATION ERRORS
# ============================================================================

class AnnotationError(CellResetError):
    """
    Base exception for all Phase 3 annotation errors.
    """
    pass


class InputValidationError(AnnotationError):
    """
    Raised when the Phase 2 integrated input fails verification (Part 1) --
    missing embeddings, missing metadata, corrupted structure.
    """
    pass


class DimensionalityReductionError(AnnotationError):
    """
    Raised when PCA computation or variance analysis fails.
    """
    pass


class NeighborsError(AnnotationError):
    """
    Raised when nearest-neighbor graph construction fails.
    """
    pass


class EmbeddingError(AnnotationError):
    """
    Raised when UMAP embedding fails.
    """
    pass


class ClusteringError(AnnotationError):
    """
    Raised when Leiden clustering fails.
    """
    pass


class MarkerExpressionError(AnnotationError):
    """
    Raised when sourcing marker-gene expression from Phase 1 outputs fails.
    """
    pass


class MarkerAnalysisError(AnnotationError):
    """
    Raised when differential expression / marker ranking fails.
    """
    pass


class CellTypeAnnotationError(AnnotationError):
    """
    Raised when cell-type (malignant/immune/stromal) annotation fails.
    """
    pass


class SubtypeAnnotationError(AnnotationError):
    """
    Raised when SCLC molecular subtype annotation fails.
    """
    pass


class ResistanceAnnotationError(AnnotationError):
    """
    Raised when therapy-resistance annotation fails.
    """
    pass


__all__ = [
    "CellResetError",
    "AnnotationError",
    "InputValidationError",
    "DimensionalityReductionError",
    "NeighborsError",
    "EmbeddingError",
    "ClusteringError",
    "MarkerExpressionError",
    "MarkerAnalysisError",
    "CellTypeAnnotationError",
    "SubtypeAnnotationError",
    "ResistanceAnnotationError",
]
