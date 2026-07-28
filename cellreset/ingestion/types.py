"""
CELL-RESET v8.0
===============

types.py

Shared data structures used throughout the ingestion pipeline.

This module defines the common enums and dataclasses exchanged
between ingestion modules.

Responsibilities
----------------
- File type definitions
- Dataset metadata structures
- Validation result structures
- Processing result structures

This module intentionally contains no business logic.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any


# =============================================================================
# Supported File Types
# =============================================================================

class FileType(Enum):
    """
    Supported biological dataset formats.
    """

    CSV = "csv"
    TSV = "tsv"
    TXT = "txt"

    H5 = "h5"
    H5AD = "h5ad"

    MTX = "mtx"

    TENX = "10x"
    TENX_ARCHIVE = "10x_archive"

    UNKNOWN = "unknown"


# =============================================================================
# Dataset Category
# =============================================================================

class DatasetCategory(Enum):
    """
    Semantic role of a discovered dataset, orthogonal to its file format.

    SINGLE_CELL
        A scRNA-seq dataset intended to become a standardized AnnData object
        (e.g. a 10x directory/archive, or a per-cell expression CSV/H5AD).

    REFERENCE_TABLE
        A bulk reference table (e.g. DepMap CCLE/CRISPR data) consumed by
        later pipeline stages (functional validation). Not converted to
        AnnData by the ingestion pipeline.
    """

    SINGLE_CELL = "single_cell"
    REFERENCE_TABLE = "reference_table"
    UNKNOWN = "unknown"


# =============================================================================
# Dataset Metadata
# =============================================================================

@dataclass(slots=True)
class DatasetInfo:
    """
    Information describing one discovered dataset.
    """

    name: str

    path: Path

    file_type: FileType

    size_bytes: int

    extension: str

    is_directory: bool = False

    category: DatasetCategory = DatasetCategory.UNKNOWN

    # Grouping/provenance tag, e.g. a GEO accession ("GSE138267") shared by
    # many individual sample files. NOT used for uniqueness -- `name` is.
    source_hint: str | None = None

    @property
    def size_kb(self) -> float:
        return self.size_bytes / 1024

    @property
    def size_mb(self) -> float:
        return self.size_bytes / (1024 ** 2)

    @property
    def size_gb(self) -> float:
        return self.size_bytes / (1024 ** 3)

    @property
    def exists(self) -> bool:
        return self.path.exists()

    def __str__(self) -> str:

        return (
            f"{self.name} | "
            f"{self.file_type.value.upper()} | "
            f"{self.size_mb:.2f} MB"
        )


# =============================================================================
# Validation Results
# =============================================================================

@dataclass(slots=True)
class ValidationResult:
    """
    Results returned by validate.py.
    """

    valid: bool

    errors: list[str] = field(default_factory=list)

    warnings: list[str] = field(default_factory=list)

    statistics: dict[str, Any] = field(default_factory=dict)

    def add_error(self, message: str) -> None:
        self.errors.append(message)
        self.valid = False

    def add_warning(self, message: str) -> None:
        self.warnings.append(message)


# =============================================================================
# Metadata Container
# =============================================================================

@dataclass(slots=True)
class Metadata:
    """
    Standard metadata attached to AnnData objects.
    """

    dataset_name: str

    source_path: str

    file_type: str

    file_size: int

    cells: int

    genes: int

    load_time_seconds: float = 0.0

    processing_time_seconds: float = 0.0

    timestamp: str = ""

    additional: dict[str, Any] = field(default_factory=dict)


# =============================================================================
# Pipeline Result
# =============================================================================

@dataclass(slots=True)
class PipelineResult:
    """
    Result returned by the ingestion pipeline.
    """

    dataset: DatasetInfo

    success: bool

    output_path: Path | None = None

    metadata_path: Path | None = None

    validation_path: Path | None = None

    summary_path: Path | None = None

    runtime_seconds: float = 0.0

    message: str = ""

    errors: list[str] = field(default_factory=list)

    warnings: list[str] = field(default_factory=list)


# =============================================================================
# Module Exports
# =============================================================================

__all__ = [
    "FileType",
    "DatasetCategory",
    "DatasetInfo",
    "ValidationResult",
    "Metadata",
    "PipelineResult",
]