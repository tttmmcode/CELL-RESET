"""
CELL-RESET v8.0
================

Global project constants.

Purpose
-------
Stores constants shared across the CELL-RESET pipeline.

Used by:
- discover.py
- detection.py
- loaders.py
- validate.py
- metadata.py
- save.py
- pipeline.py
"""

from __future__ import annotations

from pathlib import Path


# ============================================================================
# PROJECT INFORMATION
# ============================================================================

PROJECT_NAME = "CELL-RESET"
PROJECT_VERSION = "v8.0"


# ============================================================================
# DIRECTORY STRUCTURE
# ============================================================================

PROJECT_ROOT = Path.cwd()

DATA_DIR = PROJECT_ROOT / "data"

RAW_DIR = DATA_DIR / "raw"
INTERIM_DIR = DATA_DIR / "interim"
PROCESSED_DIR = DATA_DIR / "processed"
EXTERNAL_DIR = DATA_DIR / "external"
CACHE_DIR = DATA_DIR / "cache"

# NOTE: results/ is a top-level project directory (results/logs,
# results/reports), not nested under data/ -- matches the project's
# actual on-disk layout and where historical run logs already live.
RESULTS_DIR = PROJECT_ROOT / "results"

SINGLE_CELL_SUBDIR = "single_cell"
REFERENCE_TABLE_SUBDIR = "reference"

# Phase 2 (preprocessing) output tree, nested under PROCESSED_DIR alongside
# the Phase 1 single_cell/reference outputs it reads from (never writes
# into those directories -- see cellreset/preprocessing).
PREPROCESSED_DIR = PROCESSED_DIR / "preprocessed"
PREPROCESSED_PER_SAMPLE_SUBDIR = "per_sample"
PREPROCESSED_INTEGRATED_SUBDIR = "integrated"

# Phase 3 (cell-state annotation) output tree, nested under PROCESSED_DIR
# alongside Phase 2's output it reads from (never writes into that
# directory -- see cellreset/annotation).
ANNOTATED_DIR = PROCESSED_DIR / "annotated"


# ============================================================================
# SUPPORTED FILE TYPES
# ============================================================================

SUPPORTED_EXTENSIONS = {
    ".csv",
    ".tsv",
    ".txt",
    ".h5",
    ".h5ad",
    ".mtx",
}


TEMP_EXTENSIONS = {
    ".tmp",
    ".temp",
    ".bak",
    ".swp",
}


IGNORE_EXTENSIONS = {
    ".ipynb",
    ".log",
}


IGNORE_FILENAMES = {
    ".DS_Store",
    "Thumbs.db",
}


# ============================================================================
# 10x GENOMICS REQUIREMENTS
# ============================================================================

TENX_REQUIRED_FILES = {
    "matrix.mtx",
    "barcodes.tsv",
}


TENX_FEATURE_FILES = {
    "features.tsv",
    "features.tsv.gz",
    "genes.tsv",
    "genes.tsv.gz",
}


# ============================================================================
# OUTPUT FILE NAMES
# ============================================================================

ADATA_FILENAME = "dataset.h5ad"

METADATA_FILENAME = "metadata.json"

VALIDATION_FILENAME = "validation.json"

PROCESSING_FILENAME = "processing.json"


# ============================================================================
# LOGGING
# ============================================================================

DEFAULT_LOG_LEVEL = "INFO"

LOG_FILENAME = "pipeline.log"


# ============================================================================
# VALIDATION CONSTANTS
# ============================================================================

MINIMUM_CELLS = 1
MINIMUM_GENES = 1

MAX_MISSING_VALUE_PERCENTAGE = 50.0


# ============================================================================
# SCIENTIFIC CONSTANTS
# ============================================================================

ORGANISM_HUMAN = "Homo sapiens"

SCLC = "Small Cell Lung Cancer"


# ============================================================================
# PIPELINE STAGES
# ============================================================================

PIPELINE_STAGES = [
    "Discovery",
    "Detection",
    "Loading",
    "Validation",
    "Metadata",
    "Saving",
]


# ============================================================================
# EXPORTS
# ============================================================================

__all__ = [
    "PROJECT_NAME",
    "PROJECT_VERSION",
    "PROJECT_ROOT",
    "DATA_DIR",
    "RAW_DIR",
    "INTERIM_DIR",
    "PROCESSED_DIR",
    "RESULTS_DIR",
    "EXTERNAL_DIR",
    "CACHE_DIR",
    "SINGLE_CELL_SUBDIR",
    "REFERENCE_TABLE_SUBDIR",
    "PREPROCESSED_DIR",
    "PREPROCESSED_PER_SAMPLE_SUBDIR",
    "PREPROCESSED_INTEGRATED_SUBDIR",
    "ANNOTATED_DIR",
    "SUPPORTED_EXTENSIONS",
    "TEMP_EXTENSIONS",
    "IGNORE_EXTENSIONS",
    "IGNORE_FILENAMES",
    "TENX_REQUIRED_FILES",
    "TENX_FEATURE_FILES",
    "ADATA_FILENAME",
    "METADATA_FILENAME",
    "VALIDATION_FILENAME",
    "PROCESSING_FILENAME",
    "DEFAULT_LOG_LEVEL",
    "LOG_FILENAME",
    "MINIMUM_CELLS",
    "MINIMUM_GENES",
    "MAX_MISSING_VALUE_PERCENTAGE",
    "ORGANISM_HUMAN",
    "SCLC",
    "PIPELINE_STAGES",
]