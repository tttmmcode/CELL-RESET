"""
CELL-RESET v8.0
================

Configuration loading utilities.

Purpose
-------
Load YAML configuration (pipeline paths/settings, dataset registry) with
safe fallbacks to cellreset.constants defaults when config files are
missing, empty, or incomplete.

Design principle
-----------------
Config augments the pipeline, it never gates it: a missing or empty
config/*.yaml must never crash ingestion. Every loader here degrades to
sensible defaults / heuristics instead of raising.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional
import logging

import yaml

from cellreset.constants import (
    PROJECT_ROOT,
    RAW_DIR,
    INTERIM_DIR,
    PROCESSED_DIR,
    EXTERNAL_DIR,
    RESULTS_DIR,
    SINGLE_CELL_SUBDIR,
    REFERENCE_TABLE_SUBDIR,
)
logger = logging.getLogger(__name__)


# ============================================================================
# Paths
# ============================================================================

CONFIG_DIR = PROJECT_ROOT / "config"
CONFIG_PATH = CONFIG_DIR / "config.yaml"
DATASETS_PATH = CONFIG_DIR / "datasets.yaml"
PREPROCESSING_CONFIG_PATH = CONFIG_DIR / "preprocessing.yaml"
ANNOTATION_CONFIG_PATH = CONFIG_DIR / "annotation.yaml"


# ============================================================================
# Defaults (used whenever config.yaml is missing/empty/partial)
# ============================================================================

DEFAULT_CONFIG: Dict[str, Any] = {
    "paths": {
        "raw_dir": str(RAW_DIR),
        "interim_dir": str(INTERIM_DIR),
        "processed_dir": str(PROCESSED_DIR),
        "external_dir": str(EXTERNAL_DIR),
        "single_cell_subdir": SINGLE_CELL_SUBDIR,
        "reference_subdir": REFERENCE_TABLE_SUBDIR,
    },
    "logging": {
        "level": "INFO",
        "log_dir": str(RESULTS_DIR / "logs"),
    },
    "ingestion": {
        "fail_fast": False,
    },
}

# Filename substrings that identify a bulk reference table when a dataset
# isn't found in the config registry.
REFERENCE_TABLE_NAME_HINTS = ("ccle", "crispr", "sample_info", "depmap")

# Default Phase 2 preprocessing parameters -- kept here (rather than only
# in cellreset.preprocessing.types) so a missing/partial
# config/preprocessing.yaml degrades the same defensive way as
# config/config.yaml does for ingestion.
DEFAULT_PREPROCESSING_CONFIG: Dict[str, Any] = {
    "qc": {
        "mito_prefixes": ["MT-"],
        "ribo_prefixes": ["RPS", "RPL"],
        "n_mads": 5.0,
    },
    "filtering": {
        "min_genes_per_cell": 200,
        "min_counts_per_cell": None,
        "max_counts_per_cell": None,
        "max_pct_mito": 20.0,
        "max_pct_ribo": 100.0,
        "min_complexity": None,
        "drop_mad_outliers": False,
        "min_cells_per_gene": 3,
        "min_counts_per_gene": None,
        "drop_constant_genes": True,
    },
    "normalization": {
        "target_sum": None,
        "log_transform": True,
        "scale": True,
        "max_value": 10.0,
    },
    "hvg": {
        "n_top_genes": 2000,
        "flavor": "seurat",
        "batch_key": "dataset_name",
    },
    "batch_correction": {
        "method": "harmony",
        "batch_key": "dataset_name",
        "n_pcs": 50,
    },
    "integration": {
        "exclude_datasets": [],
    },
}

# Default Phase 3 (cell-state annotation) parameters -- kept here for the
# same reason DEFAULT_PREPROCESSING_CONFIG is: config/annotation.yaml
# must degrade gracefully if missing/partial. Marker gene panels
# themselves live in cellreset.annotation.types (domain-knowledge
# constants, not typically user-tuned), not here.
DEFAULT_ANNOTATION_CONFIG: Dict[str, Any] = {
    "pca": {
        "max_pcs": 50,
        "random_state": 0,
        "elbow_relative_threshold": 0.10,
    },
    "neighbors": {
        "use_rep": "X_pca_harmony",
        "n_neighbors": 15,
        "metric": "euclidean",
        "random_state": 0,
        "candidate_n_neighbors": [10, 15, 30],
    },
    "umap": {
        "min_dist": 0.5,
        "spread": 1.0,
        "random_state": 0,
    },
    "clustering": {
        "resolutions": [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5],
        "default_resolution": 0.8,
        "flavor": "igraph",
        "n_iterations": 2,
        "random_state": 0,
        "silhouette_max_cells": 5000,
        "silhouette_tolerance": 0.25,
        "small_cluster_cell_threshold": 50,
    },
    "markers": {
        "method": "wilcoxon",
        "n_genes": 50,
        "min_log2fc": 1.0,
        "max_pval_adj": 0.05,
    },
    "celltype": {
        "malignant_score_threshold": 0.1,
        "immune_ptprc_expressed_threshold": 0.5,
        "lineage_score_threshold": 0.1,
    },
    "subtype": {
        "subtype_score_threshold": 0.1,
        "neuroendocrine_score_threshold": 0.1,
        "hybrid_margin": 0.05,
    },
    "resistance": {
        "resistant_percentile": 0.75,
        "sensitive_percentile": 0.25,
    },
}


# ============================================================================
# YAML helpers
# ============================================================================

def _read_yaml(path: Path) -> Dict[str, Any]:
    """
    Safely read a YAML file. Returns {} if the file is missing, empty,
    or fails to parse -- never raises.
    """

    if not path.exists():
        return {}

    try:
        with path.open("r", encoding="utf-8") as file:
            data = yaml.safe_load(file)

    except yaml.YAMLError as exc:
        logger.warning("Could not parse YAML config %s: %s", path, exc)
        return {}

    return data or {}


# ============================================================================
# Public API
# ============================================================================

def load_config(path: Optional[Path] = None) -> Dict[str, Any]:
    """
    Load config/config.yaml, merged over DEFAULT_CONFIG.

    A missing file, an empty file, or a file with only some sections
    filled in are all handled gracefully.
    """

    overrides = _read_yaml(path or CONFIG_PATH)

    merged: Dict[str, Any] = {}

    for section, defaults in DEFAULT_CONFIG.items():
        section_override = overrides.get(section) if isinstance(overrides, dict) else None
        section_override = section_override if isinstance(section_override, dict) else {}
        merged[section] = {**defaults, **section_override}

    return merged


def load_preprocessing_config(path: Optional[Path] = None) -> Dict[str, Any]:
    """
    Load config/preprocessing.yaml, merged over DEFAULT_PREPROCESSING_CONFIG.

    Same degrade-to-defaults contract as load_config(): a missing file,
    an empty file, or a file with only some sections filled in are all
    handled gracefully -- preprocessing must never fail to run merely
    because this YAML is absent or partial.
    """

    overrides = _read_yaml(path or PREPROCESSING_CONFIG_PATH)

    merged: Dict[str, Any] = {}

    for section, defaults in DEFAULT_PREPROCESSING_CONFIG.items():
        section_override = overrides.get(section) if isinstance(overrides, dict) else None
        section_override = section_override if isinstance(section_override, dict) else {}
        merged[section] = {**defaults, **section_override}

    return merged


def load_annotation_config(path: Optional[Path] = None) -> Dict[str, Any]:
    """
    Load config/annotation.yaml, merged over DEFAULT_ANNOTATION_CONFIG.

    Same degrade-to-defaults contract as load_preprocessing_config():
    a missing file, an empty file, or a file with only some sections
    filled in are all handled gracefully.
    """

    overrides = _read_yaml(path or ANNOTATION_CONFIG_PATH)

    merged: Dict[str, Any] = {}

    for section, defaults in DEFAULT_ANNOTATION_CONFIG.items():
        section_override = overrides.get(section) if isinstance(overrides, dict) else None
        section_override = section_override if isinstance(section_override, dict) else {}
        merged[section] = {**defaults, **section_override}

    return merged


def load_dataset_registry(path: Optional[Path] = None) -> List[Dict[str, Any]]:
    """
    Load config/datasets.yaml's `datasets:` list.

    Returns an empty list if the file is missing/empty -- callers should
    fall back to filename heuristics (see infer_dataset_category).
    """

    data = _read_yaml(path or DATASETS_PATH)
    datasets = data.get("datasets") if isinstance(data, dict) else None

    return datasets if isinstance(datasets, list) else []


def infer_dataset_category(
    name: str,
    registry: Optional[List[Dict[str, Any]]] = None,
) -> DatasetCategory:
    """
    Determine whether a discovered dataset is single-cell data or a bulk
    reference table.

    Lookup order:
    1. config/datasets.yaml registry (matched by substring on `name`)
    2. filename heuristics (DepMap reference-table hints)
    3. default: SINGLE_CELL
    """

    # Local import: cellreset.ingestion's package __init__ imports
    # .pipeline, which imports this module (cellreset.config) for
    # load_config/load_dataset_registry -- a module-level import of
    # DatasetCategory here would create a real circular import whenever
    # something imports cellreset.config before cellreset.ingestion has
    # already been loaded.
    from cellreset.ingestion.types import DatasetCategory

    if registry is None:
        registry = load_dataset_registry()

    lowered = name.lower()

    for entry in registry:
        entry_name = str(entry.get("name", "")).lower()

        if entry_name and entry_name in lowered:
            category = str(entry.get("category", "")).lower()

            if category == DatasetCategory.REFERENCE_TABLE.value:
                return DatasetCategory.REFERENCE_TABLE

            if category == DatasetCategory.SINGLE_CELL.value:
                return DatasetCategory.SINGLE_CELL

    if any(hint in lowered for hint in REFERENCE_TABLE_NAME_HINTS):
        return DatasetCategory.REFERENCE_TABLE

    return DatasetCategory.SINGLE_CELL


__all__ = [
    "CONFIG_DIR",
    "CONFIG_PATH",
    "DATASETS_PATH",
    "PREPROCESSING_CONFIG_PATH",
    "ANNOTATION_CONFIG_PATH",
    "DEFAULT_CONFIG",
    "DEFAULT_PREPROCESSING_CONFIG",
    "DEFAULT_ANNOTATION_CONFIG",
    "load_config",
    "load_preprocessing_config",
    "load_annotation_config",
    "load_dataset_registry",
    "infer_dataset_category",
]
