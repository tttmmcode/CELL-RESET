"""
CELL-RESET v8.0
================

Ingestion Module
----------------

This module provides the public interface to the CELL-RESET
data ingestion pipeline.

It exposes only stable, high-level functions and core types.
All internal logic is implemented in submodules:
- discover.py
- detect.py
- loaders.py
- validate.py
- metadata.py
- save.py
- pipeline.py
- types.py
- exceptions.py
"""

from __future__ import annotations


# ============================================================
# PUBLIC API (WHAT USERS OF THE PACKAGE SEE)
# ============================================================

from .pipeline import run_pipeline

from .types import DatasetInfo, DatasetCategory, FileType, PipelineResult

from .exceptions import CellResetError


# ============================================================
# EXPORTS
# ============================================================

__all__ = [
    "run_pipeline",
    "DatasetInfo",
    "DatasetCategory",
    "FileType",
    "PipelineResult",
    "CellResetError",
]


# ============================================================
# PACKAGE METADATA
# ============================================================

__version__ = "8.0.0"
__author__ = "CELL-RESET Research Project"
