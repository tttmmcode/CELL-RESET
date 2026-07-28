"""
CELL-RESET v8.0
================

File type detection engine for biological datasets.

Purpose:
--------
Identify dataset format BEFORE loading.

Supported:
- CSV / TSV / TXT
- H5 / H5AD
- Matrix Market (MTX)
- 10x Genomics directories
- 10x Genomics .tar.gz / .tgz archives
- gzip-compressed single files (e.g. matrix.mtx.gz)

This module is used by:
- discover.py
- loaders.py
- pipeline.py
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict
import logging
import tarfile

from .types import FileType

logger = logging.getLogger(__name__)


# ============================================================
# Extension Mapping
# ============================================================

EXTENSION_MAP: Dict[str, FileType] = {
    ".csv": FileType.CSV,
    ".tsv": FileType.TSV,
    ".txt": FileType.TXT,

    ".h5": FileType.H5,
    ".h5ad": FileType.H5AD,

    ".mtx": FileType.MTX,
}


# ============================================================
# Public API
# ============================================================

def detect_file_type(path: Path) -> FileType:
    """
    Detect file type based on extension and structure.

    Parameters
    ----------
    path : Path

    Returns
    -------
    FileType
    """

    if not path.exists():
        logger.warning("Path does not exist: %s", path)
        return FileType.UNKNOWN

    # --------------------------
    # Directory -> check for 10x
    # --------------------------
    if path.is_dir():
        if is_10x_directory(path):
            return FileType.TENX
        return FileType.UNKNOWN

    suffixes = [s.lower() for s in path.suffixes]

    # --------------------------
    # .tar.gz / .tgz -> possible 10x archive
    # --------------------------
    if suffixes[-2:] == [".tar", ".gz"] or path.name.lower().endswith(".tgz"):
        if is_10x_archive(path):
            return FileType.TENX_ARCHIVE
        return FileType.UNKNOWN

    # --------------------------
    # Plain .gz -> look at the inner extension
    # (e.g. matrix.mtx.gz, barcodes.tsv.gz)
    # --------------------------
    if suffixes and suffixes[-1] == ".gz" and len(suffixes) >= 2:
        inner_suffix = suffixes[-2]
        return EXTENSION_MAP.get(inner_suffix, FileType.UNKNOWN)

    suffix = path.suffix.lower()

    return EXTENSION_MAP.get(suffix, FileType.UNKNOWN)


# ============================================================
# 10x Member Classification
# ============================================================
#
# Real GEO deposits are inconsistent about 10x file naming: some use a
# sample-name prefix ("SC53cis.matrix.mtx" instead of "matrix.mtx"), and
# some use a ".txt" extension instead of ".tsv"/".mtx" ("matrix.txt").
# Classify by keyword + extension rather than requiring the exact
# canonical name, so these still get recognized.

_MATRIX_EXTENSIONS = (".mtx", ".mtx.gz", ".txt", ".txt.gz")
_TABLE_EXTENSIONS = (".tsv", ".tsv.gz", ".txt", ".txt.gz")


def classify_10x_member(filename: str) -> "str | None":
    """
    Classify a filename found inside a 10x directory/archive as
    "matrix", "barcodes", or "features" -- or None if it's none of those.
    """

    lowered = Path(filename).name.lower()

    if "matrix" in lowered and lowered.endswith(_MATRIX_EXTENSIONS):
        return "matrix"

    if "barcode" in lowered and lowered.endswith(_TABLE_EXTENSIONS):
        return "barcodes"

    if ("feature" in lowered or "gene" in lowered) and lowered.endswith(_TABLE_EXTENSIONS):
        return "features"

    return None


def _has_full_10x_bundle(names) -> bool:
    found = {classify_10x_member(name) for name in names}
    found.discard(None)
    return {"matrix", "barcodes", "features"}.issubset(found)


# ============================================================
# 10x Genomics Directory Detection
# ============================================================

def is_10x_directory(directory: Path) -> bool:
    """
    Detect 10x Genomics scRNA-seq directory structure.

    Required files (matched flexibly, see classify_10x_member):
    - a matrix file
    - a barcodes file
    - a features/genes file
    """

    if not directory.is_dir():
        return False

    try:
        files = [f.name for f in directory.iterdir() if f.is_file()]
    except PermissionError:
        logger.warning("Permission denied: %s", directory)
        return False

    return _has_full_10x_bundle(files)


# ============================================================
# 10x Genomics Archive Detection
# ============================================================

def is_10x_archive(path: Path) -> bool:
    """
    Detect whether a .tar.gz/.tgz archive contains a 10x Genomics
    matrix bundle, without extracting it.
    """

    if not path.is_file():
        return False

    try:
        with tarfile.open(path, mode="r:gz") as archive:
            names = [Path(member).name for member in archive.getnames()]
    except (tarfile.TarError, OSError) as exc:
        logger.warning("Could not inspect archive %s: %s", path, exc)
        return False

    return _has_full_10x_bundle(names)


# ============================================================
# File Quality Heuristics (lightweight checks)
# ============================================================

def is_valid_expression_file(path: Path) -> bool:
    """
    Quick heuristic check for expression matrices.
    Does NOT load full file.
    """

    if not path.exists():
        return False

    if path.is_dir():
        return is_10x_directory(path)

    return detect_file_type(path) != FileType.UNKNOWN


# ============================================================
# Metadata Helper (optional enrichment)
# ============================================================

def get_file_size(path: Path) -> int:
    """
    Safe file size retrieval.
    """

    try:
        return path.stat().st_size
    except OSError:
        return 0


# ============================================================
# Batch Detection Utility
# ============================================================

def detect_batch(paths: list[Path]) -> Dict[Path, FileType]:
    """
    Detect file types for multiple paths efficiently.
    """

    return {path: detect_file_type(path) for path in paths}


__all__ = [
    "EXTENSION_MAP",
    "detect_file_type",
    "classify_10x_member",
    "is_10x_directory",
    "is_10x_archive",
    "is_valid_expression_file",
    "get_file_size",
    "detect_batch",
]
