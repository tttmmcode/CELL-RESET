"""
CELL-RESET v8.0
================

Dataset discovery engine.

Responsibilities
----------------
- Recursively scan a root directory (typically data/raw)
- Ignore hidden files and directories
- Ignore temporary and unsupported files
- Detect supported dataset formats (delegated to detect.py)
- Detect 10x Genomics datasets, including unpacked directories and
  .tar.gz/.tgz archives
- Return standardized DatasetInfo objects

This module DOES NOT:
--------------------
- load datasets
- validate datasets
- save datasets
- assign a dataset's semantic category (single_cell vs reference_table)
  -- that is config-driven and owned by the pipeline orchestrator, to
  keep this module free of a dependency on cellreset.config

Those responsibilities belong elsewhere.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import List, Set

from .types import DatasetInfo, FileType
from .detect import (
    detect_file_type,
    is_10x_directory,
    get_file_size,
)
from .exceptions import DatasetNotFoundError
from cellreset.constants import (
    SUPPORTED_EXTENSIONS,
    TEMP_EXTENSIONS,
    IGNORE_EXTENSIONS,
    IGNORE_FILENAMES,
)

logger = logging.getLogger(__name__)


GSE_PATTERN = re.compile(r"(GSE\d+)", re.IGNORECASE)


# ============================================================================
# HELPER FUNCTIONS
# ============================================================================


def is_hidden(path: Path) -> bool:
    """
    Determine whether a file or directory is hidden.
    """

    return any(part.startswith(".") for part in path.parts)


def should_ignore(path: Path) -> bool:
    """
    Determine whether a filesystem object should be ignored.
    """

    if is_hidden(path):
        return True

    if path.name in IGNORE_FILENAMES:
        return True

    if path.suffix.lower() in TEMP_EXTENSIONS:
        return True

    if path.suffix.lower() in IGNORE_EXTENSIONS:
        return True

    return False


def get_directory_size(directory: Path) -> int:
    """
    Calculate total directory size.
    """

    return sum(
        get_file_size(file)
        for file in directory.rglob("*")
        if file.is_file()
    )


def infer_dataset_name(path: Path) -> str:
    """
    Generate a unique, human-readable name for this discovered unit.

    A GEO series (e.g. GSE138267) commonly contains many per-sample
    files/archives, so the name must stay per-file to avoid collisions --
    grouping by accession is handled separately by infer_source_hint().
    """

    if path.is_dir():
        return path.name

    name = path.name
    lowered = name.lower()

    # Path.stem only strips the LAST suffix, which would leave ".tar" on
    # a "sample.matrix.tar.gz" archive -- strip both explicitly.
    if lowered.endswith(".tar.gz"):
        return name[: -len(".tar.gz")]

    if lowered.endswith(".tgz"):
        return name[: -len(".tgz")]

    return path.stem


def infer_source_hint(path: Path) -> str | None:
    """
    Extract a grouping/provenance tag from the path, if one is present:
    - a GEO accession (GSE######), searched from the file outward through
      its parent directories
    - otherwise None (caller may apply further heuristics, e.g. DepMap)
    """

    for part in (path, *path.parents):

        match = GSE_PATTERN.search(part.name)

        if match:
            return match.group(1).upper()

    return None


def _is_archive_candidate(path: Path) -> bool:
    """
    True for .tar.gz / .tgz files, which aren't in SUPPORTED_EXTENSIONS
    (a single-suffix set) but may be 10x archives.
    """

    suffixes = [s.lower() for s in path.suffixes]

    return (
        suffixes[-2:] == [".tar", ".gz"]
        or path.name.lower().endswith(".tgz")
    )


def _is_within(path: Path, directory: Path) -> bool:
    try:
        path.relative_to(directory)
        return True
    except ValueError:
        return False


# ============================================================================
# FILE DISCOVERY
# ============================================================================


def discover_supported_files(root: Path) -> List[Path]:
    """
    Discover supported biological dataset files (not directories).
    """

    discovered = []

    for file in root.rglob("*"):

        if should_ignore(file):
            continue

        if not file.is_file():
            continue

        if file.suffix.lower() not in SUPPORTED_EXTENSIONS and not _is_archive_candidate(file):
            continue

        discovered.append(file)

    return discovered


# ============================================================================
# MAIN DISCOVERY FUNCTION
# ============================================================================


def discover_datasets(root: Path) -> List[DatasetInfo]:
    """
    Discover every supported dataset within a directory.
    """

    if not root.exists():

        raise DatasetNotFoundError(
            f"Dataset directory not found: {root}"
        )

    logger.info("Scanning %s", root)

    datasets: List[DatasetInfo] = []
    tenx_dirs: Set[Path] = set()

    #
    # Detect 10x directories first.
    #

    for directory in root.rglob("*"):

        if should_ignore(directory):
            continue

        if not directory.is_dir():
            continue

        if is_10x_directory(directory):

            name = infer_dataset_name(directory)

            logger.info(
                "Detected 10x dataset: %s (%s)",
                name,
                directory.name,
            )

            datasets.append(

                DatasetInfo(
                    name=name,
                    path=directory,
                    file_type=FileType.TENX,
                    size_bytes=get_directory_size(directory),
                    extension="10x",
                    is_directory=True,
                    source_hint=infer_source_hint(directory),
                )

            )

            tenx_dirs.add(directory)

    #
    # Discover regular files (including 10x .tar.gz/.tgz archives).
    #

    files = discover_supported_files(root)

    for file in files:

        #
        # Ignore files already represented by a discovered 10x directory.
        #

        if any(_is_within(file, tenx_dir) for tenx_dir in tenx_dirs):
            continue

        file_type = detect_file_type(file)

        if file_type == FileType.UNKNOWN:
            logger.debug("Skipping unsupported file: %s", file)
            continue

        datasets.append(

            DatasetInfo(
                name=infer_dataset_name(file),
                path=file,
                file_type=file_type,
                size_bytes=get_file_size(file),
                extension=file.suffix.lower(),
                is_directory=False,
                source_hint=infer_source_hint(file),
            )

        )

    #
    # Sort alphabetically for reproducibility.
    #

    datasets.sort(
        key=lambda dataset: (
            dataset.file_type.value,
            dataset.name.lower(),
        )
    )

    logger.info(
        "Successfully discovered %d datasets.",
        len(datasets),
    )

    return datasets


__all__ = [
    "is_hidden",
    "should_ignore",
    "get_directory_size",
    "infer_dataset_name",
    "infer_source_hint",
    "discover_supported_files",
    "discover_datasets",
]
