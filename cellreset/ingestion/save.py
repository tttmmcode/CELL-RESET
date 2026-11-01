"""
CELL-RESET v8.0
===============

save.py

Production-grade saving utilities for the CELL-RESET ingestion pipeline.

Responsibilities
----------------
- Save standardized AnnData objects
- Save metadata
- Save validation reports
- Create output directories
- Verify saved files
- Return saved file paths

This module never performs loading or validation.
"""

from __future__ import annotations

from pathlib import Path
from datetime import datetime
from typing import Any, TYPE_CHECKING

if TYPE_CHECKING:
    import anndata as ad  # type: ignore[import]
else:
    ad = Any

import json
import logging

from .types import DatasetInfo
from .exceptions import SaveError

logger = logging.getLogger(__name__)


# =============================================================================
# Directory Utilities
# =============================================================================

def ensure_directory(directory: Path) -> Path:
    """
    Create a directory if it does not already exist.

    Parameters
    ----------
    directory
        Directory to create.

    Returns
    -------
    Path
        The created directory.
    """

    directory.mkdir(parents=True, exist_ok=True)
    return directory


# =============================================================================
# Filename Utilities
# =============================================================================

def sanitized_name(name: str) -> str:
    """
    Convert dataset names into filesystem-safe names.

    Examples
    --------
    GSE138267 -> GSE138267

    Lung Tumor Dataset ->
    Lung_Tumor_Dataset
    """

    invalid = '<>:"/\\|?*'

    for char in invalid:
        name = name.replace(char, "_")

    return name.replace(" ", "_")


def output_prefix(dataset: DatasetInfo) -> str:
    """
    Generate standardized output filename.

    Example
    -------
    GSE138267
    """

    return sanitized_name(dataset.name)

# =============================================================================
# Save AnnData
# =============================================================================

def save_h5ad(
    adata: ad.AnnData,
    output_dir: Path,
    dataset: DatasetInfo,
) -> Path:
    """
    Save an AnnData object as a standardized .h5ad file.

    Parameters
    ----------
    adata
        AnnData object to save.

    output_dir
        Destination directory.

    dataset
        Dataset metadata.

    Returns
    -------
    Path
        Path to saved file.

    Raises
    ------
    SaveError
        If writing fails.
    """

    ensure_directory(output_dir)

    output_path = output_dir / f"{output_prefix(dataset)}.h5ad"

    logger.info("Saving AnnData -> %s", output_path)

    try:
        adata.write_h5ad(output_path)

    except Exception as exc:
        raise SaveError(
            f"Failed to save AnnData: {output_path}"
        ) from exc

    return output_path


# =============================================================================
# Save Metadata
# =============================================================================

def save_metadata(
    metadata: dict[str, Any],
    output_dir: Path,
    dataset: DatasetInfo,
) -> Path:
    """
    Save dataset metadata as JSON.

    Parameters
    ----------
    metadata
        Metadata dictionary.

    output_dir
        Output directory.

    dataset
        Dataset information.

    Returns
    -------
    Path
    """

    ensure_directory(output_dir)

    output_path = (
        output_dir /
        f"{output_prefix(dataset)}_metadata.json"
    )

    logger.info("Saving metadata -> %s", output_path)

    try:

        with output_path.open(
            "w",
            encoding="utf-8",
        ) as file:

            json.dump(
                metadata,
                file,
                indent=4,
                sort_keys=True,
                default=str,
            )

    except Exception as exc:
        raise SaveError(
            f"Unable to save metadata: {output_path}"
        ) from exc

    return output_path


# =============================================================================
# Save Validation Report
# =============================================================================

def save_validation_report(
    report: dict[str, Any],
    output_dir: Path,
    dataset: DatasetInfo,
) -> Path:
    """
    Save validation report as JSON.
    """

    ensure_directory(output_dir)

    output_path = (
        output_dir /
        f"{output_prefix(dataset)}_validation.json"
    )

    logger.info("Saving validation report -> %s", output_path)

    try:

        with output_path.open(
            "w",
            encoding="utf-8",
        ) as file:

            json.dump(
                report,
                file,
                indent=4,
                sort_keys=True,
                default=str,
            )

    except Exception as exc:
        raise SaveError(
            f"Unable to save validation report: {output_path}"
        ) from exc

    return output_path


# =============================================================================
# Save Processing Summary
# =============================================================================

def save_summary(
    summary: dict[str, Any],
    output_dir: Path,
    dataset: DatasetInfo,
) -> Path:
    """
    Save ingestion summary.

    This contains high-level information about
    the ingestion process.
    """

    ensure_directory(output_dir)

    summary = dict(summary)

    summary["saved_at"] = (
        datetime.now().isoformat(timespec="seconds")
    )

    output_path = (
        output_dir /
        f"{output_prefix(dataset)}_summary.json"
    )

    logger.info("Saving summary -> %s", output_path)

    try:

        with output_path.open(
            "w",
            encoding="utf-8",
        ) as file:

            json.dump(
                summary,
                file,
                indent=4,
                sort_keys=True,
                default=str,
            )

    except Exception as exc:
        raise SaveError(
            "Failed to save summary."
        ) from exc

    return output_path


# =============================================================================
# Verification
# =============================================================================

def verify_saved_file(path: Path) -> bool:
    """
    Verify that a saved file exists and is non-empty.

    Parameters
    ----------
    path
        File to verify.

    Returns
    -------
    bool
    """

    if not path.exists():
        return False

    if not path.is_file():
        return False

    if path.stat().st_size == 0:
        return False

    return True


def verify_outputs(
    *paths: Path,
) -> bool:
    """
    Verify multiple output files.

    Returns
    -------
    bool
    """

    return all(
        verify_saved_file(path)
        for path in paths
    )

# =============================================================================
# High-Level Save API
# =============================================================================

def save_dataset(
    adata: ad.AnnData,
    dataset: DatasetInfo,
    output_dir: Path,
    metadata: dict[str, Any] | None = None,
    validation_report: dict[str, Any] | None = None,
    summary: dict[str, Any] | None = None,
) -> dict[str, Path]:
    """
    Save an entire standardized CELL-RESET dataset.

    This is the primary entry point used by the ingestion pipeline.

    Parameters
    ----------
    adata
        Standardized AnnData object.

    dataset
        Dataset metadata.

    output_dir
        Destination directory.

    metadata
        Optional metadata dictionary.

    validation_report
        Optional validation report.

    summary
        Optional processing summary.

    Returns
    -------
    dict[str, Path]

        Example
        -------
        {
            "h5ad": ...,
            "metadata": ...,
            "validation": ...,
            "summary": ...
        }

    Raises
    ------
    SaveError
        If any required output fails verification.
    """

    logger.info("Saving standardized dataset: %s", dataset.name)

    output_dir = ensure_directory(output_dir)

    outputs: dict[str, Path] = {}

    #
    # Save AnnData
    #

    outputs["h5ad"] = save_h5ad(
        adata,
        output_dir,
        dataset,
    )

    #
    # Metadata
    #

    if metadata is not None:

        outputs["metadata"] = save_metadata(
            metadata,
            output_dir,
            dataset,
        )

    #
    # Validation
    #

    if validation_report is not None:

        outputs["validation"] = save_validation_report(
            validation_report,
            output_dir,
            dataset,
        )

    #
    # Summary
    #

    if summary is not None:

        outputs["summary"] = save_summary(
            summary,
            output_dir,
            dataset,
        )

    #
    # Verify outputs
    #

    failed = [
        path
        for path in outputs.values()
        if not verify_saved_file(path)
    ]

    if failed:

        raise SaveError(
            "One or more output files failed verification:\n"
            + "\n".join(str(path) for path in failed)
        )

    logger.info(
        "Successfully saved %d output file(s).",
        len(outputs),
    )

    return outputs


# =============================================================================
# Convenience Functions
# =============================================================================

def save_processed_dataset(
    adata: ad.AnnData,
    dataset: DatasetInfo,
    processed_dir: Path,
) -> Path:
    """
    Save only the processed AnnData object.

    This is useful for intermediate pipeline stages.
    """

    return save_h5ad(
        adata,
        processed_dir,
        dataset,
    )


def save_json(
    data: dict[str, Any],
    output_path: Path,
) -> Path:
    """
    Save an arbitrary JSON file.

    Parameters
    ----------
    data
        Dictionary to save.

    output_path
        Output filename.

    Returns
    -------
    Path
    """

    ensure_directory(output_path.parent)

    try:

        with output_path.open(
            "w",
            encoding="utf-8",
        ) as file:

            json.dump(
                data,
                file,
                indent=4,
                sort_keys=True,
                default=str,
            )

    except Exception as exc:

        raise SaveError(
            f"Failed to save JSON: {output_path}"
        ) from exc

    return output_path


# =============================================================================
# Module Exports
# =============================================================================

__all__ = [
    "ensure_directory",
    "sanitized_name",
    "output_prefix",
    "save_h5ad",
    "save_metadata",
    "save_validation_report",
    "save_summary",
    "verify_saved_file",
    "verify_outputs",
    "save_dataset",
    "save_processed_dataset",
    "save_json",
]