"""
CELL-RESET v8.0
================

Ingestion Pipeline Orchestrator

Purpose:
--------
This module connects the entire ingestion system:

1. Discover datasets
2. Categorize each dataset (single-cell vs reference table)
3. Load datasets
4. Validate single-cell datasets
5. Extract + attach metadata
6. Save standardized outputs

Design principle:
------------------
FAIL SAFE BY DESIGN:
- One dataset failure does NOT stop the pipeline
- Full logging at every stage
- Reproducible execution flow
"""

from __future__ import annotations

from dataclasses import asdict
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Union
import logging
import traceback

import pandas as pd

from cellreset.config import load_config, load_dataset_registry, infer_dataset_category
from cellreset.constants import RAW_DIR, PROCESSED_DIR, INTERIM_DIR

from .discover import discover_datasets
from .loaders import load_dataset
from .validate import validate_anndata, ValidationReport
from .metadata import extract_metadata, attach_metadata_to_anndata
from .save import ensure_directory, output_prefix, save_dataset, save_json
from .types import DatasetCategory, DatasetInfo, Metadata
from .exceptions import CellResetError


logger = logging.getLogger(__name__)


# ============================================================
# HELPERS
# ============================================================

def _validation_report_to_dict(report: ValidationReport) -> Dict[str, Any]:
    return {
        "dataset_name": report.dataset_name,
        "is_valid": report.is_valid,
        "n_cells": report.n_cells,
        "n_genes": report.n_genes,
        "missing_values_pct": report.missing_values_pct,
        "duplicate_genes": report.duplicate_genes,
        "duplicate_cells": report.duplicate_cells,
        "constant_genes": report.constant_genes,
        "constant_cells": report.constant_cells,
        "warnings": report.warnings,
        "errors": report.errors,
    }


def _save_single_cell(
    dataset: DatasetInfo,
    adata: Any,
    metadata: Metadata,
    output_dir: Path,
) -> Dict[str, Path]:
    """
    Validate, attach metadata to, and save a single-cell AnnData dataset.
    """

    adata = attach_metadata_to_anndata(adata, metadata)

    report = validate_anndata(adata, dataset_name=dataset.name)

    return save_dataset(
        adata=adata,
        dataset=dataset,
        output_dir=output_dir,
        metadata=asdict(metadata),
        validation_report=_validation_report_to_dict(report),
    )


def _save_reference_table(
    dataset: DatasetInfo,
    table: pd.DataFrame,
    metadata: Metadata,
    output_dir: Path,
) -> Dict[str, Path]:
    """
    Save a reference-table dataset (e.g. DepMap CCLE/CRISPR data).

    Reference tables skip AnnData-specific validation/saving -- they're
    bulk cell-line x gene tables, not per-cell matrices.
    """

    ensure_directory(output_dir)

    prefix = output_prefix(dataset)

    table_path = output_dir / f"{prefix}.csv"
    table.to_csv(table_path)

    metadata_path = save_json(asdict(metadata), output_dir / f"{prefix}_metadata.json")

    return {"table": table_path, "metadata": metadata_path}


# ============================================================
# MAIN PIPELINE
# ============================================================

def run_pipeline(
    raw_data_path: Union[str, Path] = RAW_DIR,
    output_path: Union[str, Path] = PROCESSED_DIR,
    interim_path: Union[str, Path] = INTERIM_DIR,
) -> dict:
    """
    Execute the full CELL-RESET ingestion pipeline.

    Discovers every dataset under `raw_data_path`, categorizes it as
    single-cell or a reference table (config-driven, see
    cellreset.config), then loads/validates/saves each one independently.

    Returns
    -------
    dict
        Summary report of pipeline execution.
    """

    start_time = datetime.now()

    raw_path = Path(raw_data_path)
    out_path = Path(output_path)
    interim_dir = Path(interim_path)

    config = load_config()
    registry = load_dataset_registry()

    single_cell_dir = out_path / config["paths"].get("single_cell_subdir", "single_cell")
    reference_dir = out_path / config["paths"].get("reference_subdir", "reference")

    logger.info("CELL-RESET v8.0 ingestion pipeline starting")
    logger.info("Input: %s", raw_path)
    logger.info("Output: %s", out_path)

    # ========================================================
    # STEP 1: DISCOVER + CATEGORIZE DATASETS
    # ========================================================

    datasets = discover_datasets(raw_path)

    for dataset in datasets:
        dataset.category = infer_dataset_category(dataset.name, registry)

    logger.info("Discovered %d datasets", len(datasets))

    results: Dict[str, Any] = {
        "total": len(datasets),
        "successful": 0,
        "failed": 0,
        "failures": [],
        "outputs": [],
    }

    # ========================================================
    # STEP 2: PROCESS EACH DATASET
    # ========================================================

    for ds in datasets:

        logger.info("Processing dataset: %s (%s)", ds.name, ds.category.value)

        try:
            dataset_start = datetime.now()

            # --------------------------------------------
            # 2.1 Load dataset (AnnData or reference table)
            # --------------------------------------------
            data = load_dataset(ds, interim_dir)

            load_seconds = (datetime.now() - dataset_start).total_seconds()

            # --------------------------------------------
            # 2.2 Extract metadata
            # --------------------------------------------
            metadata = extract_metadata(ds, data, load_time_seconds=load_seconds)

            # --------------------------------------------
            # 2.3 Validate + save (category-specific)
            # --------------------------------------------
            if ds.category == DatasetCategory.REFERENCE_TABLE:
                outputs = _save_reference_table(ds, data, metadata, reference_dir)
            else:
                outputs = _save_single_cell(ds, data, metadata, single_cell_dir)

            dataset_end = datetime.now()

            logger.info(
                "Completed %s in %s",
                ds.name,
                dataset_end - dataset_start,
            )

            results["successful"] += 1
            results["outputs"].append({
                "dataset": ds.name,
                "category": ds.category.value,
                # .resolve() for the same drive-letter/casing-normalization
                # reason as metadata.py's source_path (DEF-013/REPRO-007).
                "files": {key: str(path.resolve()) for key, path in outputs.items()},
            })

        # ====================================================
        # ERROR HANDLING (CRITICAL FOR RESEARCH PIPELINES)
        # ====================================================

        except CellResetError as e:
            logger.error("Dataset error: %s | %s", ds.name, e)

            results["failed"] += 1
            results["failures"].append({
                "dataset": ds.name,
                "error": str(e),
                "type": type(e).__name__,
            })

            continue

        except Exception as e:
            logger.error("Unexpected error in %s", ds.name)
            logger.error(traceback.format_exc())

            results["failed"] += 1
            results["failures"].append({
                "dataset": ds.name,
                "error": str(e),
                "type": "UnknownError",
            })

            continue

    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    end_time = datetime.now()
    duration = end_time - start_time

    logger.info("PIPELINE COMPLETE")
    logger.info("Duration: %s", duration)
    logger.info("Success: %d", results["successful"])
    logger.info("Failed: %d", results["failed"])

    results["duration"] = str(duration)

    return results


__all__ = ["run_pipeline"]


# ============================================================
# CLI ENTRY POINT
# ============================================================

if __name__ == "__main__":

    logging.basicConfig(
        level=logging.INFO,
        format="[%(levelname)s] %(message)s",
    )

    summary = run_pipeline()

    print("\nCELL-RESET SUMMARY")
    print("===================")
    print(f"Total: {summary['total']}")
    print(f"Success: {summary['successful']}")
    print(f"Failed: {summary['failed']}")
