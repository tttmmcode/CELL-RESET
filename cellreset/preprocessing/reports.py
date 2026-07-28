"""
CELL-RESET v8.0
================

reports.py

Assembles and saves Phase 2 preprocessing reports.

Reuses cellreset.ingestion.save.save_json for the actual JSON writing
(same atomic-write-then-verify behavior Phase 1 already relies on)
rather than re-implementing file I/O here.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from cellreset.ingestion.save import save_json


def build_preprocessing_report(
    per_dataset_results: list[dict[str, Any]],
    gene_harmonization_stats: dict[str, Any] | None,
    integration_stats: dict[str, Any] | None,
    normalization_stats: dict[str, Any] | None,
    hvg_stats: dict[str, Any] | None,
    batch_correction_stats: dict[str, Any] | None,
    runtime_seconds: float,
) -> dict[str, Any]:
    """
    Assemble the single top-level Phase 2 report: per-dataset QC/filtering
    statistics plus the integrated-object statistics (gene harmonization,
    integration, normalization, HVG, batch correction).
    """

    n_total = len(per_dataset_results)
    n_success = sum(1 for r in per_dataset_results if r.get("success"))
    n_failed = n_total - n_success
    excluded_datasets = [
        r["dataset_name"] for r in per_dataset_results if r.get("excluded_from_integration")
    ]

    return {
        "summary": {
            "total_datasets": n_total,
            "successful_datasets": n_success,
            "failed_datasets": n_failed,
            "excluded_from_integration": excluded_datasets,
            "runtime_seconds": runtime_seconds,
        },
        "per_dataset": per_dataset_results,
        "gene_harmonization": gene_harmonization_stats,
        "integration": integration_stats,
        "normalization": normalization_stats,
        "hvg": hvg_stats,
        "batch_correction": batch_correction_stats,
    }


def save_preprocessing_report(report: dict[str, Any], output_path: Path) -> Path:
    return save_json(report, output_path)


__all__ = [
    "build_preprocessing_report",
    "save_preprocessing_report",
]
