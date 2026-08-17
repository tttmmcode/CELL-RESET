"""
CELL-RESET v8.0
================

reports.py

Assembles and saves the Phase 3 rigor/validation report. Reuses
cellreset.ingestion.save.save_json, same pattern as
cellreset/annotation/reports.py.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from cellreset.ingestion.save import save_json


def build_validation_report(
    *,
    circularity: dict[str, Any],
    sensitivity: dict[str, Any],
    pseudobulk: dict[str, Any],
    tf_coverage: dict[str, Any],
    depmap: dict[str, Any],
    runtime_seconds: float,
) -> dict[str, Any]:
    return {
        "summary": {
            "focal_cluster_survives_circularity_check": circularity.get("focal_cluster_survives_all_variants"),
            # NOTE: each comparison value is {"stats": {...}, "top_up_in_*": [...], ...}
            # -- "skipped" lives inside ["stats"], not at the top level.
            "n_pseudobulk_comparisons_run": sum(
                1 for c in pseudobulk.get("comparisons", {}).values() if not c.get("stats", {}).get("skipped", True)
            ),
            "n_pseudobulk_comparisons_skipped": sum(
                1 for c in pseudobulk.get("comparisons", {}).values() if c.get("stats", {}).get("skipped", True)
            ),
            "n_tf_panel_total": tf_coverage.get("n_tfs_total"),
            "n_sclc_priority_tfs_missing_from_integrated": len(tf_coverage.get("sclc_priority_tfs_missing_from_integrated", [])),
            "n_depmap_sclc_lines_with_crispr": depmap.get("n_sclc_lines_with_crispr_data"),
            "runtime_seconds": runtime_seconds,
        },
        "part_circularity_sensitivity": circularity,
        "part_threshold_sensitivity": sensitivity,
        "part_pseudobulk_de": pseudobulk,
        "part_tf_coverage": tf_coverage,
        "part_depmap_interface": depmap,
    }


def save_validation_report(report: dict[str, Any], output_path: Path) -> Path:
    return save_json(report, output_path)


__all__ = ["build_validation_report", "save_validation_report"]
