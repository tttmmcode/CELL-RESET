"""
CELL-RESET v8.0
================

reports.py

Part 12 of the Phase 3 checklist: assembles and saves the single
top-level Phase 3 annotation report. Reuses
cellreset.ingestion.save.save_json for the actual JSON writing (same
atomic-write-then-verify behavior Phase 1/2 already rely on).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from cellreset.ingestion.save import save_json


def build_annotation_report(
    *,
    verification: dict[str, Any],
    pca: dict[str, Any],
    neighbors: dict[str, Any],
    umap: dict[str, Any],
    clustering: dict[str, Any],
    marker_expression: dict[str, Any],
    cell_type: dict[str, Any],
    subtype: dict[str, Any],
    resistance: dict[str, Any],
    cluster_markers: dict[str, Any],
    discovery: dict[str, Any],
    runtime_seconds: float,
) -> dict[str, Any]:
    """
    Assembles the full Phase 3 report: Part 1 verification through
    Part 9 biological discovery, in checklist order.
    """

    return {
        "summary": {
            "n_cells": verification["checks"].get("n_cells"),
            "n_genes": verification["checks"].get("n_genes"),
            "n_datasets": verification["checks"].get("n_datasets"),
            "n_clusters": clustering.get("n_clusters_final"),
            "n_malignant_cells": cell_type.get("n_malignant"),
            "n_hybrid_or_transitional_cells": subtype.get("n_hybrid", 0) + subtype.get("n_NE_indeterminate", 0),
            "runtime_seconds": runtime_seconds,
        },
        "part1_verification": verification,
        "part2_pca": pca,
        "part3_neighbors": neighbors,
        "part4_umap": umap,
        "part5_clustering": clustering,
        "marker_expression_sourcing": marker_expression,
        "part6_cell_type_annotation": cell_type,
        "part7_sclc_subtype_annotation": subtype,
        "part8_resistance_annotation": resistance,
        "part10_cluster_markers": cluster_markers,
        "part9_biological_discovery": discovery,
    }


def save_annotation_report(report: dict[str, Any], output_path: Path) -> Path:
    return save_json(report, output_path)


__all__ = ["build_annotation_report", "save_annotation_report"]
