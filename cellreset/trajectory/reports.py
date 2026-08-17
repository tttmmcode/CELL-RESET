"""
CELL-RESET v8.0
================

reports.py -- assembles and saves the Phase 4 trajectory report.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from cellreset.ingestion.save import save_json


def build_trajectory_report(
    *, subset_stats: dict[str, Any], paga_stats: dict[str, Any], pseudotime_stats: dict[str, Any],
    transition_checks: dict[str, Any], trajectory_genes_stats: dict[str, Any], runtime_seconds: float,
) -> dict[str, Any]:
    return {
        "summary": {
            "n_malignant_cells": subset_stats.get("n_malignant_cells"),
            "n_connected_components": subset_stats.get("n_connected_components"),
            "primary_root_cluster": pseudotime_stats.get("primary_root_cluster"),
            "n_pseudotime_significant_genes": trajectory_genes_stats.get("n_significant"),
            "runtime_seconds": runtime_seconds,
        },
        "caveat": (
            "Pseudotime is a computational ordering, not biological time. PAGA connectivity is "
            "undirected. Neither proves causality or the real chronological order of events in "
            "this cross-sectional cohort -- see pseudotime.py's module docstring."
        ),
        "part_malignant_subset": subset_stats,
        "part_paga": paga_stats,
        "part_pseudotime": pseudotime_stats,
        "part_proposed_transition_checks": transition_checks,
        "part_trajectory_associated_genes": trajectory_genes_stats,
    }


def save_trajectory_report(report: dict[str, Any], output_path: Path) -> Path:
    return save_json(report, output_path)


__all__ = ["build_trajectory_report", "save_trajectory_report"]
