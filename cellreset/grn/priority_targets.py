"""
CELL-RESET v8.0
================

priority_targets.py

Defines a curated, documented, reduced target-gene panel for the Gate
D pilot-scale GRN run -- see network.py's module docstring for why a
reduced scope was necessary (native scikit-learn GENIE3 implementation
after arboreto/dask proved incompatible; measured Gate C runtime made
the originally-designed ~9,700-target-gene x 25,000-cell full run
impractical within this project's session/compute budget).

This is NOT an arbitrary subset. It is the union of every gene this
project has already found scientifically relevant through real,
completed analyses:
  - Cluster 5 vs Cluster 7 top-30 marker genes (both directions)
  - Cluster 5 vs Cluster 7 pseudobulk DE top hits (both directions)
  - Phase 4 trajectory-associated genes (early + late pseudotime)
  - The existing literature-grounded marker panels (cell type, SCLC
    subtype, resistance, dissociation-stress, HR-repair, cell-cycle)

Restricting the FULL-SCALE run's target genes to this set is a
documented tradeoff, not a silent one: any TF-target edge this run
finds is necessarily an edge onto a gene the project already
identified as relevant by an independent analysis, which is a
reasonable (if not exhaustive) way to spend a constrained compute
budget -- but it means genes NOT in this set cannot appear as targets
in this run's output, and that limitation must be stated wherever
this network's results are used.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import json
import logging

from cellreset.annotation.types import (
    CELL_TYPE_MARKERS, NEUROENDOCRINE_MARKERS, RESISTANCE_MARKERS, SCLC_SUBTYPE_MARKERS,
)
from cellreset.constants import RESULTS_DIR
from cellreset.validation.cluster_comparison import CELL_CYCLE_MARKERS, DISSOCIATION_STRESS_MARKERS, HR_REPAIR_MARKERS

logger = logging.getLogger(__name__)


def build_priority_target_genes() -> tuple[list[str], dict[str, Any]]:
    """Returns (sorted gene list, provenance dict showing exactly which source contributed which genes)."""

    sources: dict[str, set[str]] = {}

    comparison_path = RESULTS_DIR / "reports" / "cluster_comparison" / "cluster5_vs_cluster7.json"
    trajectory_path = RESULTS_DIR / "reports" / "trajectory" / "trajectory_report.json"

    if comparison_path.exists():
        comp = json.loads(comparison_path.read_text(encoding="utf-8"))["comparison"]
        sources["cluster5_vs_7_top30_markers"] = set(
            comp["marker_gene_comparison"].get("top30_markers_a", {}).get("value", [])
            + comp["marker_gene_comparison"].get("top30_markers_b", {}).get("value", [])
        )
        sources["cluster5_vs_7_pseudobulk_de_top"] = set(
            comp["pseudobulk_comparison"].get("top_up_in_a", {}).get("value", [])
            + comp["pseudobulk_comparison"].get("top_up_in_b", {}).get("value", [])
        )
    else:
        logger.warning("%s not found -- skipping cluster5-vs-7 contribution to the priority gene set.", comparison_path)

    if trajectory_path.exists():
        traj = json.loads(trajectory_path.read_text(encoding="utf-8"))["part_trajectory_associated_genes"]
        sources["trajectory_associated_genes"] = {
            g["gene"] for g in traj.get("late_pseudotime_genes", []) + traj.get("early_pseudotime_genes", [])
        }
    else:
        logger.warning("%s not found -- skipping trajectory-gene contribution to the priority gene set.", trajectory_path)

    literature_panel: set[str] = set()
    for panel in CELL_TYPE_MARKERS.values():
        literature_panel.update(panel)
    literature_panel.update(NEUROENDOCRINE_MARKERS)
    for panel in SCLC_SUBTYPE_MARKERS.values():
        literature_panel.update(panel)
    for panel in RESISTANCE_MARKERS.values():
        literature_panel.update(panel)
    literature_panel.update(DISSOCIATION_STRESS_MARKERS)
    literature_panel.update(HR_REPAIR_MARKERS)
    literature_panel.update(CELL_CYCLE_MARKERS)
    sources["existing_literature_marker_panels"] = literature_panel

    all_genes: set[str] = set()
    for genes in sources.values():
        all_genes.update(genes)

    provenance = {
        "n_genes_total": len(all_genes),
        "n_genes_per_source": {k: len(v) for k, v in sources.items()},
        # Exposed so callers scoring candidate regulators (e.g.
        # candidate_scoring.score_candidates) can pass DE-specific and
        # trajectory-specific evidence gene sets separately, rather
        # than the full merged target panel for both -- see DEF-034:
        # the original candidate_analysis.json run passed this same
        # merged `all_genes` set as BOTH de_evidence_genes and
        # trajectory_evidence_genes, making the two "independent"
        # evidence columns identical for every candidate by
        # construction, not actually independent checks.
        "gene_sets_by_source": {k: sorted(v) for k, v in sources.items()},
    }
    logger.info("Priority target gene panel: %d genes, sources: %s", len(all_genes), provenance["n_genes_per_source"])

    return sorted(all_genes), provenance


__all__ = ["build_priority_target_genes"]
