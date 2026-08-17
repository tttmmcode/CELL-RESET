"""
CELL-RESET v8.0
================

Cell-State Annotation Pipeline Orchestrator (Phase 3)

Purpose
-------
Connects the entire Phase 3 checklist in order:

1.  (Part 1)  Load + verify Phase 2's integrated.h5ad -- hard gate.
2.  (Part 2)  PCA variance diagnostics (does not rerun Harmony).
3.  (Part 3)  Nearest-neighbor graph on the Harmony-corrected embedding.
4.  (Part 4)  UMAP embedding + batch-mixing sanity check.
5.  (Part 5)  Leiden clustering with a resolution sweep.
6.  Marker-expression sourcing from Phase 1 raw output (see
    marker_expression.py for why this is necessary).
7.  (Part 6)  Malignant/immune/stromal cell-type annotation.
8.  (Part 7)  SCLC molecular subtype annotation.
9.  (Part 8)  Therapy-resistance annotation.
10. (Part 10) Cluster + resistance-class marker gene analysis.
11. (Part 9)  Biological discovery synthesis (the priority section).
12. (Part 11) Publication-quality figures.
13. (Part 12) Save the annotated h5ad + the full JSON report.

Design principle
-----------------
FAIL LOUD, not fail-safe: unlike Phase 1/2 (which process many
independent datasets and isolate per-dataset failures), Phase 3 operates
on a single already-integrated object -- there is nothing meaningful to
isolate a failure from, so any stage failing aborts the run with a clear
exception rather than silently producing a partial/misleading annotation.
Part 1 in particular is a hard gate: invalid Phase 2 input stops the
pipeline before any Phase 3 computation runs.
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Optional, Union
import logging
import traceback

import anndata as ad

from cellreset.config import load_annotation_config
from cellreset.constants import (
    ANNOTATED_DIR,
    PREPROCESSED_DIR,
    PREPROCESSED_INTEGRATED_SUBDIR,
    PROCESSED_DIR,
    RESULTS_DIR,
    SINGLE_CELL_SUBDIR,
)

from . import visualization as viz
from .celltype import annotate_cell_types
from .clustering import run_clustering
from .dimensionality import compute_pca_diagnostics
from .discovery import synthesize_biological_findings
from .embedding import compute_umap
from .exceptions import AnnotationError, InputValidationError
from .markers import rank_group_markers
from .marker_expression import load_marker_expression
from .neighbors import compute_neighbor_graph
from .reports import build_annotation_report, save_annotation_report
from .resistance import annotate_resistance
from .subtype import annotate_sclc_subtypes
from .types import (
    AnnotationConfig,
    CellTypeConfig,
    ClusteringConfig,
    MarkerAnalysisConfig,
    NeighborsConfig,
    PCAConfig,
    ResistanceConfig,
    SubtypeConfig,
    UMAPConfig,
)
from .verification import verify_integrated_dataset

logger = logging.getLogger(__name__)

DEFAULT_INPUT_PATH = PREPROCESSED_DIR / PREPROCESSED_INTEGRATED_SUBDIR / "integrated.h5ad"


# ============================================================
# CONFIG
# ============================================================

def _build_config(raw: Dict[str, Any]) -> AnnotationConfig:
    pca_raw = raw.get("pca", {}) or {}
    nb_raw = raw.get("neighbors", {}) or {}
    umap_raw = raw.get("umap", {}) or {}
    cl_raw = raw.get("clustering", {}) or {}
    mk_raw = raw.get("markers", {}) or {}
    ct_raw = raw.get("celltype", {}) or {}
    st_raw = raw.get("subtype", {}) or {}
    rs_raw = raw.get("resistance", {}) or {}

    return AnnotationConfig(
        pca=PCAConfig(
            max_pcs=int(pca_raw.get("max_pcs", 50)),
            random_state=int(pca_raw.get("random_state", 0)),
            elbow_relative_threshold=float(pca_raw.get("elbow_relative_threshold", 0.10)),
        ),
        neighbors=NeighborsConfig(
            use_rep=nb_raw.get("use_rep", "X_pca_harmony"),
            n_neighbors=int(nb_raw.get("n_neighbors", 15)),
            metric=nb_raw.get("metric", "euclidean"),
            random_state=int(nb_raw.get("random_state", 0)),
            candidate_n_neighbors=tuple(nb_raw.get("candidate_n_neighbors", [10, 15, 30])),
        ),
        umap=UMAPConfig(
            min_dist=float(umap_raw.get("min_dist", 0.5)),
            spread=float(umap_raw.get("spread", 1.0)),
            random_state=int(umap_raw.get("random_state", 0)),
        ),
        clustering=ClusteringConfig(
            resolutions=tuple(cl_raw.get("resolutions", [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5])),
            default_resolution=float(cl_raw.get("default_resolution", 0.8)),
            flavor=cl_raw.get("flavor", "igraph"),
            n_iterations=int(cl_raw.get("n_iterations", 2)),
            random_state=int(cl_raw.get("random_state", 0)),
            silhouette_max_cells=int(cl_raw.get("silhouette_max_cells", 5000)),
            silhouette_tolerance=float(cl_raw.get("silhouette_tolerance", 0.25)),
            small_cluster_cell_threshold=int(cl_raw.get("small_cluster_cell_threshold", 50)),
        ),
        markers=MarkerAnalysisConfig(
            method=mk_raw.get("method", "wilcoxon"),
            n_genes=int(mk_raw.get("n_genes", 50)),
            min_log2fc=float(mk_raw.get("min_log2fc", 1.0)),
            max_pval_adj=float(mk_raw.get("max_pval_adj", 0.05)),
        ),
        celltype=CellTypeConfig(
            malignant_score_threshold=float(ct_raw.get("malignant_score_threshold", 0.1)),
            immune_ptprc_expressed_threshold=float(ct_raw.get("immune_ptprc_expressed_threshold", 0.5)),
            lineage_score_threshold=float(ct_raw.get("lineage_score_threshold", 0.1)),
        ),
        subtype=SubtypeConfig(
            subtype_score_threshold=float(st_raw.get("subtype_score_threshold", 0.1)),
            neuroendocrine_score_threshold=float(st_raw.get("neuroendocrine_score_threshold", 0.1)),
            hybrid_margin=float(st_raw.get("hybrid_margin", 0.05)),
        ),
        resistance=ResistanceConfig(
            resistant_percentile=float(rs_raw.get("resistant_percentile", 0.75)),
            sensitive_percentile=float(rs_raw.get("sensitive_percentile", 0.25)),
        ),
    )


# ============================================================
# MAIN PIPELINE
# ============================================================

def run_annotation_pipeline(
    input_path: Union[str, Path] = DEFAULT_INPUT_PATH,
    output_dir: Union[str, Path] = ANNOTATED_DIR,
    figures_dir: Optional[Union[str, Path]] = None,
    reports_dir: Optional[Union[str, Path]] = None,
    single_cell_dir: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """
    Execute the full CELL-RESET Phase 3 cell-state annotation pipeline.

    `figures_dir`/`reports_dir` default to the project's real
    results/figures/annotation and results/reports/annotation (mirrors
    preprocess.py's convention) but are overridable so tests/tooling can
    sandbox a full run without writing into the real results/ directory.
    `single_cell_dir` (default data/processed/single_cell) is where
    marker_expression.py sources Phase 1 raw output from -- also
    overridable for the same sandboxing reason.
    """

    start_time = datetime.now()

    input_path = Path(input_path)
    output_path = Path(output_dir)
    figures_dir = Path(figures_dir) if figures_dir is not None else RESULTS_DIR / "figures" / "annotation"
    reports_dir = Path(reports_dir) if reports_dir is not None else RESULTS_DIR / "reports" / "annotation"
    single_cell_dir = Path(single_cell_dir) if single_cell_dir is not None else PROCESSED_DIR / SINGLE_CELL_SUBDIR

    for directory in (output_path, figures_dir, reports_dir):
        directory.mkdir(parents=True, exist_ok=True)

    config = _build_config(load_annotation_config())

    logger.info("CELL-RESET v8.0 Phase 3 (cell-state annotation) pipeline starting")
    logger.info("Input: %s", input_path)
    logger.info("Output: %s", output_path)

    if not input_path.exists():
        raise InputValidationError(f"Phase 2 integrated output not found: {input_path} (run preprocess.py first)")

    # ========================================================
    # PART 1: LOAD + VERIFY (hard gate)
    # ========================================================

    try:
        adata = ad.read_h5ad(input_path)
    except Exception as exc:
        raise InputValidationError(f"Failed to read Phase 2 integrated output {input_path}: {exc}") from exc

    verification = verify_integrated_dataset(adata)
    if not verification["is_valid"]:
        raise InputValidationError(f"Phase 2 input verification failed -- aborting Phase 3: {verification['errors']}")

    try:
        # ========================================================
        # PART 2: PCA DIAGNOSTICS
        # ========================================================

        pca_stats = compute_pca_diagnostics(adata, config.pca)
        viz.plot_pca_variance(pca_stats, figures_dir / "pca_variance.png")

        # ========================================================
        # PART 3: NEIGHBOR GRAPH
        # ========================================================

        adata, neighbors_stats = compute_neighbor_graph(adata, config.neighbors)

        # ========================================================
        # PART 4: UMAP
        # ========================================================

        adata, umap_stats = compute_umap(adata, config.umap)
        viz.plot_umap_categorical(adata, "dataset_name", figures_dir / "umap_batch.png", "UMAP by dataset (batch)")
        viz.plot_umap_categorical(adata, "source_hint", figures_dir / "umap_source.png", "UMAP by source (GEO series)")

        # ========================================================
        # PART 5: CLUSTERING
        # ========================================================

        adata, clustering_stats = run_clustering(adata, config.clustering)
        viz.plot_umap_categorical(adata, "leiden", figures_dir / "umap_clusters.png", "UMAP by Leiden cluster")

        # ========================================================
        # MARKER EXPRESSION SOURCING (feeds Parts 6/7/8)
        # ========================================================

        marker_adata, marker_expression_stats = load_marker_expression(adata, single_cell_dir=single_cell_dir)

        # ========================================================
        # PART 6: CELL-TYPE ANNOTATION
        # ========================================================

        adata, celltype_stats = annotate_cell_types(adata, marker_adata, config.celltype)
        viz.plot_umap_categorical(adata, "cell_type", figures_dir / "umap_celltype.png", "UMAP by cell type")

        # ========================================================
        # PART 7: SCLC SUBTYPE ANNOTATION
        # ========================================================

        adata, subtype_stats = annotate_sclc_subtypes(adata, marker_adata, config.subtype)
        viz.plot_umap_categorical(adata, "sclc_subtype", figures_dir / "umap_subtype.png", "UMAP by SCLC molecular subtype")
        viz.plot_subtype_composition(adata, figures_dir / "subtype_composition.png")

        # ========================================================
        # PART 8: THERAPY RESISTANCE ANNOTATION
        # ========================================================

        adata, resistance_stats = annotate_resistance(adata, marker_adata, config.resistance)
        viz.plot_umap_categorical(adata, "resistance_class", figures_dir / "umap_resistance.png", "UMAP by resistance class")
        viz.plot_umap_continuous(adata, "resistance_score", figures_dir / "umap_resistance_score.png", "UMAP: resistance score")
        viz.plot_resistance_score_distribution(adata, figures_dir / "resistance_score_distribution.png")
        viz.plot_paired_treatment_comparison(resistance_stats, figures_dir / "paired_treatment_comparison.png")

        # ========================================================
        # PART 10: MARKER GENE / DE ANALYSIS
        # ========================================================

        adata, cluster_marker_stats = rank_group_markers(adata, "leiden", config.markers)
        viz.plot_marker_dotplot(adata, cluster_marker_stats, figures_dir / "cluster_marker_dotplot.png")

        adata, resistance_marker_stats = rank_group_markers(
            adata, "resistance_class", config.markers, uns_key="rank_genes_resistance_class",
        )
        cluster_marker_stats["resistance_class_markers"] = resistance_marker_stats

        # ========================================================
        # PART 9: BIOLOGICAL DISCOVERY SYNTHESIS
        # ========================================================

        discovery_result = synthesize_biological_findings(adata)

    except AnnotationError:
        raise
    except Exception as exc:
        logger.error("Unexpected error during Phase 3 pipeline")
        logger.error(traceback.format_exc())
        raise AnnotationError(f"Phase 3 pipeline failed: {exc}") from exc

    # ========================================================
    # PART 12: SAVE OUTPUTS
    # ========================================================

    annotated_path = output_path / "annotated.h5ad"
    adata.write_h5ad(annotated_path)

    runtime_seconds = (datetime.now() - start_time).total_seconds()

    report = build_annotation_report(
        verification=verification,
        pca=pca_stats,
        neighbors=neighbors_stats,
        umap=umap_stats,
        clustering=clustering_stats,
        marker_expression=marker_expression_stats,
        cell_type=celltype_stats,
        subtype=subtype_stats,
        resistance=resistance_stats,
        cluster_markers=cluster_marker_stats,
        discovery=discovery_result,
        runtime_seconds=runtime_seconds,
    )
    report_path = reports_dir / "annotation_report.json"
    save_annotation_report(report, report_path)

    summary: Dict[str, Any] = {
        "annotated_output": str(annotated_path),
        "report_path": str(report_path),
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "n_clusters": clustering_stats["n_clusters_final"],
        "n_malignant_cells": celltype_stats["n_malignant"],
        "single_most_important_finding": discovery_result["findings"]["single_most_important_finding"],
        "runtime_seconds": runtime_seconds,
    }

    logger.info("PHASE 3 CELL-STATE ANNOTATION COMPLETE")
    logger.info("Duration: %.2fs", runtime_seconds)
    logger.info("%d cells, %d clusters, %d malignant cells", adata.n_obs, summary["n_clusters"], summary["n_malignant_cells"])

    return summary


__all__ = ["run_annotation_pipeline"]
