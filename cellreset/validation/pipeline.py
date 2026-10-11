"""
CELL-RESET v8.0
================

pipeline.py

Orchestrates the Phase 3 rigor/statistical-validation layer: pseudobulk
DE, marker-panel circularity sensitivity, threshold sensitivity, TF
gene-space coverage, and the DepMap external-validation interface.

Design principle: same "FAIL LOUD, not fail-safe" philosophy as
cellreset/annotation/pipeline.py -- this is a scientific-integrity
check, not a per-dataset ETL step; a silently-skipped analysis here
would be worse than a loud crash.

This module reads Phase 3's already-saved `annotated.h5ad` (does not
recompute or modify anything in cellreset/annotation) and writes only
a new report -- no existing output is touched.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional, Union
import logging
import time

import numpy as np
import scipy.sparse as sp
import anndata as ad
import pandas as pd

from cellreset.constants import ANNOTATED_DIR, PROCESSED_DIR, RESULTS_DIR, SINGLE_CELL_SUBDIR
from cellreset.annotation.marker_expression import load_marker_expression
from cellreset.annotation.types import ALL_MARKER_GENES

from .cluster_selection import select_focal_cluster_by_malignant_resistance
from .exceptions import ValidationError
from .types import ValidationConfig
from .pseudobulk import build_pseudobulk, run_pseudobulk_de
from .circularity import run_circularity_analysis
from .sensitivity import run_threshold_sensitivity
from .tf_panel import run_tf_coverage_report
from .depmap_interface import build_depmap_interface
from .reports import build_validation_report, save_validation_report

logger = logging.getLogger(__name__)

DEFAULT_INPUT_PATH = ANNOTATED_DIR / "annotated.h5ad"

# Only what pseudobulk aggregation actually needs -- `adata[mask].copy()`
# on the full 121K-cell object also copies obsp (connectivities/distances,
# ~121227x121227 sparse graphs) and every obsm embedding, which is both
# unnecessary here and, on a storage/memory-constrained machine, was
# observed to raise numpy._core._exceptions._ArrayMemoryError. Building a
# minimal AnnData directly from just the counts layer + the obs columns
# pseudobulk.py's carry-through needs avoids that entirely.
_PSEUDOBULK_OBS_COLUMNS = (
    "dataset_name", "leiden", "treatment_class", "treatment", "cell_line",
    "is_malignant", "sclc_subtype", "resistance_class",
)


def _minimal_adata_for_pseudobulk(adata: "ad.AnnData", cell_mask: "np.ndarray") -> "ad.AnnData":
    idx = np.flatnonzero(cell_mask)
    counts = adata.layers["counts"]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    counts_sub = counts[idx].tocsr()

    cols = [c for c in _PSEUDOBULK_OBS_COLUMNS if c in adata.obs.columns]
    obs_sub = adata.obs.iloc[idx][cols].copy()

    minimal = ad.AnnData(X=counts_sub, obs=obs_sub, var=adata.var[[]].copy())
    minimal.layers["counts"] = counts_sub
    return minimal


def _run_pseudobulk_suite(adata: "ad.AnnData", config: ValidationConfig) -> dict[str, Any]:
    """Runs the pseudobulk comparisons the audit specifically asked for."""

    malignant = _minimal_adata_for_pseudobulk(adata, adata.obs["is_malignant"].to_numpy())
    # DEF-001 fix: must be the malignant-only mean -- this focal_cluster
    # choice drives the headline cluster{focal_cluster}_vs_other_malignant
    # pseudobulk DE comparison below, so an all-cells-biased selection
    # here would be the highest-impact instance of this bug. See
    # cluster_selection.py's docstring for the full rationale.
    focal_cluster = select_focal_cluster_by_malignant_resistance(adata, "leiden")
    root_candidate_cluster = str(adata.obs["leiden"].value_counts().idxmax())  # largest cluster, see trajectory module for root justification

    comparisons: dict[str, Any] = {}

    # --- A + B: cluster-level pseudobulk (dataset_name x leiden), malignant cells only ---
    by_cluster_pb = build_pseudobulk(malignant, ["dataset_name", "leiden"], config.pseudobulk)
    by_cluster_pb.obs["is_focal"] = (by_cluster_pb.obs["leiden"] == focal_cluster).map({True: "focal", False: "other_malignant"})

    de_focal_vs_rest, stats_focal_vs_rest = run_pseudobulk_de(
        by_cluster_pb, "is_focal", "focal", "other_malignant", config.pseudobulk,
    )
    comparisons[f"cluster{focal_cluster}_vs_other_malignant"] = {
        "stats": stats_focal_vs_rest,
        "top_up_in_focal": stats_focal_vs_rest.get("top_up_genes", []),
        "top_down_in_focal": stats_focal_vs_rest.get("top_down_genes", []),
    }

    if root_candidate_cluster != focal_cluster:
        mask = by_cluster_pb.obs["leiden"].isin([focal_cluster, root_candidate_cluster])
        pair_pb = by_cluster_pb[mask].copy()
        de_focal_vs_root, stats_focal_vs_root = run_pseudobulk_de(
            pair_pb, "leiden", focal_cluster, root_candidate_cluster, config.pseudobulk,
        )
        comparisons[f"cluster{focal_cluster}_vs_cluster{root_candidate_cluster}"] = {
            "stats": stats_focal_vs_root,
            "top_up_in_focal": stats_focal_vs_root.get("top_up_genes", []),
            "top_down_in_focal": stats_focal_vs_root.get("top_down_genes", []),
        }

    # --- C/D: sample-level pseudobulk (dataset_name only), drug-exposed vs treatment-naive ---
    by_sample_pb = build_pseudobulk(malignant, ["dataset_name"], config.pseudobulk)
    by_sample_pb.obs["exposure_group"] = by_sample_pb.obs["treatment_class"].map(
        {"drug_exposed": "exposed", "resistant_derivative": "exposed", "treatment_naive": "naive"}
    ).fillna("other")

    de_exposed, stats_exposed = run_pseudobulk_de(by_sample_pb, "exposure_group", "exposed", "naive", config.pseudobulk)
    comparisons["drug_exposed_vs_treatment_naive_samples"] = {
        "stats": stats_exposed,
        "top_up_in_exposed": stats_exposed.get("top_up_genes", []),
        "top_down_in_exposed": stats_exposed.get("top_down_genes", []),
        "note": (
            "This IS the sample-level 'resistance-associated vs non-resistance-associated' "
            "comparison -- treatment_class (parsed from real GEO sample names) is the only "
            "sample-level resistance-relevant metadata this cohort has; resistance_class is a "
            "per-cell computed label, not sample metadata, so it cannot be used as a pseudobulk "
            "grouping variable without reintroducing the same circularity this analysis exists to check."
        ),
    }

    return {
        "focal_cluster": focal_cluster,
        "root_candidate_cluster": root_candidate_cluster,
        "n_pseudo_samples_by_cluster": int(by_cluster_pb.n_obs),
        "n_pseudo_samples_by_sample": int(by_sample_pb.n_obs),
        "comparisons": comparisons,
    }


def run_validation_pipeline(
    input_path: Union[str, Path] = DEFAULT_INPUT_PATH,
    single_cell_dir: Optional[Union[str, Path]] = None,
    reports_dir: Optional[Union[str, Path]] = None,
    config: Optional[ValidationConfig] = None,
) -> dict[str, Any]:
    """
    Runs the full Phase 3 rigor/validation suite against an already
    -annotated Phase 3 output and saves a JSON report. Returns the
    report dict.
    """

    start = time.time()
    config = config or ValidationConfig()
    input_path = Path(input_path)
    single_cell_dir = Path(single_cell_dir) if single_cell_dir is not None else PROCESSED_DIR / SINGLE_CELL_SUBDIR
    reports_dir = Path(reports_dir) if reports_dir is not None else RESULTS_DIR / "reports" / "validation"
    reports_dir.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        raise ValidationError(f"Phase 3 annotated output not found: {input_path} (run annotate.py first).")

    logger.info("Loading Phase 3 annotated output: %s", input_path)
    try:
        adata = ad.read_h5ad(input_path)
    except Exception as exc:
        raise ValidationError(f"Failed to read {input_path}: {exc}") from exc

    required_cols = ("leiden", "is_malignant", "resistance_score", "dataset_name", "treatment_class", "sclc_subtype")
    missing = [c for c in required_cols if c not in adata.obs.columns]
    if missing:
        raise ValidationError(f"annotated.h5ad missing required obs column(s) {missing} -- is this a real Phase 3 output?")

    logger.info("Sourcing marker expression for circularity re-scoring...")
    marker_adata, marker_stats = load_marker_expression(adata, ALL_MARKER_GENES, single_cell_dir)

    logger.info("Running circularity sensitivity analysis...")
    circularity = run_circularity_analysis(adata, marker_adata, config.circularity)

    logger.info("Running threshold sensitivity analysis...")
    sensitivity = run_threshold_sensitivity(adata, config.sensitivity)

    logger.info("Running pseudobulk differential expression suite...")
    pseudobulk = _run_pseudobulk_suite(adata, config)

    logger.info("Running TF gene-space coverage report...")
    tf_coverage = run_tf_coverage_report(list(adata.var_names), single_cell_dir, config.tf_panel)

    logger.info("Building DepMap external-validation interface...")
    depmap = build_depmap_interface(config=config.depmap)

    runtime = time.time() - start
    report = build_validation_report(
        circularity=circularity, sensitivity=sensitivity, pseudobulk=pseudobulk,
        tf_coverage=tf_coverage, depmap=depmap, runtime_seconds=runtime,
    )

    report_path = reports_dir / "rigor_report.json"
    save_validation_report(report, report_path)
    report["report_path"] = str(report_path)

    logger.info("Phase 3 rigor/validation suite finished in %.1fs -> %s", runtime, report_path)

    return report


__all__ = ["run_validation_pipeline", "DEFAULT_INPUT_PATH"]
