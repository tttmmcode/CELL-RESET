"""
CELL-RESET v8.0
================

Preprocessing Pipeline Orchestrator (Phase 2)

Purpose
-------
Connects the entire preprocessing system:

1. Discover Phase 1 single-cell outputs (data/processed/single_cell/*.h5ad)
2. Per dataset: QC -> filter -> save (fail-safe per dataset)
3. Harmonize gene space across every successfully-filtered dataset
4. Integrate into one combined AnnData (batch/source/dataset labels + provenance)
5. Normalize + select HVGs on the integrated object
6. PCA + Harmony batch correction
7. Save the integrated output + a preprocessing report + figures

Design principle
-----------------
FAIL SAFE BY DESIGN, mirroring cellreset/ingestion/pipeline.py:
- One dataset's QC/filtering failure does NOT stop the others
- Full logging at every stage
- Deterministic gene ordering (harmonize_gene_space sorts genes) so
  results are reproducible across runs regardless of Python's
  hash-randomized set iteration order

Reference tables (DepMap CCLE/CRISPR/sample_info) are bulk data, not
single-cell -- intentionally out of scope here, matching how Phase 1
already treats them as a separate category.
"""

from __future__ import annotations

from dataclasses import asdict
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Union
import logging
import traceback

import anndata as ad
import numpy as np
import scanpy as sc

from cellreset.config import load_preprocessing_config
from cellreset.constants import (
    PROCESSED_DIR,
    PREPROCESSED_DIR,
    PREPROCESSED_PER_SAMPLE_SUBDIR,
    PREPROCESSED_INTEGRATED_SUBDIR,
    SINGLE_CELL_SUBDIR,
    RESULTS_DIR,
)
from cellreset.ingestion.save import save_json

from . import visualization as viz
from .batch_correction import run_batch_correction
from .exceptions import PreprocessingError
from .filtering import filter_dataset
from .hvg import select_hvgs
from .integration import harmonize_gene_space, integrate_datasets
from .normalization import normalize, scale
from .qc import generate_qc_summary, qc_summary_to_dict
from .reports import build_preprocessing_report, save_preprocessing_report
from .types import (
    BatchCorrectionConfig,
    FilterConfig,
    HVGConfig,
    IntegrationConfig,
    NormalizationConfig,
    PreprocessingConfig,
    QCConfig,
)

logger = logging.getLogger(__name__)


# ============================================================
# CONFIG
# ============================================================

def _build_config(raw: Dict[str, Any]) -> PreprocessingConfig:
    """
    Convert the plain dict returned by cellreset.config.load_preprocessing_config()
    into the typed PreprocessingConfig dataclass bundle.
    """

    qc_raw = raw.get("qc", {}) or {}
    filt_raw = raw.get("filtering", {}) or {}
    norm_raw = raw.get("normalization", {}) or {}
    hvg_raw = raw.get("hvg", {}) or {}
    bc_raw = raw.get("batch_correction", {}) or {}
    integ_raw = raw.get("integration", {}) or {}

    return PreprocessingConfig(
        qc=QCConfig(
            mito_prefixes=tuple(qc_raw.get("mito_prefixes", ("MT-",))),
            ribo_prefixes=tuple(qc_raw.get("ribo_prefixes", ("RPS", "RPL"))),
            n_mads=float(qc_raw.get("n_mads", 5.0)),
        ),
        filtering=FilterConfig(
            min_genes_per_cell=filt_raw.get("min_genes_per_cell", 200),
            min_counts_per_cell=filt_raw.get("min_counts_per_cell"),
            max_counts_per_cell=filt_raw.get("max_counts_per_cell"),
            max_pct_mito=filt_raw.get("max_pct_mito", 20.0),
            max_pct_ribo=filt_raw.get("max_pct_ribo", 100.0),
            min_complexity=filt_raw.get("min_complexity"),
            drop_mad_outliers=bool(filt_raw.get("drop_mad_outliers", False)),
            min_cells_per_gene=filt_raw.get("min_cells_per_gene", 3),
            min_counts_per_gene=filt_raw.get("min_counts_per_gene"),
            drop_constant_genes=bool(filt_raw.get("drop_constant_genes", True)),
        ),
        normalization=NormalizationConfig(
            target_sum=norm_raw.get("target_sum"),
            log_transform=bool(norm_raw.get("log_transform", True)),
            scale=bool(norm_raw.get("scale", True)),
            max_value=norm_raw.get("max_value", 10.0),
        ),
        hvg=HVGConfig(
            n_top_genes=int(hvg_raw.get("n_top_genes", 2000)),
            flavor=hvg_raw.get("flavor", "seurat"),
            batch_key=hvg_raw.get("batch_key", "dataset_name"),
        ),
        batch_correction=BatchCorrectionConfig(
            method=bc_raw.get("method", "harmony"),
            batch_key=bc_raw.get("batch_key", "dataset_name"),
            n_pcs=int(bc_raw.get("n_pcs", 50)),
        ),
        integration=IntegrationConfig(
            exclude_datasets=tuple(integ_raw.get("exclude_datasets", []) or []),
        ),
    )


# ============================================================
# PER-DATASET STAGE
# ============================================================

def _discover_single_cell_outputs(input_dir: Path) -> List[Path]:
    return sorted(input_dir.glob("*.h5ad"))


def _preprocess_one_dataset(
    h5ad_path: Path,
    config: PreprocessingConfig,
    per_sample_dir: Path,
    figures_dir: Path,
) -> tuple[ad.AnnData, Dict[str, Any]]:
    dataset_start = datetime.now()
    dataset_name = h5ad_path.stem

    adata = ad.read_h5ad(h5ad_path)

    qc_summary = generate_qc_summary(adata, dataset_name, config.qc)

    try:
        viz.plot_qc_metrics(adata, figures_dir / f"{dataset_name}_qc.png", dataset_name)
    except Exception:
        logger.warning("Could not render QC plot for %s", dataset_name, exc_info=True)

    filtered, filter_stats = filter_dataset(adata, config.filtering, dataset_name)

    out_path = per_sample_dir / f"{dataset_name}.h5ad"
    filtered.write_h5ad(out_path)

    qc_summary_dict = qc_summary_to_dict(qc_summary)
    qc_path = per_sample_dir / f"{dataset_name}_qc_summary.json"
    save_json({**qc_summary_dict, "filter_stats": asdict(filter_stats)}, qc_path)

    runtime_seconds = (datetime.now() - dataset_start).total_seconds()

    result: Dict[str, Any] = {
        "dataset_name": dataset_name,
        "success": True,
        "runtime_seconds": runtime_seconds,
        "output_path": str(out_path),
        "qc_summary_path": str(qc_path),
        "qc_summary": qc_summary_dict,
        "filter_stats": asdict(filter_stats),
    }

    logger.info("Completed preprocessing for %s in %.2fs", dataset_name, runtime_seconds)

    return filtered, result


# ============================================================
# INTEGRATION STAGE
# ============================================================

def _run_integration_stage(
    filtered_adatas: List[ad.AnnData],
    dataset_names: List[str],
    source_hints: List[Optional[str]],
    categories: List[Optional[str]],
    config: PreprocessingConfig,
    integrated_dir: Path,
    figures_dir: Path,
) -> tuple[Optional[Path], Dict[str, Any]]:
    """
    Harmonize gene space, integrate, normalize, select HVGs, and run
    batch correction on the combined object. Returns the saved output
    path (or None on failure) plus a dict of per-stage stats.
    """

    stats: Dict[str, Any] = {
        "gene_harmonization": None,
        "integration": None,
        "normalization": None,
        "hvg": None,
        "batch_correction": None,
        "error": None,
    }

    try:
        harmonized, gene_stats = harmonize_gene_space(filtered_adatas, dataset_names)
        stats["gene_harmonization"] = gene_stats

        integrated, integration_stats = integrate_datasets(harmonized, dataset_names, source_hints, categories)
        stats["integration"] = integration_stats

        counts_before = np.asarray(integrated.X.sum(axis=1)).ravel()

        integrated, normalization_stats = normalize(integrated, config.normalization)
        stats["normalization"] = normalization_stats

        counts_after = np.asarray(integrated.X.sum(axis=1)).ravel()

        try:
            viz.plot_normalization_effect(counts_before, counts_after, figures_dir / "normalization_effect.png")
        except Exception:
            logger.warning("Could not render normalization plot", exc_info=True)

        integrated, hvg_stats = select_hvgs(integrated, config.hvg)
        stats["hvg"] = hvg_stats

        try:
            viz.plot_hvg(integrated, figures_dir / "hvg.png")
        except Exception:
            logger.warning("Could not render HVG plot", exc_info=True)

        # PCA is computed on an HVG-subset, scaled *copy* so batch
        # correction has a well-conditioned embedding to work with, then
        # the resulting components are attached back onto the full
        # (all-genes) integrated object -- no genes are ever discarded
        # from the saved AnnData.
        hvg_mask = integrated.var["highly_variable"].to_numpy()
        n_hvg = int(hvg_mask.sum())

        embedding_source = integrated[:, hvg_mask].copy() if n_hvg > 0 else integrated.copy()
        embedding_source = scale(embedding_source, config.normalization)

        n_comps = max(2, min(config.batch_correction.n_pcs, embedding_source.n_obs - 1, embedding_source.n_vars - 1))
        sc.pp.pca(embedding_source, n_comps=n_comps)

        integrated.obsm["X_pca"] = embedding_source.obsm["X_pca"]
        pca_before = integrated.obsm["X_pca"].copy()

        integrated, batch_stats = run_batch_correction(integrated, config.batch_correction)
        stats["batch_correction"] = batch_stats

        if "X_pca_harmony" in integrated.obsm:
            try:
                viz.plot_batch_correction(
                    pca_before,
                    integrated.obsm["X_pca_harmony"],
                    integrated.obs[config.batch_correction.batch_key].to_numpy(),
                    figures_dir / "batch_correction.png",
                )
            except Exception:
                logger.warning("Could not render batch correction plot", exc_info=True)

        integrated_path = integrated_dir / "integrated.h5ad"
        integrated.write_h5ad(integrated_path)

        return integrated_path, stats

    except PreprocessingError as exc:
        logger.error("Integration stage failed: %s", exc)
        stats["error"] = str(exc)
        return None, stats

    except Exception as exc:
        logger.error("Unexpected error during integration stage")
        logger.error(traceback.format_exc())
        stats["error"] = str(exc)
        return None, stats


# ============================================================
# MAIN PIPELINE
# ============================================================

def run_preprocessing_pipeline(
    input_dir: Union[str, Path] = PROCESSED_DIR / SINGLE_CELL_SUBDIR,
    output_dir: Union[str, Path] = PREPROCESSED_DIR,
    figures_dir: Union[str, Path, None] = None,
    reports_dir: Union[str, Path, None] = None,
) -> Dict[str, Any]:
    """
    Execute the full CELL-RESET Phase 2 preprocessing pipeline.

    Reads every Phase 1 single-cell `.h5ad` under `input_dir`, QCs and
    filters each independently, then harmonizes/integrates/normalizes/
    batch-corrects the survivors into one combined object.

    `figures_dir`/`reports_dir` default to the project's real
    results/figures/preprocessing and results/reports/preprocessing
    (the convention preprocess.py runs use) but are overridable so
    tests/tooling can sandbox a full run without writing into the real
    results/ directory.

    Returns
    -------
    dict
        Summary report of pipeline execution (mirrors the shape of
        cellreset.ingestion.pipeline.run_pipeline's return value).
    """

    start_time = datetime.now()

    input_path = Path(input_dir)
    output_path = Path(output_dir)

    per_sample_dir = output_path / PREPROCESSED_PER_SAMPLE_SUBDIR
    integrated_dir = output_path / PREPROCESSED_INTEGRATED_SUBDIR
    figures_dir = Path(figures_dir) if figures_dir is not None else RESULTS_DIR / "figures" / "preprocessing"
    reports_dir = Path(reports_dir) if reports_dir is not None else RESULTS_DIR / "reports" / "preprocessing"

    for directory in (per_sample_dir, integrated_dir, figures_dir, reports_dir):
        directory.mkdir(parents=True, exist_ok=True)

    config = _build_config(load_preprocessing_config())

    logger.info("CELL-RESET v8.0 Phase 2 preprocessing pipeline starting")
    logger.info("Input: %s", input_path)
    logger.info("Output: %s", output_path)

    h5ad_files = _discover_single_cell_outputs(input_path)
    logger.info("Discovered %d Phase 1 single-cell outputs", len(h5ad_files))

    per_dataset_results: List[Dict[str, Any]] = []
    filtered_adatas: List[ad.AnnData] = []
    dataset_names: List[str] = []
    source_hints: List[Optional[str]] = []
    categories: List[Optional[str]] = []

    # ========================================================
    # STAGE 1: PER-DATASET QC + FILTERING
    # ========================================================

    for h5ad_path in h5ad_files:
        dataset_name = h5ad_path.stem
        logger.info("Preprocessing dataset: %s", dataset_name)

        try:
            filtered, result = _preprocess_one_dataset(h5ad_path, config, per_sample_dir, figures_dir)

            excluded = dataset_name in config.integration.exclude_datasets
            result["excluded_from_integration"] = excluded

            per_dataset_results.append(result)

            if excluded:
                logger.info(
                    "Excluding %s from cross-dataset integration (config: integration.exclude_datasets)",
                    dataset_name,
                )
            else:
                filtered_adatas.append(filtered)
                dataset_names.append(dataset_name)

                meta = filtered.uns.get("cellreset_metadata", {})
                source_hints.append(meta.get("source_hint"))
                categories.append(meta.get("category"))

        except PreprocessingError as exc:
            logger.error("Preprocessing error: %s | %s", dataset_name, exc)
            per_dataset_results.append({
                "dataset_name": dataset_name,
                "success": False,
                "error": str(exc),
                "type": type(exc).__name__,
            })
            continue

        except Exception as exc:
            logger.error("Unexpected error in %s", dataset_name)
            logger.error(traceback.format_exc())
            per_dataset_results.append({
                "dataset_name": dataset_name,
                "success": False,
                "error": str(exc),
                "type": "UnknownError",
            })
            continue

    # ========================================================
    # STAGE 2: GENE HARMONIZATION + INTEGRATION + NORMALIZATION
    #          + HVG SELECTION + BATCH CORRECTION
    # ========================================================

    integrated_path: Optional[Path] = None
    stage_stats: Dict[str, Any] = {
        "gene_harmonization": None,
        "integration": None,
        "normalization": None,
        "hvg": None,
        "batch_correction": None,
        "error": None,
    }

    if filtered_adatas:
        integrated_path, stage_stats = _run_integration_stage(
            filtered_adatas, dataset_names, source_hints, categories, config, integrated_dir, figures_dir,
        )
    else:
        logger.warning("No datasets survived per-dataset QC/filtering -- skipping integration.")
        stage_stats["error"] = "No datasets survived per-dataset QC/filtering."

    # ========================================================
    # FINAL SUMMARY + REPORT
    # ========================================================

    end_time = datetime.now()
    runtime_seconds = (end_time - start_time).total_seconds()

    report = build_preprocessing_report(
        per_dataset_results,
        stage_stats["gene_harmonization"],
        stage_stats["integration"],
        stage_stats["normalization"],
        stage_stats["hvg"],
        stage_stats["batch_correction"],
        runtime_seconds,
    )
    report_path = reports_dir / "preprocessing_report.json"
    save_preprocessing_report(report, report_path)

    summary: Dict[str, Any] = {
        "total": len(h5ad_files),
        "successful": sum(1 for r in per_dataset_results if r.get("success")),
        "failed": sum(1 for r in per_dataset_results if not r.get("success")),
        "failures": [r for r in per_dataset_results if not r.get("success")],
        "integrated_output": str(integrated_path) if integrated_path else None,
        "integration_error": stage_stats["error"],
        "report_path": str(report_path),
        "runtime_seconds": runtime_seconds,
    }

    logger.info("PHASE 2 PREPROCESSING COMPLETE")
    logger.info("Duration: %.2fs", runtime_seconds)
    logger.info("Success: %d / %d", summary["successful"], summary["total"])

    return summary


__all__ = ["run_preprocessing_pipeline"]
