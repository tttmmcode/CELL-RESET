"""
CELL-RESET v8.0
================

pipeline.py -- Phase 5 GRN orchestrator (Gates A-D: gene panel, cell
scope, network inference). Gates E onward (stability, candidate
scoring, DepMap validation, falsification) are separate, deliberately
-not-yet-run modules/steps -- see results/reports/grn/final_phase5_report.md
for exactly what has and has not been done.

Execution order matters for memory safety (Part U): the cell-scope
subsample is selected FIRST, directly from `adata.obs` (cheap -- no
expression data needed for stratification), and the expression matrix
is only ever built for that small selected subset. Building the fresh
-normalized matrix for the full 121,227-cell object first (the
original design) hit a real `numpy._core._exceptions._ArrayMemoryError`
during this phase's first run attempt -- this ordering is the fix, not
an optimization.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional, Union
import logging
import time

import numpy as np
import scipy.sparse as sp
import anndata as ad

from cellreset.constants import ANNOTATED_DIR, PROCESSED_DIR, RESULTS_DIR, SINGLE_CELL_SUBDIR

from .exceptions import GRNError
from .types import GRNConfig
from .gene_panel import build_grn_input_matrix
from .cell_scope import build_grn_cell_scope
from .priority_targets import build_priority_target_genes
from .network import run_grn_inference

logger = logging.getLogger(__name__)

DEFAULT_INPUT_PATH = ANNOTATED_DIR / "annotated.h5ad"

_SCOPED_OBS_COLUMNS = ("dataset_name", "leiden", "treatment_class", "is_malignant", "total_counts")


def _minimal_scoped_adata(adata: "ad.AnnData", cell_indices: np.ndarray) -> "ad.AnnData":
    """Builds a small AnnData for exactly `cell_indices` -- counts + the obs columns downstream steps need, no obsp/obsm/uns copy."""

    counts = adata.layers["counts"]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    counts_sub = counts[cell_indices].tocsr()

    cols = [c for c in _SCOPED_OBS_COLUMNS if c in adata.obs.columns]
    obs_sub = adata.obs.iloc[cell_indices][cols].copy()

    scoped = ad.AnnData(X=counts_sub, obs=obs_sub, var=adata.var[[]].copy())
    scoped.layers["counts"] = counts_sub
    return scoped


def run_grn_pipeline(
    input_path: Union[str, Path] = DEFAULT_INPUT_PATH,
    single_cell_dir: Optional[Union[str, Path]] = None,
    reports_dir: Optional[Union[str, Path]] = None,
    config: Optional[GRNConfig] = None,
    use_priority_target_genes: bool = True,
) -> dict[str, Any]:
    """
    Runs Gates A(data load)-D(network inference). Returns a dict with
    the network DataFrame and all stage stats.
    """

    start = time.time()
    config = config or GRNConfig()
    input_path = Path(input_path)
    single_cell_dir = Path(single_cell_dir) if single_cell_dir is not None else PROCESSED_DIR / SINGLE_CELL_SUBDIR
    reports_dir = Path(reports_dir) if reports_dir is not None else RESULTS_DIR / "reports" / "grn"
    reports_dir.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        raise GRNError(f"Phase 3 annotated output not found: {input_path}")

    logger.info("[Gate A] Loading %s", input_path)
    adata = ad.read_h5ad(input_path)

    logger.info("[Gate B] Building stratified malignant-cell scope (from obs only, cheap)...")
    cell_indices, cell_scope_stats = build_grn_cell_scope(adata, config.cell_scope)

    logger.info("Subsetting to %d selected cells (minimal object, no obsp/obsm copy) before any expression work...", len(cell_indices))
    scoped_adata = _minimal_scoped_adata(adata, cell_indices)
    del adata  # free the full 121K-cell object before the memory-heavier steps below

    restrict_targets_to = None
    priority_gene_provenance = None
    if use_priority_target_genes:
        logger.info("[Gate B] Building curated priority target-gene panel...")
        restrict_targets_to, priority_gene_provenance = build_priority_target_genes()

    logger.info("[Gate B] Building GRN input matrix (TF panel + Phase 1 raw recovery) for the scoped cells only...")
    grn_adata, gene_panel_stats = build_grn_input_matrix(
        scoped_adata, single_cell_dir=single_cell_dir, config=config.gene_panel, restrict_targets_to=restrict_targets_to,
    )

    logger.info("[Gate D] Running GRN inference (pilot/reduced scale -- see network.py docstring)...")
    all_cell_indices = np.arange(grn_adata.n_obs)  # scoped_adata IS the selected scope already
    fit_target_genes = restrict_targets_to if use_priority_target_genes else None
    network, network_stats = run_grn_inference(grn_adata, all_cell_indices, config.network, target_genes=fit_target_genes)

    runtime = time.time() - start
    summary: dict[str, Any] = {
        "gate_b_cell_scope": cell_scope_stats,
        "gate_b_gene_panel": gene_panel_stats,
        "gate_b_priority_target_genes": priority_gene_provenance,
        "gate_d_network": network_stats,
        "runtime_seconds_total": runtime,
        "scale_note": (
            "PILOT/REDUCED SCALE, not the originally-designed full 25,000-cell x "
            "~9,700-gene run -- see network.py's module docstring for why (arboreto/dask "
            "incompatibility, native scikit-learn GENIE3 reimplementation, and the resulting "
            "runtime constraint that motivated restricting targets to a curated gene panel)."
        ),
    }

    logger.info("GRN pipeline (Gates A-D) finished in %.1fs: %d edges, %d cells, %d target genes fit (%d TFs available)",
                runtime, network_stats["n_edges"], network_stats["n_cells"], network_stats["n_target_genes_fit"], network_stats["n_tfs"])

    return {"network": network, "summary": summary}


__all__ = ["run_grn_pipeline", "DEFAULT_INPUT_PATH"]
