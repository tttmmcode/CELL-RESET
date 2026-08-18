"""
CELL-RESET v8.0
================

gene_panel.py

Parts D+E of the Phase 5 checklist: build the actual GRN input
expression matrix -- TF panel validated against real data, and TF
expression recovered from Phase 1 raw output where Phase 2's
integrated matrix doesn't have it, using the *existing*
marker_expression.py infrastructure (not a Phase 1/2 redesign).

Normalization discipline (explicit, not silent)
--------------------------------------------------
GRNBoost2 is a tree-based regression method (random forest / GBM
feature importance) -- it should not see Phase 2's scaled/zero
-centered/clipped `.X` (negative values and a hard clip at max_value
are an artifact of the PCA-input pipeline, not appropriate regression
input). Every gene in the GRN input matrix -- whether already in the
integrated matrix or recovered from Phase 1 raw -- is normalized the
SAME way: log1p(library-size-normalized), using `adata.obs["total_counts"]`
as the size factor (identical convention to
`marker_expression.load_marker_expression`, so genes from both sources
are on a genuinely comparable scale, not silently mixed at different
scales).

Two distinct provenance tags are kept on every gene:
  "integrated_raw_counts" -- gene already in Phase 2's 9,306-gene
      matrix; expression re-derived from `layers["counts"]` fresh
      (Phase 2's own `.X` is NOT used).
  "phase1_raw_recovered"  -- gene absent from Phase 2's integrated
      matrix; expression sourced from Phase 1's raw per-dataset output
      via `load_marker_expression`.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

if TYPE_CHECKING:
    from anndata import AnnData

from cellreset.annotation.marker_expression import load_marker_expression
from cellreset.constants import PROCESSED_DIR, SINGLE_CELL_SUBDIR
from cellreset.validation.tf_panel import load_tf_panel, run_tf_coverage_report

from .exceptions import GenePanelError
from .types import GenePanelConfig

logger = logging.getLogger(__name__)


def _fresh_log1p_normalize(adata: "AnnData", gene_names: list[str]) -> np.ndarray:
    """log1p(size-factor-normalized) directly from layers['counts'], NOT Phase 2's scaled .X."""

    if "counts" not in adata.layers:
        raise GenePanelError("adata.layers['counts'] not found -- cannot re-derive fresh normalization.")
    if "total_counts" not in adata.obs.columns:
        raise GenePanelError("adata.obs['total_counts'] not found.")

    gene_idx = adata.var_names.get_indexer(gene_names)
    if (gene_idx < 0).any():
        missing = [g for g, i in zip(gene_names, gene_idx) if i < 0]
        raise GenePanelError(f"Genes not found in adata.var_names: {missing[:10]}...")

    counts = adata.layers["counts"]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    block = np.asarray(counts[:, gene_idx].todense())

    total_counts = adata.obs["total_counts"].to_numpy().astype(np.float64)
    total_counts = np.where(total_counts <= 0, 1.0, total_counts)
    size_factor = (np.median(total_counts) / total_counts).astype(np.float32)

    normalized = block * size_factor[:, None]
    return np.log1p(normalized).astype(np.float32)


def build_grn_input_matrix(
    adata: "AnnData",
    single_cell_dir: Path = PROCESSED_DIR / SINGLE_CELL_SUBDIR,
    config: GenePanelConfig | None = None,
    restrict_targets_to: list[str] | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Builds the GRN input AnnData: X = log1p(size-factor-normalized)
    expression for [target genes] + [recovered TFs not already in the
    integrated matrix]. `adata.var["is_tf"]` and `adata.var["source"]`
    record provenance for every gene.

    `restrict_targets_to`, if given, restricts the non-TF target-gene
    side to this explicit, documented list (intersected with what's
    actually in the integrated matrix) -- e.g. a curated priority gene
    set for a reduced-scale pilot run (see priority_targets.py). ALL
    TF panel genes are still included regardless (a TF must remain
    available as a candidate regulator even if it isn't itself in the
    restricted target list). When None (default), every integrated
    gene is a target -- the full, unrestricted panel.
    """

    config = config or GenePanelConfig()

    tf_panel = load_tf_panel()
    tf_coverage = run_tf_coverage_report(list(adata.var_names), single_cell_dir)

    if restrict_targets_to is not None:
        restrict_set = set(restrict_targets_to) | set(tf_panel)  # TFs always kept as candidate targets too
        integrated_genes = [g for g in adata.var_names if g in restrict_set]
        logger.info("Target genes restricted to a curated set: %d/%d integrated genes kept.", len(integrated_genes), adata.n_vars)
    else:
        integrated_genes = list(adata.var_names)

    tfs_in_integrated = sorted(set(tf_panel) & set(integrated_genes))
    tfs_recoverable = [g for g in tf_panel if g not in set(integrated_genes)]

    logger.info(
        "Building GRN input matrix: %d target genes (integrated), %d TFs already integrated, "
        "attempting to recover up to %d more TFs from Phase 1 raw...",
        len(integrated_genes), len(tfs_in_integrated), len(tfs_recoverable),
    )

    # All integrated genes, freshly normalized from raw counts (not Phase 2's scaled .X).
    integrated_expr = _fresh_log1p_normalize(adata, integrated_genes)

    # Recovered TFs, sourced from Phase 1 raw via the EXISTING marker_expression.py infra.
    marker_adata, marker_stats = load_marker_expression(adata, marker_genes=tfs_recoverable, single_cell_dir=single_cell_dir)
    recovered_genes = list(marker_adata.var_names)  # only the ones that survived max_missing_fraction
    recovered_expr = np.asarray(marker_adata.X)

    all_genes = integrated_genes + recovered_genes
    if len(set(all_genes)) != len(all_genes):
        raise GenePanelError("Duplicate gene name between integrated and recovered sets -- unexpected, investigate.")

    X = np.hstack([integrated_expr, recovered_expr]).astype(np.float32)

    var = pd.DataFrame(index=all_genes)
    var["is_tf"] = [g in set(tf_panel) for g in all_genes]
    var["source"] = (["integrated_raw_counts"] * len(integrated_genes)) + (["phase1_raw_recovered"] * len(recovered_genes))

    grn_adata = ad.AnnData(X=X, obs=adata.obs[[]].copy(), var=var)

    stats: dict[str, Any] = {
        "n_target_genes_total": len(all_genes),
        "n_genes_from_integrated": len(integrated_genes),
        "n_genes_recovered_from_raw": len(recovered_genes),
        "n_tfs_total_in_final_matrix": int(var["is_tf"].sum()),
        "n_tfs_from_integrated": len(tfs_in_integrated),
        "n_tfs_recovered_from_raw": len(recovered_genes),
        "n_tfs_requested_but_dropped": len(tfs_recoverable) - len(recovered_genes),
        "tf_panel_size": len(tf_panel),
        "normalization": "log1p(median(total_counts)/total_counts-scaled raw counts) -- fresh from layers['counts'], NOT Phase 2's scaled/clipped .X",
        "recovery_stats": marker_stats,
    }

    logger.info(
        "GRN input matrix built: %d genes total (%d TFs: %d already-integrated + %d recovered), %d cells",
        stats["n_target_genes_total"], stats["n_tfs_total_in_final_matrix"],
        stats["n_tfs_from_integrated"], stats["n_tfs_recovered_from_raw"], grn_adata.n_obs,
    )

    return grn_adata, stats


__all__ = ["build_grn_input_matrix"]
