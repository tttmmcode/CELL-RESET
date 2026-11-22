"""
CELL-RESET v8.0
================

GRN-012 / REG-007: an INDEPENDENT, orthogonal cross-check of the
tree-ensemble (GENIE3-equivalent) regulatory network, using a
deliberately different and much simpler statistical method --
Spearman rank correlation -- on the IDENTICAL cell scope and gene
panel as the original Gate D run (same `CellScopeConfig.target_n_cells
= 2000` override, same `random_state=0`, same priority target-gene
panel). This is NOT a re-run of the tree-ensemble method with
different settings, and it does NOT touch, re-run, or weaken REG-005's
already-fixed decision rule or its 0/30 result -- it is a second,
independent line of evidence for the SAME top-30 candidates, asking a
different question: "do these TFs also show a strong simple monotonic
association with their targets, not just a strong tree-ensemble
importance score?"

Tree-ensemble importance and rank correlation are **not** measuring
the same thing: a tree ensemble can detect nonlinear and combinatorial
relationships invisible to a pairwise correlation, so finding a weaker
correlation-based signal for some gene does not contradict its
tree-based importance -- but convergence (a candidate ranking highly
under BOTH methods) is real, independent, additional evidence that
candidate is not an artifact of one specific modeling choice.

Why Spearman, not Pearson: gene expression after log1p normalization
is still long-tailed/zero-inflated; Spearman (rank-based) is the
standard, more robust choice for single-cell expression correlation
and does not assume linearity -- it answers a genuinely different
question than the tree ensemble's feature-importance score, which is
the point of using it as a cross-check.

Usage: python scripts/run_grn_correlation_crosscheck.py
"""

from __future__ import annotations

import json
import logging
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from scipy.stats import rankdata

from cellreset.constants import RESULTS_DIR
from cellreset.grn.pipeline import DEFAULT_INPUT_PATH, _minimal_scoped_adata
from cellreset.grn.types import GRNConfig
from cellreset.grn.cell_scope import build_grn_cell_scope
from cellreset.grn.gene_panel import build_grn_input_matrix
from cellreset.grn.priority_targets import build_priority_target_genes

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(asctime)s %(message)s")
logger = logging.getLogger("grn_correlation_crosscheck")


def main() -> None:
    config = GRNConfig()
    config.cell_scope.target_n_cells = 2000  # IDENTICAL override to the original Gate D run and GRN-005's determinism check

    t0 = time.time()
    logger.info("[Gate A] Loading %s", DEFAULT_INPUT_PATH)
    adata = ad.read_h5ad(DEFAULT_INPUT_PATH)

    logger.info("[Gate B] Building IDENTICAL stratified cell scope (target_n_cells=2000, random_state=%d)...", config.cell_scope.random_state)
    cell_indices, cell_scope_stats = build_grn_cell_scope(adata, config.cell_scope)
    scoped_adata = _minimal_scoped_adata(adata, cell_indices)
    del adata

    logger.info("[Gate B] Building IDENTICAL priority target-gene panel...")
    restrict_targets_to, priority_gene_provenance = build_priority_target_genes()

    logger.info("[Gate B] Building IDENTICAL GRN input matrix (TF panel + Phase 1 raw recovery)...")
    grn_adata, gene_panel_stats = build_grn_input_matrix(
        scoped_adata, config=config.gene_panel, restrict_targets_to=restrict_targets_to,
    )

    tf_mask = grn_adata.var["is_tf"].to_numpy()
    tf_names = grn_adata.var_names[tf_mask].tolist()
    target_names = [g for g in restrict_targets_to if g in set(grn_adata.var_names)]
    logger.info("Scope confirmed: %d cells, %d TFs, %d target genes (matches Gate D's input exactly)", grn_adata.n_obs, len(tf_names), len(target_names))

    X = np.asarray(grn_adata.X)  # cells x genes, same fresh log1p(size-factor) normalization as the tree-ensemble run
    gene_index = {g: i for i, g in enumerate(grn_adata.var_names)}

    logger.info("[Gate D-alt] Rank-transforming expression and computing Spearman correlations (vectorized, no model fitting)...")
    # Spearman = Pearson on rank-transformed columns -- rank once, then one matrix multiply for all TF x target pairs.
    ranks = np.apply_along_axis(rankdata, 0, X)
    ranks_centered = ranks - ranks.mean(axis=0, keepdims=True)
    stds = ranks_centered.std(axis=0, ddof=0)
    stds[stds == 0] = np.nan  # a zero-variance gene (constant across all selected cells) cannot be correlated; flagged, not silently zeroed

    tf_idx = [gene_index[g] for g in tf_names]
    target_idx = [gene_index[g] for g in target_names]
    n_cells = X.shape[0]

    tf_block = ranks_centered[:, tf_idx]
    target_block = ranks_centered[:, target_idx]
    cov = (tf_block.T @ target_block) / n_cells  # n_tfs x n_targets
    corr = cov / (stds[tf_idx][:, None] * stds[target_idx][None, :])

    rows = []
    for ti, tf in enumerate(tf_names):
        for gi, target in enumerate(target_names):
            if tf == target:
                continue  # self-regulation excluded, matching the tree-ensemble network's own convention
            c = corr[ti, gi]
            if np.isnan(c):
                continue
            rows.append((tf, target, c, abs(c)))

    edges = pd.DataFrame(rows, columns=["TF", "target", "spearman_r", "abs_spearman_r"])
    edges = edges.sort_values("abs_spearman_r", ascending=False).reset_index(drop=True)

    # Alternative TF-level ranking: summed |rho| across all targets it was tested against (same aggregation logic as the tree-ensemble's summed_importance ranking).
    tf_summary = (
        edges.groupby("TF")["abs_spearman_r"]
        .sum()
        .rename("summed_abs_spearman_r")
        .reset_index()
        .sort_values("summed_abs_spearman_r", ascending=False)
        .reset_index(drop=True)
    )
    tf_summary["correlation_rank"] = tf_summary.index + 1

    runtime = time.time() - t0
    out_dir = RESULTS_DIR / "reports" / "grn012_correlation_crosscheck_2026-11-22"
    out_dir.mkdir(parents=True, exist_ok=True)

    edges.to_csv(out_dir / "grn012_correlation_edges.csv", index=False)
    tf_summary.to_csv(out_dir / "grn012_correlation_tf_ranking.csv", index=False)

    summary = {
        "method": "Spearman rank correlation (orthogonal cross-check of the GENIE3-equivalent tree-ensemble network, NOT a replacement for it)",
        "gate_b_cell_scope": cell_scope_stats,
        "n_cells": int(grn_adata.n_obs),
        "n_tfs": len(tf_names),
        "n_target_genes": len(target_names),
        "n_edges_computed": int(len(edges)),
        "n_tfs_with_zero_variance_excluded": int(len(tf_names) - edges["TF"].nunique()) if len(tf_names) > edges["TF"].nunique() else 0,
        "runtime_seconds": runtime,
        "note": (
            "Does not modify, re-run, or supersede REG-004/REG-005's tree-ensemble-based "
            "decision-rule result (0/30 pass). This is a second, independent ranking for "
            "the composite-evidence scoring step (REG-007), not a new Phase 6 gate input."
        ),
    }
    with open(out_dir / "grn012_correlation_crosscheck_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    logger.info("Correlation cross-check complete in %.1fs: %d edges, %d TFs ranked, written to %s", runtime, len(edges), len(tf_summary), out_dir)


if __name__ == "__main__":
    main()
