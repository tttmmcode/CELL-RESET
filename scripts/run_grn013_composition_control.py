"""
CELL-RESET v8.0
================

GRN-013: composition-matched cell-count control. See
results/reports/phase5_grn011_2026-10-12/grn013_methodology.md for the
full rationale, written and committed BEFORE this script was run.

Separates two effects GRN-011 varied simultaneously when excluding the
scope's single dominant sample: (1) which cells are in the data
(composition) and (2) how many cells are in the data (sample size,
-29%). This script holds composition representative and varies only
sample size, by drawing a random subsample of the SAME size (1,519 of
2,141 cells) as GRN-011's dominant-exclusion scope, then re-fitting the
identical tree-ensemble GRN.

Does NOT modify, re-run, or retroactively reinterpret REG-005's clause
5 (dominant-dataset-exclusion stability) for any candidate -- that
clause's result is already fixed and is a different manipulation from
this one. This script's result is interpretive context for the
limitations section, not a pass/fail input.

Resource note: this is a genuine model refit of the same cost profile
as GRN-008/GRN-011's prior refits (~2,100 cells, n_jobs=1, serial) --
the project's standing memory-check discipline applies before running.

Usage: python scripts/run_grn013_composition_control.py
"""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import anndata as ad

from cellreset.constants import RESULTS_DIR
from cellreset.grn.pipeline import DEFAULT_INPUT_PATH, _minimal_scoped_adata
from cellreset.grn.types import GRNConfig
from cellreset.grn.cell_scope import build_grn_cell_scope
from cellreset.grn.gene_panel import build_grn_input_matrix
from cellreset.grn.priority_targets import build_priority_target_genes
from cellreset.grn.network import run_grn_inference

RANDOM_SUBSAMPLE_SEED = 0  # fixed in grn013_methodology.md before this script ran -- not tuned
TARGET_N_CELLS = 1519  # matches GRN-011's dominant-exclusion scope size exactly, for a fair comparison

BASELINE_EDGES = RESULTS_DIR / "reports" / "grn" / "grn_network_edges_pruned_top20.csv"
OUT_DIR = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12"


def prune_top_k(network: pd.DataFrame, k: int = 20) -> pd.DataFrame:
    return (
        network.sort_values(["target", "importance"], ascending=[True, False])
        .groupby("target", group_keys=False)
        .head(k)
    )


def rank_table(pruned: pd.DataFrame) -> pd.DataFrame:
    summed = pruned.groupby("TF")["importance"].sum().rename("summed_importance").reset_index()
    summed = summed.sort_values("summed_importance", ascending=False).reset_index(drop=True)
    summed["rank"] = summed.index + 1
    return summed


def main() -> None:
    config = GRNConfig()
    config.cell_scope.target_n_cells = 2000  # identical override used by every other GRN analysis this project

    t0 = time.time()
    adata = ad.read_h5ad(DEFAULT_INPUT_PATH)
    cell_indices, cell_scope_stats = build_grn_cell_scope(adata, config.cell_scope)
    scoped_adata = _minimal_scoped_adata(adata, cell_indices)
    del adata

    restrict_targets_to, _ = build_priority_target_genes()
    grn_adata, gene_panel_stats = build_grn_input_matrix(
        scoped_adata, config=config.gene_panel, restrict_targets_to=restrict_targets_to,
    )
    n_full = grn_adata.n_obs
    print(f"[GRN-013] Full scope: {n_full} cells (matches every prior GRN analysis)")

    rng = np.random.default_rng(RANDOM_SUBSAMPLE_SEED)
    sub_idx = rng.choice(n_full, size=TARGET_N_CELLS, replace=False)
    sub_idx.sort()
    print(f"[GRN-013] Random subsample (seed={RANDOM_SUBSAMPLE_SEED}, no replacement): {len(sub_idx)} of {n_full} cells")

    network_config = config.network
    network_config.n_jobs = 1  # serial -- same resource-safety precedent as GRN-008/GRN-011's refits

    network, network_stats = run_grn_inference(grn_adata, sub_idx, network_config, target_genes=restrict_targets_to)
    runtime = time.time() - t0
    print(f"[GRN-013] Refit complete in {runtime:.1f}s: {len(network)} edges")

    pruned_control = prune_top_k(network, k=20)
    rank_control = rank_table(pruned_control)

    baseline_edges = pd.read_csv(BASELINE_EDGES)
    rank_baseline = rank_table(baseline_edges)

    merged = rank_baseline.merge(rank_control, on="TF", suffixes=("_baseline", "_control"), how="outer")
    common = merged.dropna(subset=["rank_baseline", "rank_control"])
    rho, pval = spearmanr(common["rank_baseline"], common["rank_control"])

    top30_baseline = set(rank_baseline.head(30)["TF"])
    top30_control = set(rank_control.head(30)["TF"])
    overlap = len(top30_baseline & top30_control)

    candidate_detail = {}
    for gene in sorted(top30_baseline):
        row = merged[merged["TF"] == gene]
        if row.empty:
            continue
        r = row.iloc[0]
        baseline_rank = r["rank_baseline"]
        control_rank = r["rank_control"]
        delta = (control_rank - baseline_rank) if pd.notna(control_rank) and pd.notna(baseline_rank) else None
        candidate_detail[gene] = {
            "baseline_rank": None if pd.isna(baseline_rank) else int(baseline_rank),
            "random_subsample_control_rank": None if pd.isna(control_rank) else int(control_rank),
            "delta": None if delta is None else int(delta),
            "material_change": None if delta is None else bool(abs(delta) > 5),
        }

    summary = {
        "method": "GRN-013: random cell-count-matched control (NOT a re-run of REG-005 clause 5, NOT retroactively changing it)",
        "random_subsample_seed": RANDOM_SUBSAMPLE_SEED,
        "n_cells_full_scope": int(n_full),
        "n_cells_random_subsample": int(len(sub_idx)),
        "n_cells_dominant_exclusion_scope_for_comparison": 1519,
        "runtime_seconds": runtime,
        "network_stats": network_stats,
        "top30_spearman_rho_vs_full_scope": float(rho),
        "top30_spearman_pvalue": float(pval),
        "top30_overlap_count": int(overlap),
        "top30_overlap_fraction": overlap / 30,
        "comparison_gate_b_cell_scope": cell_scope_stats,
        "candidate_detail": candidate_detail,
    }

    network.to_csv(OUT_DIR / "grn013_composition_control_edges.csv", index=False)
    with open(OUT_DIR / "grn013_composition_control_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)

    print(f"[GRN-013] vs. full-scope network: top-30 Spearman rho={rho:.3f}, overlap={overlap}/30")
    hes6 = candidate_detail.get("HES6")
    print(f"[GRN-013] HES6: {hes6}")
    print(json.dumps(summary, indent=2, default=str)[:2000])


if __name__ == "__main__":
    main()
