"""
CELL-RESET v8.0
================

Phase 5 (GRN-011), Section 3 Step 2: ONE bounded genuine refit of the
GRN pilot with the single most composition-dominant `dataset_name`
excluded from the cell scope -- not an exhaustive 24-way leave-one
-dataset-out sweep (estimated at ~17 hours of serial compute, judged
infeasible against this machine's documented volatile memory; see
`grn011_analysis_plan.md`, Section 3).

This answers one bounded question: is the pruned-network regulator
ranking driven by the single largest contributing sample
(`GSM4104147_SC39.LB17019.matrix`, 622/2141 = 29.1% of the GRN pilot
scope -- itself a property of the underlying cohort, not of this
project's sampling design: the same line is also the largest single
contributor, 34.1%, to the full 113,382-cell malignant pool)?

Mechanism: a GENUINE refit (removes cells, which changes what the
tree ensemble is fit on), not a post-hoc edge-table exclusion -- the
distinction this project has maintained throughout (GRN-007 vs
GRN-008). random_state=0 (same cell-scope seed, same network seed as
the original Phase 3 run) so the ONLY change is the removed dataset's
cells; n_jobs=1 (serial), per the fix verified in GRN-008.

Decision to attempt this run (recorded here, not only in the
completion report): two consecutive free-memory readings ~20s apart
read 2.47GB and 2.56GB immediately before launch -- below the single
historical success's best pre-launch reading (3.47GB) but in the same
general band as that session's other pre-launch readings (2.49-2.91GB),
and this job excludes 622 of 2,141 cells (a ~29% smaller fit), which
should reduce, not increase, peak memory need relative to the already
-successful 2,141-cell run.

Usage: python scripts/run_grn011_dominant_dataset_refit.py
"""

from __future__ import annotations

import json
import logging
import time

import anndata as ad
import numpy as np

from cellreset.constants import RESULTS_DIR
from cellreset.grn.cell_scope import build_grn_cell_scope
from cellreset.grn.pipeline import DEFAULT_INPUT_PATH
from cellreset.grn.priority_targets import build_priority_target_genes
from cellreset.grn.gene_panel import build_grn_input_matrix
from cellreset.grn.network import run_grn_inference
from cellreset.grn.types import CellScopeConfig, NetworkConfig

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(asctime)s %(message)s")
logger = logging.getLogger("grn011_dominant_dataset_refit")

OUT_DIR = RESULTS_DIR / "reports" / "phase5_grn011_2026-10-12"
DOMINANT_DATASET = "GSM4104147_SC39.LB17019.matrix"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    logger.info("Loading %s (single full load)...", DEFAULT_INPUT_PATH)
    adata = ad.read_h5ad(DEFAULT_INPUT_PATH)

    cell_indices, cell_scope_stats = build_grn_cell_scope(adata, CellScopeConfig(target_n_cells=2000))
    dataset_names = adata.obs.iloc[cell_indices]["dataset_name"].astype(str).to_numpy()
    keep_mask = dataset_names != DOMINANT_DATASET
    n_before = len(cell_indices)
    cell_indices = cell_indices[keep_mask]
    n_after = len(cell_indices)
    n_excluded = n_before - n_after
    logger.info("Excluded dataset %r: %d/%d cells removed, %d cells remain.", DOMINANT_DATASET, n_excluded, n_before, n_after)

    if n_excluded == 0:
        raise RuntimeError(f"Dominant dataset {DOMINANT_DATASET!r} contributed 0 cells -- composition result does not match this run.")

    import scipy.sparse as sp
    counts = adata.layers["counts"]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    counts_sub = counts[cell_indices].tocsr()
    cols = [c for c in ("dataset_name", "leiden", "treatment_class", "is_malignant", "total_counts") if c in adata.obs.columns]
    obs_sub = adata.obs.iloc[cell_indices][cols].copy()
    scoped_adata = ad.AnnData(X=counts_sub, obs=obs_sub, var=adata.var[[]].copy())
    scoped_adata.layers["counts"] = counts_sub
    del adata

    restrict_targets_to, priority_gene_provenance = build_priority_target_genes()
    grn_adata, gene_panel_stats = build_grn_input_matrix(scoped_adata, config=None, restrict_targets_to=restrict_targets_to)

    network_config = NetworkConfig(random_state=0, n_jobs=1)
    all_cell_indices = np.arange(grn_adata.n_obs)
    network, network_stats = run_grn_inference(grn_adata, all_cell_indices, network_config, target_genes=restrict_targets_to)

    runtime = time.time() - t0
    network.to_csv(OUT_DIR / "grn_network_edges_dominant_dataset_excluded.csv", index=False)

    summary = {
        "excluded_dataset": DOMINANT_DATASET,
        "n_cells_before_exclusion": n_before,
        "n_cells_excluded": n_excluded,
        "n_cells_after_exclusion": n_after,
        "cell_scope_stats": cell_scope_stats,
        "gate_b_gene_panel": gene_panel_stats,
        "gate_d_network": network_stats,
        "network_config": {"random_state": network_config.random_state, "n_jobs": network_config.n_jobs},
        "wall_clock_runtime_seconds": runtime,
    }
    with open(OUT_DIR / "grn011_dominant_dataset_refit_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)

    logger.info("Refit complete in %.1fs: %d edges written, %d cells (%d excluded).", runtime, len(network), n_after, n_excluded)


if __name__ == "__main__":
    main()
