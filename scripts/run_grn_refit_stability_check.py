"""
CELL-RESET v8.0
================

Phase 3/5 (GRN-008) stability check: re-runs the full Gate A-D GRN
pipeline on the SAME cell scope and gene panel as the original run
(cell_scope seed unchanged at 0, same priority target-gene panel
derived from the same saved reports) but with a DIFFERENT
ExtraTreesRegressor random_state (1 instead of 0), to test whether the
network's structure and the resulting regulator ranking are an
artifact of one particular random forest fit or are stable under a
different seed.

This is a genuine re-fit, not a repeat of the same computation --
distinct from the top-K/percentile pruning-parameter sensitivity sweep
run separately (`run_grn_pruning_analysis.py`), which reprocesses the
SAME fitted network under different post-hoc edge-selection rules.

Output written to a distinctly-named path; the original
`grn_network_edges.csv` (seed=0) is never modified.

n_jobs=1 (serial), added 2026-10-11: the first two attempts at this
exact refit (2026-10-10 Phase 3 session) both failed with
`MemoryError` inside `ExtraTreesRegressor`'s tree-builder, at 1.2GB
and 3.1GB free respectively, using the then-hardcoded `n_jobs=-1`
(8-way process parallelism). joblib's loky backend spawns one OS
PROCESS per worker, each paying its own Python/numpy/sklearn import
overhead -- the leading hypothesis for the failures (see
`cellreset/grn/types.py::NetworkConfig.n_jobs`'s docstring). Serial
execution (`n_jobs=1`) was verified on synthetic data
(`tests/grn/test_network.py::test_run_smoke_test_with_serial_n_jobs_matches_parallel_result`)
to produce IDENTICAL fitted importances to the default parallel path
-- this is a pure execution-strategy change, not a change to the
scientific method, random seed, or any statistical parameter.

Usage: python scripts/run_grn_refit_stability_check.py
"""

from __future__ import annotations

import json
import logging
import time

from cellreset.constants import RESULTS_DIR
from cellreset.grn.pipeline import run_grn_pipeline
from cellreset.grn.types import GRNConfig

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(asctime)s %(message)s")
logger = logging.getLogger("grn_refit_stability")


def main() -> None:
    config = GRNConfig()
    # CORRECTED 2026-10-11: CellScopeConfig's own default (target_n_cells=25_000)
    # is NOT what the original Gate D run used -- grn_pipeline_summary.json
    # records gate_b_cell_scope.target_n_cells=2000 (giving 2,141 actual
    # cells) for the real run this refit is supposed to be comparable to.
    # This script previously omitted this override, meaning it (and,
    # it now appears, the two PRIOR Phase 3 MemoryError attempts as well)
    # were actually requesting the ~12x-larger, never-validated
    # ~25,000-cell scope, not the 2,141-cell pilot scope -- confounding
    # the seed-stability question with an unintended scope-size change,
    # and making the prior two failures' resource evidence describe a
    # bigger job than previously reported. Fixed here; see
    # defect_register.md's DEF-028 addendum for the correction.
    config.cell_scope.target_n_cells = 2000
    config.network.random_state = 1  # only the tree-ensemble seed changes; cell scope stays seed=0
    config.network.n_jobs = 1  # serial -- see module docstring for why, re: the two prior MemoryError failures

    t0 = time.time()
    logger.info(
        "Starting refit (network.random_state=1, n_jobs=1 serial, cell_scope.target_n_cells=%d, cell_scope.random_state=%d)...",
        config.cell_scope.target_n_cells, config.cell_scope.random_state,
    )
    result = run_grn_pipeline(config=config)
    runtime = time.time() - t0

    network = result["network"]
    out_dir = RESULTS_DIR / "reports" / "grn_refit_seed1_2026-10-11"
    out_dir.mkdir(parents=True, exist_ok=True)

    network.to_csv(out_dir / "grn_network_edges_seed1.csv", index=False)
    with open(out_dir / "grn_refit_pipeline_summary.json", "w", encoding="utf-8") as f:
        json.dump({**result["summary"], "wall_clock_runtime_seconds": runtime}, f, indent=2)

    logger.info("Refit complete in %.1fs: %d edges written to %s", runtime, len(network), out_dir)


if __name__ == "__main__":
    main()
