"""
CELL-RESET v8.0
================

Phase 3 stability check: re-runs the full Gate A-D GRN pipeline on the
SAME cell scope and gene panel as the original run (cell_scope seed
unchanged at 0, same priority target-gene panel derived from the same
saved reports) but with a DIFFERENT ExtraTreesRegressor random_state
(1 instead of 0), to test whether the network's structure and the
resulting regulator ranking are an artifact of one particular random
forest fit or are stable under a different seed.

This is a genuine re-fit, not a repeat of the same computation --
distinct from the top-K/percentile pruning-parameter sensitivity sweep
run separately (`run_grn_pruning_analysis.py`), which reprocesses the
SAME fitted network under different post-hoc edge-selection rules.

Output written to a distinctly-named path; the original
`grn_network_edges.csv` (seed=0) is never modified.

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
    config.network.random_state = 1  # only the tree-ensemble seed changes; cell scope stays seed=0

    t0 = time.time()
    logger.info("Starting refit (network.random_state=1, cell_scope.random_state=%d)...", config.cell_scope.random_state)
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
