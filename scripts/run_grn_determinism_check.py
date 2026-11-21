"""
CELL-RESET v8.0
================

GRN-005 (DEF-007): confirms the actual-scale (2,141-cell) Gate D run is
DETERMINISTIC under an identical configuration -- same cell_scope seed
(0), same ExtraTreesRegressor random_state (0), same gene panel. This
is a different question from GRN-008's seed-stability check
(`run_grn_refit_stability_check.py`, which deliberately changes
network.random_state to 1): that script asks "does a DIFFERENT seed
give a similar answer" (robustness); this one asks "does the SAME
configuration give the SAME answer twice" (pure determinism), which
had previously only been confirmed at smoke-test scale
(20-gene/100-cell), not at the actual 2,141-cell/192-target-gene scale.

n_jobs=1 (serial), same reasoning and precedent as GRN-008's refit --
copied directly from that script's already-proven-successful pattern,
not re-derived. Output written to a distinctly-named path; the
original `grn_network_edges.csv` is never read for comparison during
the run and never modified.

Usage: python scripts/run_grn_determinism_check.py
"""

from __future__ import annotations

import json
import logging
import time

from cellreset.constants import RESULTS_DIR
from cellreset.grn.pipeline import run_grn_pipeline
from cellreset.grn.types import GRNConfig

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(asctime)s %(message)s")
logger = logging.getLogger("grn_determinism_check")


def main() -> None:
    config = GRNConfig()
    config.cell_scope.target_n_cells = 2000  # same correction as GRN-008's refit -- see that script's docstring
    config.network.random_state = 0  # IDENTICAL to the original Gate D run -- this is the point of this check
    config.network.n_jobs = 1  # serial -- same resource-safety precedent as GRN-008's refit

    t0 = time.time()
    logger.info(
        "Starting determinism check (network.random_state=0, n_jobs=1 serial, cell_scope.target_n_cells=%d, cell_scope.random_state=%d)...",
        config.cell_scope.target_n_cells, config.cell_scope.random_state,
    )
    result = run_grn_pipeline(config=config)
    runtime = time.time() - t0

    network = result["network"]
    out_dir = RESULTS_DIR / "reports" / "grn_determinism_check_2026-11-21"
    out_dir.mkdir(parents=True, exist_ok=True)

    network.to_csv(out_dir / "grn_network_edges_rerun_seed0.csv", index=False)
    with open(out_dir / "grn_determinism_check_pipeline_summary.json", "w", encoding="utf-8") as f:
        json.dump({**result["summary"], "wall_clock_runtime_seconds": runtime}, f, indent=2)

    logger.info("Determinism re-run complete in %.1fs: %d edges written to %s", runtime, len(network), out_dir)


if __name__ == "__main__":
    main()
