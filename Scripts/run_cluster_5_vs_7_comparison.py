"""
CELL-RESET v8.0
================

One-off runner (not a new pipeline stage) for the targeted Cluster 5 vs
Cluster 7 comparison requested by the Phase 3/4 rigor follow-up. Reads
the real annotated.h5ad, runs cellreset.validation.cluster_comparison,
and writes results/reports/cluster_comparison/cluster5_vs_cluster7.json.

Usage: python scripts/run_cluster_5_vs_7_comparison.py
"""

from __future__ import annotations

import json
import logging
import time

import anndata as ad

from cellreset.constants import ANNOTATED_DIR, RESULTS_DIR
from cellreset.validation.cluster_comparison import compare_two_clusters, leave_one_sample_out_sensitivity
from cellreset.ingestion.save import save_json

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger("cluster_5_vs_7")


def main() -> None:
    start = time.time()
    input_path = ANNOTATED_DIR / "annotated.h5ad"
    logger.info("Loading %s", input_path)
    adata = ad.read_h5ad(input_path)

    logger.info("Running targeted comparison: cluster 5 vs cluster 7...")
    comparison = compare_two_clusters(adata, "5", "7")

    logger.info("Running leave-one-sample-out sensitivity for cluster 5...")
    loo_5 = leave_one_sample_out_sensitivity(adata, "5")

    logger.info("Running leave-one-sample-out sensitivity for cluster 7...")
    loo_7 = leave_one_sample_out_sensitivity(adata, "7")

    # Pull already-computed Phase 4 topology/pseudotime evidence (no recompute).
    trajectory_report_path = RESULTS_DIR / "reports" / "trajectory" / "trajectory_report.json"
    trajectory_evidence = {}
    if trajectory_report_path.exists():
        trajectory_report = json.loads(trajectory_report_path.read_text(encoding="utf-8"))
        transition = trajectory_report.get("part_proposed_transition_checks", {})
        direct_edge = next((v for k, v in transition.items() if {"5", "7"} <= {v.get("cluster_a"), v.get("cluster_b")}), None)
        pt_by_root = {
            root: stats.get("mean_pseudotime_by_cluster", {})
            for root, stats in trajectory_report.get("part_pseudotime", {}).get("per_root", {}).items()
        }
        trajectory_evidence = {
            "paga_connectivity_5_vs_7": {"value": direct_edge, "evidence": "COMPUTED (already-run Phase 4 PAGA, not recomputed)"},
            "mean_pseudotime_by_cluster_per_root": {"value": pt_by_root, "evidence": "COMPUTED (already-run Phase 4 DPT, not recomputed)"},
        }
    else:
        logger.warning("No trajectory_report.json found -- topology evidence omitted.")

    report = {
        "comparison": comparison,
        "leave_one_sample_out": {"cluster_5": loo_5, "cluster_7": loo_7},
        "trajectory_evidence_cross_reference": trajectory_evidence,
        "runtime_seconds": time.time() - start,
    }

    output_dir = RESULTS_DIR / "reports" / "cluster_comparison"
    output_path = output_dir / "cluster5_vs_cluster7.json"
    save_json(report, output_path)
    logger.info("Done in %.1fs -> %s", report["runtime_seconds"], output_path)


if __name__ == "__main__":
    main()
