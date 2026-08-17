"""
CELL-RESET v8.0
================

pipeline.py -- Phase 4 (trajectory) orchestrator.

Restricted to malignant cells (see subset.py). Root clusters are
chosen from real, stated criteria (not asserted as ground truth):
1. the largest malignant Leiden cluster with near-zero drug exposure
   (the literature-motivated "baseline NE state" candidate), and
2. the cluster with the lowest mean malignant-cell resistance score
   (an independent, score-based "most-sensitive" candidate).
Both are run; root-sensitivity is reported explicitly (pseudotime.py).

Tests whether PAGA topology supports a transition between the root(s)
and (a) the highest-resistance cluster and (b) Phase 3's (corrected)
top discovery-priority cluster -- these need not be the same cluster
(see the Phase 3 rigor audit: fixing a discovery.py bug changed which
cluster ranks #1).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional, Union
import logging
import time

import anndata as ad

from cellreset.constants import ANNOTATED_DIR, RESULTS_DIR

from .exceptions import TrajectoryError
from .types import TrajectoryConfig
from .subset import build_malignant_subset
from .paga import compute_paga, paga_supports_transition
from .pseudotime import compute_diffmap, compute_dpt_multi_root
from .trajectory_genes import compute_trajectory_associated_genes
from .reports import build_trajectory_report, save_trajectory_report
from . import visualization as viz

logger = logging.getLogger(__name__)

DEFAULT_INPUT_PATH = ANNOTATED_DIR / "annotated.h5ad"


def run_trajectory_pipeline(
    input_path: Union[str, Path] = DEFAULT_INPUT_PATH,
    reports_dir: Optional[Union[str, Path]] = None,
    figures_dir: Optional[Union[str, Path]] = None,
    config: Optional[TrajectoryConfig] = None,
) -> dict[str, Any]:
    start = time.time()
    config = config or TrajectoryConfig()
    input_path = Path(input_path)
    reports_dir = Path(reports_dir) if reports_dir is not None else RESULTS_DIR / "reports" / "trajectory"
    figures_dir = Path(figures_dir) if figures_dir is not None else RESULTS_DIR / "figures" / "trajectory"
    reports_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        raise TrajectoryError(f"Phase 3 annotated output not found: {input_path} (run annotate.py first).")

    logger.info("Loading Phase 3 annotated output: %s", input_path)
    try:
        adata = ad.read_h5ad(input_path)
    except Exception as exc:
        raise TrajectoryError(f"Failed to read {input_path}: {exc}") from exc

    # --- Determine root candidates + focal/priority clusters from real, stated criteria ---
    from cellreset.annotation.discovery import synthesize_biological_findings
    discovery = synthesize_biological_findings(adata)
    top_priority_cluster = discovery["priority_ranking"][0]

    malignant_obs = adata.obs[adata.obs["is_malignant"]]
    resistance_focal_cluster = str(malignant_obs.groupby("leiden", observed=True)["resistance_score"].mean().idxmax())
    lowest_resistance_cluster = str(malignant_obs.groupby("leiden", observed=True)["resistance_score"].mean().idxmin())
    drug_exposure_by_cluster = malignant_obs.groupby("leiden", observed=True).apply(
        lambda g: g["treatment_class"].isin(["drug_exposed", "resistant_derivative"]).mean(), include_groups=False,
    )
    size_by_cluster = malignant_obs.groupby("leiden", observed=True).size()
    naive_baseline_candidates = size_by_cluster[drug_exposure_by_cluster < drug_exposure_by_cluster.median()]
    largest_naive_root = str(naive_baseline_candidates.idxmax()) if len(naive_baseline_candidates) else str(size_by_cluster.idxmax())

    root_a, root_b = largest_naive_root, lowest_resistance_cluster
    candidate_roots = (root_a, root_b) if root_a != root_b else (root_a,)
    config.pseudotime.candidate_root_clusters = candidate_roots

    logger.info(
        "Root candidates: %s (largest low-drug-exposure cluster) / %s (lowest malignant resistance score). "
        "Resistance-focal cluster: %s. Discovery-priority cluster: %s.",
        root_a, root_b, resistance_focal_cluster, top_priority_cluster,
    )

    logger.info("Building malignant-cell subset + rebuilding neighbor graph...")
    malignant, subset_stats = build_malignant_subset(adata, config.neighbors_rebuild)

    logger.info("Computing diffusion map...")
    malignant = compute_diffmap(malignant, config.diffmap)

    logger.info("Computing PAGA...")
    malignant, paga_stats = compute_paga(malignant, config.paga)

    logger.info("Computing diffusion pseudotime (multi-root)...")
    malignant, pseudotime_stats = compute_dpt_multi_root(malignant, config.pseudotime)

    transition_checks = {
        f"{root}_vs_resistance_focal_cluster_{resistance_focal_cluster}": paga_supports_transition(paga_stats, root, resistance_focal_cluster)
        for root in candidate_roots
    }
    transition_checks.update({
        f"{root}_vs_discovery_priority_cluster_{top_priority_cluster}": paga_supports_transition(paga_stats, root, top_priority_cluster)
        for root in candidate_roots
    })
    if top_priority_cluster != resistance_focal_cluster:
        transition_checks[f"resistance_focal_{resistance_focal_cluster}_vs_discovery_priority_{top_priority_cluster}"] = \
            paga_supports_transition(paga_stats, resistance_focal_cluster, top_priority_cluster)

    logger.info("Computing trajectory-associated genes (pseudobulk-level)...")
    try:
        trajectory_genes_stats = compute_trajectory_associated_genes(adata, malignant, config.trajectory_genes)
    except TrajectoryError as exc:
        logger.warning("Trajectory-associated gene analysis skipped: %s", exc)
        trajectory_genes_stats = {"skipped": True, "reason": str(exc)}

    logger.info("Saving figures...")
    viz.plot_pseudotime_umap_like(malignant, figures_dir / "pseudotime_diffmap.png")
    viz.plot_pseudotime_by_cluster(malignant, figures_dir / "pseudotime_by_cluster.png")
    viz.plot_pseudotime_vs_resistance(malignant, figures_dir / "pseudotime_vs_resistance.png")
    viz.plot_paga_connectivity_matrix(paga_stats, figures_dir / "paga_connectivity.png")

    runtime = time.time() - start
    report = build_trajectory_report(
        subset_stats=subset_stats, paga_stats=paga_stats, pseudotime_stats=pseudotime_stats,
        transition_checks=transition_checks, trajectory_genes_stats=trajectory_genes_stats, runtime_seconds=runtime,
    )
    report["root_selection_criteria"] = {
        "root_a_largest_low_drug_exposure_cluster": root_a,
        "root_b_lowest_malignant_resistance_cluster": root_b,
        "resistance_focal_cluster": resistance_focal_cluster,
        "discovery_priority_cluster": top_priority_cluster,
    }

    report_path = reports_dir / "trajectory_report.json"
    save_trajectory_report(report, report_path)
    report["report_path"] = str(report_path)

    logger.info("Phase 4 trajectory pipeline finished in %.1fs -> %s", runtime, report_path)

    return report


__all__ = ["run_trajectory_pipeline", "DEFAULT_INPUT_PATH"]
