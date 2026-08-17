"""
CELL-RESET v8.0
================

pseudotime.py

Diffusion map + diffusion pseudotime (DPT, Haghverdi et al. 2016
Nature Methods), with an explicit multi-root robustness check.

============================================================================
PSEUDOTIME IS NOT BIOLOGICAL TIME.
============================================================================
DPT orders cells along the data's diffusion geometry, anchored at one
user-chosen "root" cell. It encodes a *computational* ordering
consistent with the data's manifold structure -- it does NOT prove
which end of that ordering is chronologically earlier, does NOT prove
cause-and-effect, and does NOT prove the cohort's real cells actually
transitioned along this path (this is cross-sectional data: no cell was
observed twice). Any "root" choice is a modeling assumption that must
be stated as such, not reported as a discovered fact. This module
reports pseudotime under >=2 candidate roots specifically so that
root-dependence is visible rather than hidden behind a single number.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import PseudotimeError
from .types import DiffmapConfig, PseudotimeConfig

logger = logging.getLogger(__name__)


def compute_diffmap(malignant: "AnnData", config: DiffmapConfig | None = None) -> "AnnData":
    config = config or DiffmapConfig()
    if "connectivities" not in malignant.obsp:
        raise PseudotimeError("Neighbor graph not found -- build it first (subset.build_malignant_subset).")
    try:
        sc.tl.diffmap(malignant, n_comps=config.n_comps, random_state=config.random_state)
    except Exception as exc:
        raise PseudotimeError(f"sc.tl.diffmap failed: {exc}") from exc
    return malignant


def _root_cell_index(malignant: "AnnData", root_cluster: str, cluster_key: str = "leiden") -> int:
    """
    Picks the cell in `root_cluster` closest (in X_pca_harmony space) to
    that cluster's centroid -- a deterministic, "typical cell" choice,
    not an arbitrary/random one.
    """

    mask = malignant.obs[cluster_key].astype(str) == str(root_cluster)
    idx = np.flatnonzero(mask.to_numpy())
    if idx.size == 0:
        raise PseudotimeError(f"Root cluster '{root_cluster}' has no cells in the malignant subset.")

    rep = malignant.obsm["X_pca_harmony"][idx]
    centroid = rep.mean(axis=0)
    distances = np.linalg.norm(rep - centroid, axis=1)
    return int(idx[np.argmin(distances)])


def compute_dpt_multi_root(
    malignant: "AnnData",
    config: PseudotimeConfig,
    cluster_key: str = "leiden",
) -> tuple["AnnData", dict[str, Any]]:
    """
    Runs DPT once per `config.candidate_root_clusters`, keeps the first
    root's pseudotime as `malignant.obs["dpt_pseudotime"]` (the
    "primary" reported pseudotime), and reports root-sensitivity
    statistics for all candidates.
    """

    if "X_diffmap" not in malignant.obsm:
        raise PseudotimeError("X_diffmap not found -- run compute_diffmap first.")
    if not config.candidate_root_clusters:
        raise PseudotimeError("No candidate_root_clusters configured.")

    per_root_pseudotime: dict[str, np.ndarray] = {}
    per_root_stats: dict[str, Any] = {}

    for root_cluster in config.candidate_root_clusters:
        root_idx = _root_cell_index(malignant, root_cluster, cluster_key)
        malignant.uns["iroot"] = root_idx
        try:
            sc.tl.dpt(malignant, n_dcs=config.n_dcs)
        except Exception as exc:
            raise PseudotimeError(f"sc.tl.dpt failed for root cluster '{root_cluster}': {exc}") from exc

        pt = malignant.obs["dpt_pseudotime"].to_numpy().copy()
        n_unreachable = int(np.isinf(pt).sum())
        per_root_pseudotime[root_cluster] = pt

        by_cluster_mean = (
            pd.Series(pt, index=malignant.obs_names)
            .replace([np.inf, -np.inf], np.nan)
            .groupby(malignant.obs[cluster_key].astype(str).to_numpy())
            .mean()
        )
        per_root_stats[root_cluster] = {
            "root_cell_index": root_idx,
            "n_unreachable_cells": n_unreachable,
            "unreachable_fraction": n_unreachable / malignant.n_obs,
            "mean_pseudotime_by_cluster": {str(k): (float(v) if not np.isnan(v) else None) for k, v in by_cluster_mean.items()},
        }
        logger.info(
            "DPT root=cluster %s (cell idx %d): %d/%d cells unreachable (%.1f%%)",
            root_cluster, root_idx, n_unreachable, malignant.n_obs, per_root_stats[root_cluster]["unreachable_fraction"] * 100,
        )

    primary_root = config.candidate_root_clusters[0]
    malignant.obs["dpt_pseudotime"] = per_root_pseudotime[primary_root]
    malignant.obs["dpt_pseudotime_root_cluster"] = primary_root

    # Root-sensitivity: pairwise Spearman correlation between every pair
    # of candidate roots' pseudotime vectors (finite values only).
    root_pairs = []
    roots = list(config.candidate_root_clusters)
    for i in range(len(roots)):
        for j in range(i + 1, len(roots)):
            a, b = per_root_pseudotime[roots[i]], per_root_pseudotime[roots[j]]
            finite = np.isfinite(a) & np.isfinite(b)
            if finite.sum() < 10:
                continue
            rho = float(spearmanr(a[finite], b[finite]).correlation)
            root_pairs.append({"root_a": roots[i], "root_b": roots[j], "spearman_rho": rho, "n_cells_compared": int(finite.sum())})

    stats: dict[str, Any] = {
        "primary_root_cluster": primary_root,
        "candidate_root_clusters": list(roots),
        "per_root": per_root_stats,
        "root_sensitivity_pairwise_spearman": root_pairs,
        "caveat": (
            "Pseudotime is a computational ordering along diffusion geometry, anchored at a "
            "chosen root cell -- it is NOT biological/chronological time, and does not by "
            "itself establish which direction along the trajectory is temporally earlier. "
            "See this module's docstring."
        ),
    }

    return malignant, stats


__all__ = ["compute_diffmap", "compute_dpt_multi_root"]
