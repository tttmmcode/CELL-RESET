"""
CELL-RESET v8.0
================

visualization.py -- Phase 4 trajectory figures. Same Agg/`_save`
convention as cellreset/annotation/visualization.py.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any
import logging

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

if TYPE_CHECKING:
    from anndata import AnnData

logger = logging.getLogger(__name__)


def _save(fig: "plt.Figure", output_path: Path) -> Path:
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_pseudotime_umap_like(malignant: "AnnData", output_path: Path) -> Path:
    """Diffusion-map DC1 vs DC2, colored by pseudotime (malignant subset has no separate UMAP -- reuses its own diffmap embedding for visualization)."""
    dc = malignant.obsm["X_diffmap"]
    pt = malignant.obs["dpt_pseudotime"].to_numpy()
    finite = np.isfinite(pt)

    fig, ax = plt.subplots(figsize=(6, 5))
    sc_plot = ax.scatter(dc[finite, 1], dc[finite, 2], c=pt[finite], cmap="viridis", s=3, alpha=0.6)
    ax.set_xlabel("DC1"); ax.set_ylabel("DC2")
    ax.set_title(f"Malignant-cell diffusion pseudotime (root: cluster {malignant.obs['dpt_pseudotime_root_cluster'].iloc[0]})")
    fig.colorbar(sc_plot, ax=ax, label="dpt_pseudotime")
    return _save(fig, output_path)


def plot_pseudotime_by_cluster(malignant: "AnnData", output_path: Path) -> Path:
    pt = malignant.obs["dpt_pseudotime"].replace([np.inf, -np.inf], np.nan)
    df = pd.DataFrame({"leiden": malignant.obs["leiden"].astype(str), "pseudotime": pt}).dropna()
    order = df.groupby("leiden")["pseudotime"].mean().sort_values().index.tolist()

    fig, ax = plt.subplots(figsize=(7, 4))
    data = [df.loc[df["leiden"] == cl, "pseudotime"].to_numpy() for cl in order]
    ax.boxplot(data, tick_labels=order, showfliers=False)
    ax.set_xlabel("Leiden cluster (malignant cells)"); ax.set_ylabel("dpt_pseudotime")
    ax.set_title("Pseudotime distribution by cluster")
    return _save(fig, output_path)


def plot_pseudotime_vs_resistance(malignant: "AnnData", output_path: Path) -> Path:
    pt = malignant.obs["dpt_pseudotime"].replace([np.inf, -np.inf], np.nan)
    df = pd.DataFrame({"pseudotime": pt, "resistance_score": malignant.obs["resistance_score"]}).dropna()

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(df["pseudotime"], df["resistance_score"], s=3, alpha=0.3, color="tab:red")
    if len(df) > 2:
        rho = df["pseudotime"].corr(df["resistance_score"], method="spearman")
        ax.set_title(f"Pseudotime vs resistance score (cell-level Spearman rho={rho:.2f} -- descriptive only, see pseudobulk stats for the replicate-respecting test)")
    ax.set_xlabel("dpt_pseudotime"); ax.set_ylabel("resistance_score")
    return _save(fig, output_path)


def plot_paga_connectivity_matrix(paga_stats: dict[str, Any], output_path: Path) -> Path:
    cluster_ids = paga_stats["cluster_ids"]
    n = len(cluster_ids)
    matrix = np.zeros((n, n))
    idx_of = {c: i for i, c in enumerate(cluster_ids)}
    for e in paga_stats["edges_by_connectivity_desc"]:
        i, j = idx_of[e["cluster_a"]], idx_of[e["cluster_b"]]
        matrix[i, j] = matrix[j, i] = e["connectivity"]

    fig, ax = plt.subplots(figsize=(6, 5))
    im = ax.imshow(matrix, cmap="magma")
    ax.set_xticks(range(n)); ax.set_xticklabels(cluster_ids)
    ax.set_yticks(range(n)); ax.set_yticklabels(cluster_ids)
    ax.set_title("PAGA connectivity between malignant Leiden clusters")
    fig.colorbar(im, ax=ax, label="connectivity")
    return _save(fig, output_path)


__all__ = [
    "plot_pseudotime_umap_like", "plot_pseudotime_by_cluster",
    "plot_pseudotime_vs_resistance", "plot_paga_connectivity_matrix",
]
