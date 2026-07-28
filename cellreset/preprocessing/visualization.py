"""
CELL-RESET v8.0
================

visualization.py

Publication-quality QC/HVG/normalization/batch-correction figures.

Plots are built directly with matplotlib (rather than relying on
scanpy's sc.pl.*(save=...) file-naming conventions) so callers get full,
predictable control over output paths. The Agg backend is forced at
import time so this module never requires a display -- safe to call
from a headless pipeline run.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING
import logging

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

if TYPE_CHECKING:
    from anndata import AnnData

logger = logging.getLogger(__name__)


def _save(fig: "plt.Figure", output_path: Path) -> Path:
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_qc_metrics(adata: "AnnData", output_path: Path, dataset_name: str = "") -> Path:
    """
    Violin plots of the four core per-cell QC metrics.
    """

    metrics = [
        ("n_genes_by_counts", "Genes per cell"),
        ("total_counts", "UMI counts per cell"),
        ("pct_counts_mt", "% mitochondrial counts"),
        ("complexity", "Complexity (log genes / log counts)"),
    ]

    fig, axes = plt.subplots(1, len(metrics), figsize=(4 * len(metrics), 4))

    for ax, (column, title) in zip(axes, metrics):
        values = adata.obs[column].to_numpy(dtype=float)
        if values.size > 0:
            ax.violinplot(values, showmedians=True)
        ax.set_title(title, fontsize=10)
        ax.set_xticks([])

    fig.suptitle(f"QC metrics: {dataset_name}" if dataset_name else "QC metrics")
    fig.tight_layout()

    return _save(fig, output_path)


def plot_hvg(adata: "AnnData", output_path: Path) -> Path | None:
    """
    Mean expression vs. normalized dispersion, highlighting selected HVGs.
    Returns None (and logs) if the expected HVG columns aren't present.
    """

    required = {"means", "dispersions_norm", "highly_variable"}
    if not required.issubset(adata.var.columns):
        logger.info("Skipping HVG plot: missing columns %s", required - set(adata.var.columns))
        return None

    means = adata.var["means"].to_numpy()
    dispersions = adata.var["dispersions_norm"].to_numpy()
    hvg = adata.var["highly_variable"].to_numpy()

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(means[~hvg], dispersions[~hvg], s=4, alpha=0.4, color="lightgray", label="not HVG")
    ax.scatter(means[hvg], dispersions[hvg], s=4, alpha=0.7, color="crimson", label="HVG")
    ax.set_xscale("log")
    ax.set_xlabel("Mean expression")
    ax.set_ylabel("Normalized dispersion")
    ax.set_title(f"Highly variable genes ({int(hvg.sum())}/{len(hvg)})")
    ax.legend(markerscale=3, fontsize=8)
    fig.tight_layout()

    return _save(fig, output_path)


def plot_normalization_effect(counts_before: np.ndarray, counts_after: np.ndarray, output_path: Path) -> Path:
    """
    Per-cell total-count distribution before vs. after normalization.
    """

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    axes[0].hist(np.log1p(counts_before), bins=50, color="steelblue")
    axes[0].set_title("Before normalization\n(log1p total counts)")

    axes[1].hist(counts_after, bins=50, color="seagreen")
    axes[1].set_title("After normalize_total + log1p")

    fig.tight_layout()

    return _save(fig, output_path)


def plot_batch_correction(
    embedding_before: np.ndarray,
    embedding_after: np.ndarray,
    batch_labels: np.ndarray,
    output_path: Path,
) -> Path:
    """
    First-two-PCs scatter, colored by batch, before vs. after correction.
    """

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    categories = np.unique(batch_labels)
    cmap = plt.get_cmap("tab20", max(len(categories), 1))

    for panel_ax, embedding, title in (
        (axes[0], embedding_before, "Before Harmony"),
        (axes[1], embedding_after, "After Harmony"),
    ):
        for i, category in enumerate(categories):
            mask = batch_labels == category
            panel_ax.scatter(
                embedding[mask, 0],
                embedding[mask, 1],
                s=3,
                alpha=0.6,
                color=cmap(i),
                label=str(category) if panel_ax is axes[0] else None,
            )
        panel_ax.set_title(title)
        panel_ax.set_xlabel("PC1")
        panel_ax.set_ylabel("PC2")

    if len(categories) <= 20:
        axes[0].legend(markerscale=3, fontsize=6, bbox_to_anchor=(-0.15, 1), loc="upper right")

    fig.tight_layout()

    return _save(fig, output_path)


__all__ = [
    "plot_qc_metrics",
    "plot_hvg",
    "plot_normalization_effect",
    "plot_batch_correction",
]
