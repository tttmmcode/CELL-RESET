"""
CELL-RESET v8.0
================

visualization.py

Part 11 of the Phase 3 checklist: publication-quality figures. Mirrors
cellreset/preprocessing/visualization.py's conventions exactly (Agg
backend forced at import time, direct matplotlib rather than scanpy's
sc.pl.*(save=...) path magic, a shared `_save` helper at 150 dpi).

Figure set is deliberately scoped to what Part 11 asks for and what is
actually useful downstream -- not every conceivable coloring of UMAP.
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


# =============================================================================
# Part 2: PCA
# =============================================================================

def plot_pca_variance(pca_stats: dict[str, Any], output_path: Path) -> Path:
    """
    Scree plot (per-PC variance ratio) and cumulative variance explained,
    marking the elbow-detected optimal PC count and the PC count Phase 2
    actually used.
    """

    variance_ratio = np.asarray(pca_stats["variance_ratio"])
    cumulative = np.asarray(pca_stats["cumulative_variance_explained"])
    optimal = pca_stats["optimal_n_pcs_elbow"]
    used = pca_stats.get("n_pcs_used_by_phase2")
    pcs = np.arange(1, len(variance_ratio) + 1)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    axes[0].plot(pcs, variance_ratio, marker="o", markersize=3, color="steelblue")
    axes[0].axvline(optimal, color="crimson", linestyle="--", label=f"elbow (n={optimal})")
    if used:
        axes[0].axvline(used, color="gray", linestyle=":", label=f"Phase 2 used (n={used})")
    axes[0].set_xlabel("Principal component")
    axes[0].set_ylabel("Variance ratio")
    axes[0].set_title("Scree plot")
    axes[0].legend(fontsize=8)

    axes[1].plot(pcs, cumulative * 100, marker="o", markersize=3, color="seagreen")
    axes[1].axvline(optimal, color="crimson", linestyle="--")
    if used:
        axes[1].axvline(used, color="gray", linestyle=":")
    axes[1].set_xlabel("Principal component")
    axes[1].set_ylabel("Cumulative variance explained (%)")
    axes[1].set_title("Cumulative variance")

    fig.suptitle("Phase 3 PCA variance diagnostics")
    fig.tight_layout()
    return _save(fig, output_path)


# =============================================================================
# Part 4 / 11: UMAP
# =============================================================================

def plot_umap_categorical(
    adata: "AnnData",
    color_col: str,
    output_path: Path,
    title: str | None = None,
    max_legend_categories: int = 30,
) -> Path | None:
    """
    UMAP scatter colored by a categorical obs column (batch, source,
    cluster, subtype, cell type, resistance class, ...).
    """

    if "X_umap" not in adata.obsm or color_col not in adata.obs.columns:
        logger.warning("Cannot plot UMAP colored by '%s': missing X_umap or column.", color_col)
        return None

    coords = adata.obsm["X_umap"]
    labels = adata.obs[color_col].astype(str).to_numpy()
    categories = sorted(pd.unique(labels))
    cmap = plt.get_cmap("tab20" if len(categories) <= 20 else "gist_ncar", max(len(categories), 1))

    fig, ax = plt.subplots(figsize=(7, 6))
    for i, category in enumerate(categories):
        mask = labels == category
        ax.scatter(coords[mask, 0], coords[mask, 1], s=2, alpha=0.6, color=cmap(i), label=category)

    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title(title or f"UMAP colored by {color_col}")
    if len(categories) <= max_legend_categories:
        ax.legend(markerscale=5, fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left")

    fig.tight_layout()
    return _save(fig, output_path)


def plot_umap_continuous(
    adata: "AnnData",
    color_col: str,
    output_path: Path,
    title: str | None = None,
    cmap: str = "viridis",
) -> Path | None:
    """
    UMAP scatter colored by a continuous obs column (resistance score,
    marker expression, ...).
    """

    if "X_umap" not in adata.obsm or color_col not in adata.obs.columns:
        logger.warning("Cannot plot UMAP colored by '%s': missing X_umap or column.", color_col)
        return None

    coords = adata.obsm["X_umap"]
    values = adata.obs[color_col].to_numpy(dtype=float)

    fig, ax = plt.subplots(figsize=(7, 6))
    scatter = ax.scatter(coords[:, 0], coords[:, 1], s=2, alpha=0.7, c=values, cmap=cmap)
    fig.colorbar(scatter, ax=ax, label=color_col)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title(title or f"UMAP colored by {color_col}")

    fig.tight_layout()
    return _save(fig, output_path)


# =============================================================================
# Part 7 / 11: subtype composition
# =============================================================================

def plot_subtype_composition(adata: "AnnData", output_path: Path, groupby: str = "leiden") -> Path | None:
    """
    Stacked bar chart of SCLC subtype composition per cluster (malignant
    cells only).
    """

    if "sclc_subtype" not in adata.obs.columns or groupby not in adata.obs.columns:
        logger.warning("Cannot plot subtype composition: missing sclc_subtype or '%s'.", groupby)
        return None

    malignant = adata.obs[adata.obs["is_malignant"]]
    composition = pd.crosstab(malignant[groupby], malignant["sclc_subtype"], normalize="index")
    composition = composition.loc[sorted(composition.index, key=lambda x: int(x) if str(x).isdigit() else 0)]

    fig, ax = plt.subplots(figsize=(max(6, 0.5 * len(composition)), 5))
    composition.plot(kind="bar", stacked=True, ax=ax, colormap="tab20", width=0.85)
    ax.set_xlabel(groupby)
    ax.set_ylabel("Fraction of malignant cells")
    ax.set_title("SCLC subtype composition per cluster")
    ax.legend(fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left")

    fig.tight_layout()
    return _save(fig, output_path)


# =============================================================================
# Part 8 / 11: resistance
# =============================================================================

def plot_resistance_score_distribution(adata: "AnnData", output_path: Path) -> Path | None:
    """
    Resistance score distribution split by treatment class -- the
    marker-based score plotted against the real experimental treatment
    condition parsed from dataset_name.
    """

    if "resistance_score" not in adata.obs.columns or "treatment_class" not in adata.obs.columns:
        logger.warning("Cannot plot resistance score distribution: missing required columns.")
        return None

    malignant = adata.obs[adata.obs["is_malignant"]]
    groups = [g for _, g in malignant.groupby("treatment_class", observed=True)]
    labels = [str(k) for k, _ in malignant.groupby("treatment_class", observed=True)]

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.violinplot([g["resistance_score"].to_numpy() for g in groups], showmedians=True)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels(labels, rotation=20, ha="right", fontsize=8)
    ax.set_ylabel("Composite resistance score (z-units)")
    ax.set_title("Resistance score by treatment condition (malignant cells)")

    fig.tight_layout()
    return _save(fig, output_path)


def plot_paired_treatment_comparison(resistance_stats: dict[str, Any], output_path: Path) -> Path | None:
    """
    Paired bar chart: mean resistance score, treatment-naive vs.
    treated/resistant-derivative, for every cell line with both
    conditions available (resistance.py's paired_treated_vs_naive_comparisons).
    """

    comparisons = resistance_stats.get("paired_treated_vs_naive_comparisons", {})
    if not comparisons:
        logger.info("No paired treated-vs-naive comparisons available -- skipping plot.")
        return None

    labels = list(comparisons.keys())
    naive_vals = [comparisons[k]["naive_mean_resistance_score"] for k in labels]
    treated_vals = [comparisons[k]["treated_mean_resistance_score"] for k in labels]

    x = np.arange(len(labels))
    width = 0.35

    fig, ax = plt.subplots(figsize=(max(6, 1.2 * len(labels)), 5))
    ax.bar(x - width / 2, naive_vals, width, label="treatment-naive", color="steelblue")
    ax.bar(x + width / 2, treated_vals, width, label="treated / resistant-derivative", color="crimson")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=20, ha="right", fontsize=8)
    ax.set_ylabel("Mean resistance score (z-units)")
    ax.set_title("Paired within-cell-line resistance score: naive vs. treated")
    ax.axhline(0, color="black", linewidth=0.5)
    ax.legend(fontsize=8)

    fig.tight_layout()
    return _save(fig, output_path)


# =============================================================================
# Part 10 / 11: markers
# =============================================================================

def plot_marker_dotplot(
    adata: "AnnData",
    marker_stats: dict[str, Any],
    output_path: Path,
    n_genes_per_group: int = 3,
) -> Path | None:
    """
    Mean-expression x fraction-expressing dot plot of the top marker
    genes per group (built directly, not via sc.pl.dotplot, for
    consistent output-path handling).
    """

    marker_tables = marker_stats.get("marker_tables", {})
    groupby = marker_stats.get("groupby")
    if not marker_tables or groupby not in adata.obs.columns:
        logger.warning("Cannot plot marker dotplot: no marker tables or missing groupby column.")
        return None

    groups = sorted(marker_tables.keys(), key=lambda x: int(x) if x.isdigit() else 0)
    genes: list[str] = []
    for group in groups:
        for entry in marker_tables[group][:n_genes_per_group]:
            if entry["gene"] not in genes:
                genes.append(entry["gene"])

    if not genes:
        logger.info("No significant markers to plot for groupby='%s'.", groupby)
        return None

    X = adata[:, genes].X
    X = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
    group_labels = adata.obs[groupby].astype(str).to_numpy()

    mean_expr = np.zeros((len(groups), len(genes)))
    frac_expr = np.zeros((len(groups), len(genes)))
    for i, group in enumerate(groups):
        mask = group_labels == group
        mean_expr[i] = X[mask].mean(axis=0)
        frac_expr[i] = (X[mask] > 0).mean(axis=0)

    fig, ax = plt.subplots(figsize=(max(6, 0.4 * len(genes)), max(4, 0.35 * len(groups))))
    for i in range(len(groups)):
        for j in range(len(genes)):
            ax.scatter(
                j, i, s=frac_expr[i, j] * 300 + 5,
                c=[mean_expr[i, j]], cmap="Reds", vmin=0, vmax=mean_expr.max() or 1,
                edgecolors="black", linewidths=0.3,
            )

    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=90, fontsize=7)
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels(groups, fontsize=8)
    ax.set_xlabel("Marker gene")
    ax.set_ylabel(groupby)
    ax.set_title(f"Top {n_genes_per_group} markers per {groupby} (dot size = % expressing, color = mean expression)")

    fig.tight_layout()
    return _save(fig, output_path)


__all__ = [
    "plot_pca_variance",
    "plot_umap_categorical",
    "plot_umap_continuous",
    "plot_subtype_composition",
    "plot_resistance_score_distribution",
    "plot_paired_treatment_comparison",
    "plot_marker_dotplot",
]
