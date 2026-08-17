"""
CELL-RESET v8.0
================

trajectory_genes.py

Pseudotime-associated gene analysis, done at PSEUDOBULK (sample)
resolution -- not per-cell correlation. Per-cell pseudotime-expression
correlation across thousands of cells from a handful of samples has
exactly the same pseudoreplication problem cellreset.validation.pseudobulk
exists to fix (Squair et al. 2021): trivial correlations become
"significant" when N = cells rather than N = samples.

Method: malignant cells with finite pseudotime are binned into
`n_pseudotime_bins` quantile bins; raw counts are summed per
(dataset_name, pseudotime_bin) pseudo-sample (reusing
cellreset.validation.pseudobulk.build_pseudobulk); each gene's
library-size-normalized pseudobulk expression is Spearman-correlated
against that pseudo-sample's mean pseudotime, across pseudo-samples
(the unit of replication), then BH-FDR-corrected across genes.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
import scipy.sparse as sp
import anndata as ad

if TYPE_CHECKING:
    from anndata import AnnData

from cellreset.validation.pseudobulk import build_pseudobulk
from cellreset.validation.types import PseudobulkConfig

from .exceptions import TrajectoryGeneError
from .types import TrajectoryGeneConfig

logger = logging.getLogger(__name__)


def _minimal_malignant_adata_with_pseudotime(
    adata_full: "AnnData", malignant_traj: "AnnData",
) -> "AnnData":
    """Builds a counts-bearing AnnData for exactly the malignant cells with finite pseudotime, carrying dataset_name + pseudotime_bin."""

    pt = malignant_traj.obs["dpt_pseudotime"].to_numpy()
    finite = np.isfinite(pt)
    cell_names = malignant_traj.obs_names[finite]

    full_idx = adata_full.obs_names.get_indexer(cell_names)
    if (full_idx < 0).any():
        raise TrajectoryGeneError("Could not map malignant-subset cells back to the full annotated object by obs_names.")

    counts = adata_full.layers["counts"]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    counts_sub = counts[full_idx].tocsr()

    obs = pd.DataFrame({"dataset_name": adata_full.obs["dataset_name"].to_numpy()[full_idx]}, index=cell_names)
    minimal = ad.AnnData(X=counts_sub, obs=obs, var=adata_full.var[[]].copy())
    minimal.layers["counts"] = counts_sub

    return minimal, pt[finite]


def compute_trajectory_associated_genes(
    adata_full: "AnnData",
    malignant_traj: "AnnData",
    config: TrajectoryGeneConfig | None = None,
) -> dict[str, Any]:
    config = config or TrajectoryGeneConfig()

    minimal, pseudotime_values = _minimal_malignant_adata_with_pseudotime(adata_full, malignant_traj)
    if minimal.n_obs < 30:
        raise TrajectoryGeneError(f"Only {minimal.n_obs} cells with finite pseudotime -- too few for trajectory-gene analysis.")

    bin_labels = pd.qcut(pseudotime_values, q=config.n_pseudotime_bins, labels=False, duplicates="drop")
    minimal.obs["pseudotime_bin"] = [f"bin{b}" for b in bin_labels]
    minimal.obs["pseudotime_value"] = pseudotime_values

    pb_config = PseudobulkConfig(min_cells_per_pseudosample=config.min_cells_per_pseudosample)
    pb = build_pseudobulk(minimal, ["dataset_name", "pseudotime_bin"], pb_config)

    # Recover each pseudo-sample's mean pseudotime directly (not just its
    # bin label) by re-aggregating from the same cells.
    minimal.obs["_pb_id"] = minimal.obs["dataset_name"].astype(str) + "|" + minimal.obs["pseudotime_bin"].astype(str)
    mean_pt_by_pb = minimal.obs.groupby("_pb_id")["pseudotime_value"].mean()
    pb.obs["mean_pseudotime"] = pb.obs.index.map(mean_pt_by_pb)

    if pb.n_obs < config.min_pseudosamples:
        raise TrajectoryGeneError(
            f"Only {pb.n_obs} pseudo-samples (need >={config.min_pseudosamples}) -- cannot run trajectory-gene correlation reliably."
        )

    # CPM-like library-size normalization of the pseudobulk counts.
    counts = np.asarray(pb.layers["counts"])
    lib_size = counts.sum(axis=1, keepdims=True)
    lib_size = np.where(lib_size == 0, 1, lib_size)
    cpm = counts / lib_size * 1e6
    log_cpm = np.log1p(cpm)

    mean_pt = pb.obs["mean_pseudotime"].to_numpy()

    rhos = np.empty(pb.n_vars)
    pvals = np.empty(pb.n_vars)
    for g in range(pb.n_vars):
        col = log_cpm[:, g]
        if np.std(col) == 0:
            rhos[g], pvals[g] = 0.0, 1.0
            continue
        result = spearmanr(col, mean_pt)
        rhos[g], pvals[g] = float(result.correlation), float(result.pvalue)

    padj = multipletests(pvals, method="fdr_bh")[1]

    results = pd.DataFrame({"gene": pb.var_names, "spearman_rho": rhos, "pvalue": pvals, "padj": padj}).set_index("gene")
    significant = results[(results["padj"] < config.fdr_alpha) & (results["spearman_rho"].abs() >= config.min_abs_spearman_rho)]
    early_genes = significant[significant["spearman_rho"] < 0].sort_values("spearman_rho").head(20)
    late_genes = significant[significant["spearman_rho"] > 0].sort_values("spearman_rho", ascending=False).head(20)

    stats: dict[str, Any] = {
        "n_pseudo_samples": int(pb.n_obs),
        "n_genes_tested": int(results.shape[0]),
        "n_significant": int(significant.shape[0]),
        "fdr_alpha": config.fdr_alpha,
        "min_abs_spearman_rho": config.min_abs_spearman_rho,
        "early_pseudotime_genes": early_genes.reset_index().to_dict("records"),
        "late_pseudotime_genes": late_genes.reset_index().to_dict("records"),
        "unit_of_replication": "pseudo-sample (dataset_name x pseudotime_bin), NOT individual cell",
    }

    logger.info(
        "Trajectory-associated genes: %d/%d significant (padj<%.2f, |rho|>=%.1f) across %d pseudo-samples",
        stats["n_significant"], stats["n_genes_tested"], config.fdr_alpha, config.min_abs_spearman_rho, stats["n_pseudo_samples"],
    )

    return stats


__all__ = ["compute_trajectory_associated_genes"]
