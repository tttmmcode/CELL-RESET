"""
CELL-RESET v8.0
================

pseudobulk.py

Sample-level (pseudobulk) differential expression -- the fix for the
single most important statistical-rigor gap found in the Phase 3 audit.

The problem
------------
Phase 3's marker/DE analysis (cellreset/annotation/markers.py) runs
`sc.tl.rank_genes_groups` cell-by-cell: every one of ~121,000 cells is
treated as an independent statistical replicate. It is not. Cells from
the same sample/PDX line share genetic background, batch, and capture
conditions -- the true independent unit is the *sample*
(`dataset_name`, 24 of them), not the cell. Testing at the cell level
is the single-cell field's best-documented false-discovery trap
(Squair et al. 2021, "Confronting false discoveries in single-cell
differential expression," Nat Commun 12:5692) -- with thousands of
cells per group, trivial effect sizes reach significance regardless of
the fold-change bar used.

The fix
--------
1. `build_pseudobulk()` sums raw counts (the `counts` layer Phase 2
   preserved) within each (sample, group) combination, producing one
   row per real biological sample per cell population -- exactly the
   pseudobulk aggregation strategy the field's benchmarks (Squair et
   al. 2021; Crowell et al. 2020 Nat Commun) recommend as the
   pseudoreplication fix.
2. `run_pseudobulk_de()` wraps pydeseq2 (a maintained, peer-reviewed
   Python reimplementation of DESeq2's negative-binomial GLM + Wald
   test -- the standard bulk RNA-seq approach the audit explicitly
   asked for, not another cell-level test) to test for differential
   expression between pseudobulk conditions, with the *sample* as the
   unit of replication.

This module does not modify or replace cellreset/annotation/markers.py
-- that cell-level analysis still has legitimate uses (it is what
scanpy's `X_umap`/dotplot visualizations expect, and it is a reasonable
exploratory/descriptive tool). This module adds the confirmatory layer
needed before any DE result is treated as evidence.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import PseudobulkError
from .types import PseudobulkConfig

logger = logging.getLogger(__name__)

# obs columns never carried through to the pseudobulk object's obs even
# when constant within a group -- large/PC-scale numeric columns that
# would just be dead weight on a tiny pseudobulk obs table, plus the
# group_keys themselves (already present as the index/explicit columns).
_CARRY_THROUGH_EXCLUDE = ("n_genes_by_counts", "total_counts", "n_cells")


def build_pseudobulk(
    adata: "AnnData",
    group_keys: list[str],
    config: PseudobulkConfig | None = None,
) -> "AnnData":
    """
    Aggregate raw counts within each unique combination of `group_keys`
    (must include `config.sample_key` or a column that already encodes
    the sample, e.g. `["dataset_name", "leiden"]`).

    Returns a small AnnData: one row per (sample, group) pseudo-sample
    that met `min_cells_per_pseudosample`, X = summed raw counts,
    var_names unchanged from `adata`.
    """

    config = config or PseudobulkConfig()

    if config.sample_key not in group_keys:
        raise PseudobulkError(
            f"group_keys {group_keys} must include the sample key '{config.sample_key}' -- "
            "pseudobulk aggregation without a sample dimension would just be a cluster-level "
            "cell-count sum, not a replicate-respecting pseudobulk."
        )
    for key in group_keys:
        if key not in adata.obs.columns:
            raise PseudobulkError(f"group key '{key}' not found in adata.obs.")
    if config.counts_layer not in adata.layers:
        raise PseudobulkError(f"counts layer '{config.counts_layer}' not found in adata.layers.")

    counts = adata.layers[config.counts_layer]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    else:
        counts = counts.tocsr()

    group_df = adata.obs[list(group_keys)].astype(str)
    group_labels = group_df.agg("|".join, axis=1)

    rows: list[np.ndarray] = []
    obs_records: list[dict[str, Any]] = []
    n_dropped_small = 0

    for label, cell_index in group_labels.groupby(group_labels).groups.items():
        row_positions = adata.obs_names.get_indexer(cell_index)
        n_cells = len(row_positions)

        if n_cells < config.min_cells_per_pseudosample:
            n_dropped_small += 1
            continue

        summed = np.asarray(counts[row_positions].sum(axis=0)).ravel()
        rows.append(summed)

        record: dict[str, Any] = dict(zip(group_keys, label.split("|")))
        record["n_cells"] = n_cells
        record["pseudobulk_id"] = label

        # Carry through every other obs column that is constant within
        # this (sample, group) combination -- e.g. treatment_class for a
        # ["dataset_name"] grouping, or condition labels a caller adds
        # for its own comparison. Non-constant columns are recorded as
        # "mixed" rather than silently picking one value.
        sub_obs = adata.obs.loc[cell_index]
        carry_cols = [c for c in sub_obs.columns if c not in group_keys and c not in _CARRY_THROUGH_EXCLUDE]
        for col in carry_cols:
            unique_vals = sub_obs[col].astype(str).unique()
            record[col] = unique_vals[0] if len(unique_vals) == 1 else "mixed"

        obs_records.append(record)

    if not rows:
        raise PseudobulkError(
            f"No (sample, group) combination met min_cells_per_pseudosample="
            f"{config.min_cells_per_pseudosample} -- cannot build a pseudobulk matrix."
        )

    X = np.vstack(rows)
    obs = pd.DataFrame.from_records(obs_records).set_index("pseudobulk_id")
    var = adata.var[[]].copy()

    pb = ad.AnnData(X=X, obs=obs, var=var)
    pb.layers["counts"] = X.copy()

    logger.info(
        "Pseudobulk built: %d pseudo-samples from %d (%s) combinations (%d dropped for <%d cells)",
        pb.n_obs, pb.n_obs + n_dropped_small, "|".join(group_keys),
        n_dropped_small, config.min_cells_per_pseudosample,
    )

    return pb


def run_pseudobulk_de(
    pseudobulk: "AnnData",
    condition_col: str,
    group_a: str,
    group_b: str,
    config: PseudobulkConfig | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    DESeq2-equivalent (pydeseq2) differential expression between
    `group_a` (numerator) and `group_b` (reference/denominator) of
    `pseudobulk.obs[condition_col]`, with each pseudo-sample as one
    replicate.

    Returns (results_df, stats). results_df columns: baseMean,
    log2FoldChange, lfcSE, stat, pvalue, padj -- pydeseq2's standard
    DeseqStats output, indexed by gene.
    """

    config = config or PseudobulkConfig()

    if condition_col not in pseudobulk.obs.columns:
        raise PseudobulkError(f"'{condition_col}' not found in pseudobulk.obs.")

    mask = pseudobulk.obs[condition_col].isin([group_a, group_b])
    n_a = int((pseudobulk.obs.loc[mask, condition_col] == group_a).sum())
    n_b = int((pseudobulk.obs.loc[mask, condition_col] == group_b).sum())

    stats: dict[str, Any] = {
        "condition_col": condition_col, "group_a": group_a, "group_b": group_b,
        "n_replicates_a": n_a, "n_replicates_b": n_b,
        "min_replicates_per_group": config.min_replicates_per_group,
    }

    if n_a < config.min_replicates_per_group or n_b < config.min_replicates_per_group:
        stats["skipped"] = True
        stats["reason"] = (
            f"Fewer than min_replicates_per_group={config.min_replicates_per_group} pseudo-samples "
            f"in at least one group (a={n_a}, b={n_b}) -- DESeq2 dispersion estimation is unreliable "
            "with this few replicates; comparison skipped rather than reported with false confidence."
        )
        logger.warning("Pseudobulk DE skipped (%s vs %s): %s", group_a, group_b, stats["reason"])
        return pd.DataFrame(), stats

    sub = pseudobulk[mask].copy()
    counts_df = pd.DataFrame(
        np.asarray(sub.layers["counts"]).astype(int), index=sub.obs_names, columns=sub.var_names,
    )
    # DESeq2's model requires nonzero total counts per gene across the
    # subset being tested; drop genes silent in every included pseudo-sample.
    counts_df = counts_df.loc[:, counts_df.sum(axis=0) > 0]
    metadata_df = sub.obs[[condition_col]].copy()
    metadata_df[condition_col] = metadata_df[condition_col].astype(str)

    try:
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats

        # ref_level is intentionally omitted (deprecated/no-op in this
        # pydeseq2 version) -- direction is fully determined by the
        # explicit `contrast` passed to DeseqStats below regardless of
        # which level the internal design matrix treats as baseline.
        dds = DeseqDataSet(
            counts=counts_df, metadata=metadata_df, design=f"~{condition_col}",
            refit_cooks=True, quiet=True,
        )
        dds.deseq2()
        stat_res = DeseqStats(dds, contrast=[condition_col, group_a, group_b], alpha=config.alpha, quiet=True)
        stat_res.summary()
        results_df = stat_res.results_df.copy()
    except Exception as exc:
        raise PseudobulkError(f"pydeseq2 failed for {group_a} vs {group_b}: {exc}") from exc

    results_df = results_df.sort_values("padj", na_position="last")

    sig = results_df[(results_df["padj"] < config.alpha) & (results_df["log2FoldChange"].abs() >= config.min_abs_log2fc)]
    stats["skipped"] = False
    stats["n_genes_tested"] = int(results_df.shape[0])
    stats["n_significant"] = int(sig.shape[0])
    stats["n_significant_up"] = int((sig["log2FoldChange"] > 0).sum())
    stats["n_significant_down"] = int((sig["log2FoldChange"] < 0).sum())
    stats["top_up_genes"] = sig.sort_values("log2FoldChange", ascending=False).head(15).index.tolist()
    stats["top_down_genes"] = sig.sort_values("log2FoldChange", ascending=True).head(15).index.tolist()
    stats["alpha"] = config.alpha
    stats["min_abs_log2fc"] = config.min_abs_log2fc

    logger.info(
        "Pseudobulk DE %s (n=%d) vs %s (n=%d): %d/%d genes significant (padj<%.2f, |log2FC|>=%.1f)",
        group_a, n_a, group_b, n_b, stats["n_significant"], stats["n_genes_tested"], config.alpha, config.min_abs_log2fc,
    )

    return results_df, stats


__all__ = ["build_pseudobulk", "run_pseudobulk_de"]
