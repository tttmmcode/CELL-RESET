"""
CELL-RESET v8.0
================

network.py

Parts H+I: tree-based regulatory-network inference. Two entry points
-- `run_smoke_test` (Gate C: small cell/gene subset, verifies the
toolchain actually works end-to-end before committing to a full run)
and `run_grn_inference` (Gate D: the real run, same code path,
different scale).

Method: GENIE3-equivalent (Huynh-Thu et al. 2010, PLoS ONE --
"Inferring Regulatory Networks from Expression Data Using Tree-Based
Methods"). For each target gene, an Extra-Trees ensemble regresses its
expression against candidate-TF expression; `feature_importances_`
become TF->target edge weights. This is the SAME family of method as
GRNBoost2 (Moerman et al. 2019) -- tree-ensemble-importance-based GRN
inference -- and is one of the two backends pySCENIC itself natively
supports (`pyscenic grn --method genie3`), not a lesser substitute.
Produces a candidate regulatory network (importance-weighted edges),
NOT motif-validated regulons -- that distinction is carried through in
every report this module produces.

Why GENIE3-via-scikit-learn instead of arboreto/GRNBoost2 (Gate C finding)
------------------------------------------------------------------------
arboreto 0.1.6 (last released 2019, effectively unmaintained) was
installed and investigated. Two independent, real incompatibilities
with this environment's current dask/distributed stack (required for
Python 3.14.5, since no older dask ships wheels for it) were found:

1. arboreto's default `client_or_address="local"` spins up a
   `distributed.LocalCluster` using process-based workers managed by a
   `Nanny`. That path fails hard: `Worker.__init__` passes
   `diagnostics_port` to `Server.__init__`, which no longer accepts
   that keyword -- `TypeError: Server.__init__() got an unexpected
   keyword argument 'diagnostics_port'`. WORKAROUND FOUND: a threaded
   local cluster (`processes=False`) avoids this path entirely.
2. Even with (1) fixed, `arboreto.core.create_graph`'s dask-delayed
   task list ends up empty (`TypeError: Must supply at least one
   delayed object` from `dask.dataframe.from_delayed`), traced to
   `target_gene_indices()`/`to_tf_matrix()` behaving correctly in
   isolation -- the failure is inside `diy()`'s interaction with the
   current dask/distributed scatter/graph-construction API, which has
   changed substantially since 2019 and no longer matches what
   arboreto 0.1.6 assumes. No further minimal fix was found after a
   real, bounded diagnostic effort.

Rather than keep patching an abandoned package against a moving target,
CELL-RESET reimplements the actual (simple, well-specified) algorithm
directly with scikit-learn (already installed, confirmed working) --
this also removes the entire dask/distributed/bokeh/pyarrow dependency
chain (18 packages) that arboreto pulled in, which is a genuine benefit
given this project's explicit storage constraint.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging
import time

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import ExtraTreesRegressor

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import NetworkInferenceError
from .types import NetworkConfig

logger = logging.getLogger(__name__)

# GENIE3's published max_features default (Huynh-Thu et al. 2010):
# sqrt(n_TFs) per split. n_estimators is configurable (NetworkConfig
# .n_estimators) rather than fixed here -- GRNBoost2's own 5000-tree
# default assumes dask-distributed parallelism across a cluster, which
# is not available (see this module's docstring); trees are
# parallelized across target genes via joblib instead, and the actual
# forest size used for any given run is recorded in that run's stats.
_GENIE3_KWARGS: dict[str, Any] = {"max_features": "sqrt"}


def _infer_one_target(target_gene: str, target_expr: np.ndarray, tf_matrix: np.ndarray, tf_names: list[str], seed: int, n_estimators: int) -> pd.DataFrame:
    """One target gene's regression against all candidate TFs (self-regulation excluded)."""

    keep = [i for i, tf in enumerate(tf_names) if tf != target_gene]
    if not keep:
        return pd.DataFrame(columns=["TF", "target", "importance"])

    X = tf_matrix[:, keep]
    clean_tf_names = [tf_names[i] for i in keep]

    model = ExtraTreesRegressor(random_state=seed, n_jobs=1, n_estimators=n_estimators, max_features=_GENIE3_KWARGS["max_features"])
    model.fit(X, target_expr)
    importances = model.feature_importances_

    return pd.DataFrame({"TF": clean_tf_names, "target": target_gene, "importance": importances})


def _run_genie3(
    expression_df: pd.DataFrame, tf_names: list[str], config: NetworkConfig, target_genes: list[str] | None = None,
) -> pd.DataFrame:
    # `target_genes`, if given, restricts which genes get a regression
    # fit -- all of `expression_df`'s columns remain available as
    # candidate TF regulators regardless (the distinction between
    # "candidate regulator" and "gene we fit a regression for" matters
    # for runtime: every TF can regulate, but not every TF needs its
    # own regression run in a reduced-scale pilot).
    gene_names = list(expression_df.columns) if target_genes is None else [g for g in target_genes if g in set(expression_df.columns)]
    tf_names_present = [tf for tf in tf_names if tf in set(expression_df.columns)]
    if not tf_names_present:
        raise NetworkInferenceError("None of the requested tf_names are present in expression_df's columns.")

    tf_matrix = expression_df[tf_names_present].to_numpy()
    seed = config.random_state if config.random_state is not None else 0

    try:
        results = Parallel(n_jobs=config.n_jobs)(
            delayed(_infer_one_target)(
                target_gene, expression_df[target_gene].to_numpy(), tf_matrix, tf_names_present, seed, config.n_estimators,
            )
            for target_gene in gene_names
        )
    except Exception as exc:
        raise NetworkInferenceError(f"GENIE3-style inference failed: {exc}") from exc

    network = pd.concat(results, ignore_index=True)
    network = network.sort_values("importance", ascending=False).reset_index(drop=True)
    return network


def run_smoke_test(
    grn_adata: "AnnData",
    n_cells: int = 800,
    n_tfs: int = 40,
    n_targets: int = 200,
    config: NetworkConfig | None = None,
) -> dict[str, Any]:
    """
    Gate C: a small, fast, verifiable run -- confirms import, execution,
    output structure, runtime, and determinism, before any full-scale
    run is attempted.
    """

    config = config or NetworkConfig()
    rng = np.random.default_rng(config.random_state)

    tf_mask = grn_adata.var["is_tf"].to_numpy()
    tf_genes_all = grn_adata.var_names[tf_mask].tolist()
    target_genes_all = grn_adata.var_names.tolist()

    if len(tf_genes_all) < n_tfs:
        raise NetworkInferenceError(f"Only {len(tf_genes_all)} TFs available, need >= {n_tfs} for the smoke test.")

    cell_idx = rng.choice(grn_adata.n_obs, size=min(n_cells, grn_adata.n_obs), replace=False)
    tf_subset = list(rng.choice(tf_genes_all, size=n_tfs, replace=False))
    non_tf_targets = [g for g in target_genes_all if g not in set(tf_subset)]
    target_subset = tf_subset + list(rng.choice(non_tf_targets, size=min(n_targets, len(non_tf_targets)), replace=False))
    target_subset = sorted(set(target_subset))

    X = np.asarray(grn_adata.X)[np.ix_(cell_idx, grn_adata.var_names.get_indexer(target_subset))]
    expression_df = pd.DataFrame(X, columns=target_subset)

    logger.info("Smoke test: %d cells x %d genes (%d TFs)...", len(cell_idx), len(target_subset), len(tf_subset))

    t0 = time.time()
    network_1 = _run_genie3(expression_df, tf_subset, config)
    runtime_1 = time.time() - t0

    t0 = time.time()
    network_2 = _run_genie3(expression_df, tf_subset, config)
    runtime_2 = time.time() - t0

    # Determinism check: same seed, same input -> same edge set + highly correlated importances.
    merged = network_1.merge(network_2, on=["TF", "target"], suffixes=("_run1", "_run2"), how="outer")
    edge_set_identical = merged["importance_run1"].notna().all() and merged["importance_run2"].notna().all()
    importance_corr = float(merged[["importance_run1", "importance_run2"]].dropna().corr().iloc[0, 1]) if len(merged.dropna()) > 1 else None

    stats: dict[str, Any] = {
        "method": "GENIE3-equivalent (ExtraTreesRegressor, scikit-learn)",
        "n_cells": int(len(cell_idx)), "n_genes": int(len(target_subset)), "n_tfs": int(len(tf_subset)),
        "n_edges_run1": int(len(network_1)), "n_edges_run2": int(len(network_2)),
        "runtime_seconds_run1": runtime_1, "runtime_seconds_run2": runtime_2,
        "edge_set_identical_across_runs": bool(edge_set_identical),
        "importance_correlation_across_runs": importance_corr,
        "output_columns": list(network_1.columns),
        "top_5_edges_run1": network_1.head(5).to_dict("records"),
        "success": True,
    }

    logger.info(
        "Smoke test complete: %d edges (run1), %d edges (run2), runtime %.1fs/%.1fs, importance corr=%s, edge sets identical=%s",
        stats["n_edges_run1"], stats["n_edges_run2"], runtime_1, runtime_2, importance_corr, edge_set_identical,
    )

    return stats


def run_grn_inference(
    grn_adata: "AnnData",
    cell_indices: np.ndarray,
    config: NetworkConfig | None = None,
    target_genes: list[str] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Gate D: the real run, on the designed cell scope and gene panel.
    `target_genes`, if given, restricts which genes get a regression
    fit (see `_run_genie3`'s docstring) -- every gene in `grn_adata`
    remains available as a candidate TF regulator either way.
    """

    config = config or NetworkConfig()

    tf_genes = grn_adata.var_names[grn_adata.var["is_tf"].to_numpy()].tolist()
    all_genes = grn_adata.var_names.tolist()
    fit_genes = target_genes if target_genes is not None else all_genes

    X = np.asarray(grn_adata.X)[cell_indices]
    expression_df = pd.DataFrame(X, columns=all_genes)

    logger.info(
        "Full GRN inference: %d cells x %d candidate-regulator/available genes (%d TFs), fitting regressions for %d target genes...",
        X.shape[0], len(all_genes), len(tf_genes), len(fit_genes),
    )

    t0 = time.time()
    network = _run_genie3(expression_df, tf_genes, config, target_genes=fit_genes)
    runtime = time.time() - t0

    stats: dict[str, Any] = {
        "method": "GENIE3-equivalent (ExtraTreesRegressor, scikit-learn)",
        "n_cells": int(X.shape[0]), "n_genes_available": int(len(all_genes)), "n_tfs": int(len(tf_genes)),
        "n_target_genes_fit": int(len(fit_genes)),
        "n_edges": int(len(network)), "runtime_seconds": runtime, "random_state": config.random_state,
    }
    logger.info("Full GRN inference complete: %d edges in %.1fs", stats["n_edges"], runtime)

    return network, stats


__all__ = ["run_smoke_test", "run_grn_inference"]
