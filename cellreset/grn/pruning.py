"""
CELL-RESET v8.0
================

pruning.py

Part J2: top-K-per-target edge pruning (DEF-006/GRN-004). The Gate D
network (`grn_network_edges.csv`) is fully dense -- median regulator
out-degree 161/161 against only 161 targets -- because
`ExtraTreesRegressor.feature_importances_` almost never assigns exact
zero to a candidate feature. No edge-selection step was ever applied
after switching from GRNBoost2 (which prunes internally) to this
project's native scikit-learn reimplementation (see `network.py`).
Without pruning, "number of targets" and network-topology statistics
(degree, centrality) carry no discriminating information; only
`summed_importance` varies meaningfully, and even that is computed
over an uninformative dense edge set.

This module implements ONE reproducible, documented pruning method --
top-K-per-target retention, chosen over a global top-K because each
target's importances are independently normalized by sklearn to sum
to 1.0 and are therefore comparable only within that target's own
regression (see `types.PruningConfig`'s docstring for the full
rationale). It is explicitly a heuristic prioritization rule, not a
statistically calibrated edge-selection procedure: `importance` is an
ExtraTrees feature-importance score, not a p-value or a calibrated
probability, and no valid null model for it is implemented here or in
the upstream GENIE3/GRNBoost2 literature this project could locate.
Calling the retained edges "significant" or "validated" would overstate
what this method establishes; "heuristic prioritization network" is
the correct description.

The original, unpruned network file is never modified by this module
-- callers are responsible for writing the pruned result to a
distinctly-named output path.
"""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any
import importlib.metadata
import logging

import numpy as np
import pandas as pd

from .exceptions import PruningError
from .types import PruningConfig

logger = logging.getLogger(__name__)

_REQUIRED_COLUMNS = ("TF", "target", "importance")


def _package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def _clean_network(network: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    """Removes self-edges, non-finite/missing weights, and duplicate TF-target pairs (keeping the max weight). Returns the cleaned frame plus a count of each removal category."""

    n_start = len(network)
    cleaned = network.copy()

    self_edge_mask = cleaned["TF"] == cleaned["target"]
    n_self_edges = int(self_edge_mask.sum())
    cleaned = cleaned.loc[~self_edge_mask]

    non_finite_mask = ~np.isfinite(cleaned["importance"].to_numpy(dtype=float))
    n_non_finite = int(non_finite_mask.sum())
    cleaned = cleaned.loc[~non_finite_mask]

    n_before_dedup = len(cleaned)
    cleaned = (
        cleaned.sort_values("importance", ascending=False)
        .drop_duplicates(subset=["TF", "target"], keep="first")
    )
    n_duplicate_pairs_dropped = n_before_dedup - len(cleaned)

    removed = {
        "n_input_edges": n_start,
        "n_self_edges_removed": n_self_edges,
        "n_non_finite_or_missing_removed": n_non_finite,
        "n_duplicate_tf_target_pairs_removed": n_duplicate_pairs_dropped,
        "n_edges_after_cleaning": len(cleaned),
    }
    return cleaned.reset_index(drop=True), removed


def prune_top_k_per_target(
    network: pd.DataFrame,
    config: PruningConfig | None = None,
    source_path: str | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Retains, for each target, only its top `config.top_k_per_target`
    TF regulators by `importance`. Deterministic: ties are broken by
    TF name (ascending) so re-running on identical input always
    produces an identical output, independent of input row order.

    `network` must have columns ['TF', 'target', 'importance'] and is
    never mutated or overwritten -- this function returns a new frame.

    Raises `PruningError` for missing columns or a non-positive K.
    Returns `(pruned_network, metadata)` for any other input,
    including an empty network (handled explicitly, not as an error).
    """

    missing = [c for c in _REQUIRED_COLUMNS if c not in network.columns]
    if missing:
        raise PruningError(f"network is missing required column(s): {missing}")

    config = config or PruningConfig()
    if config.top_k_per_target <= 0:
        raise PruningError(f"top_k_per_target must be >= 1, got {config.top_k_per_target}")

    timestamp = datetime.now(timezone.utc).isoformat()

    if network.empty:
        metadata: dict[str, Any] = {
            "method": "top_k_per_target",
            "top_k_per_target": config.top_k_per_target,
            "executed_at_utc": timestamp,
            "deterministic": True,
            "random_state": None,
            "software_versions": {
                "pandas": _package_version("pandas"),
                "numpy": _package_version("numpy"),
            },
            "source_path": source_path,
            "input_cleaning": {
                "n_input_edges": 0, "n_self_edges_removed": 0,
                "n_non_finite_or_missing_removed": 0, "n_duplicate_tf_target_pairs_removed": 0,
                "n_edges_after_cleaning": 0,
            },
            "n_edges_before_pruning": 0, "n_edges_after_pruning": 0, "pct_edges_retained": None,
            "n_unique_regulators_before": 0, "n_unique_regulators_after": 0,
            "n_unique_targets_before": 0, "n_unique_targets_after": 0,
            "regulators_dropped_entirely": [],
            "warning": "empty network -- nothing to prune",
        }
        return network.copy(), metadata

    cleaned, cleaning_counts = _clean_network(network)

    tf_before = set(cleaned["TF"].unique())
    target_before = set(cleaned["target"].unique())

    pruned = (
        cleaned.sort_values(["target", "importance", "TF"], ascending=[True, False, True])
        .groupby("target", sort=False, observed=True)
        .head(config.top_k_per_target)
        .sort_values("importance", ascending=False)
        .reset_index(drop=True)
    )

    tf_after = set(pruned["TF"].unique())
    target_after = set(pruned["target"].unique())
    regulators_dropped_entirely = sorted(tf_before - tf_after)

    n_before = cleaning_counts["n_edges_after_cleaning"]
    n_after = len(pruned)

    metadata = {
        "method": "top_k_per_target",
        "top_k_per_target": config.top_k_per_target,
        "executed_at_utc": timestamp,
        "deterministic": True,
        "random_state": None,
        "software_versions": {
            "pandas": _package_version("pandas"),
            "numpy": _package_version("numpy"),
            "scikit-learn": _package_version("scikit-learn"),
        },
        "source_path": source_path,
        "input_cleaning": cleaning_counts,
        "n_edges_before_pruning": n_before,
        "n_edges_after_pruning": n_after,
        "pct_edges_retained": (100.0 * n_after / n_before) if n_before else None,
        "n_unique_regulators_before": len(tf_before),
        "n_unique_regulators_after": len(tf_after),
        "n_unique_targets_before": len(target_before),
        "n_unique_targets_after": len(target_after),
        "regulators_dropped_entirely": regulators_dropped_entirely,
    }

    logger.info(
        "Pruned network: %d -> %d edges (top-%d per target, %.1f%% retained), %d regulators dropped entirely",
        n_before, n_after, config.top_k_per_target, metadata["pct_edges_retained"] or 0.0, len(regulators_dropped_entirely),
    )

    return pruned, metadata


def prune_percentile_per_target(
    network: pd.DataFrame,
    percentile: float = 90.0,
    source_path: str | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Alternative pruning philosophy, used only as a cross-method
    robustness check (not the method selected for the project's
    canonical pruned network -- see `grn_pruning_report`). Retains,
    per target, edges whose importance is >= that target's own
    `percentile`-th percentile of importance. Unlike top-K, this
    allows the number of retained regulators to vary target-by-target
    depending on how concentrated each target's importance
    distribution is.
    """

    missing = [c for c in _REQUIRED_COLUMNS if c not in network.columns]
    if missing:
        raise PruningError(f"network is missing required column(s): {missing}")
    if not (0.0 <= percentile <= 100.0):
        raise PruningError(f"percentile must be in [0, 100], got {percentile}")

    timestamp = datetime.now(timezone.utc).isoformat()

    if network.empty:
        return network.copy(), {
            "method": "percentile_per_target", "percentile": percentile,
            "executed_at_utc": timestamp, "n_edges_before_pruning": 0, "n_edges_after_pruning": 0,
            "warning": "empty network -- nothing to prune",
        }

    cleaned, cleaning_counts = _clean_network(network)

    per_target_threshold = cleaned.groupby("target", sort=False, observed=True)["importance"].transform(
        lambda s: np.percentile(s.to_numpy(dtype=float), percentile)
    )
    pruned = (
        cleaned.loc[cleaned["importance"].to_numpy(dtype=float) >= per_target_threshold.to_numpy(dtype=float)]
        .sort_values(["target", "importance", "TF"], ascending=[True, False, True])
        .reset_index(drop=True)
    )

    n_before = cleaning_counts["n_edges_after_cleaning"]
    n_after = len(pruned)

    metadata = {
        "method": "percentile_per_target",
        "percentile": percentile,
        "executed_at_utc": timestamp,
        "deterministic": True,
        "source_path": source_path,
        "input_cleaning": cleaning_counts,
        "n_edges_before_pruning": n_before,
        "n_edges_after_pruning": n_after,
        "pct_edges_retained": (100.0 * n_after / n_before) if n_before else None,
        "n_unique_regulators_after": int(pruned["TF"].nunique()),
        "n_unique_targets_after": int(pruned["target"].nunique()),
    }
    return pruned, metadata


__all__ = ["PruningError", "prune_top_k_per_target", "prune_percentile_per_target"]
