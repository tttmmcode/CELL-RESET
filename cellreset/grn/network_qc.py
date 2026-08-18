"""
CELL-RESET v8.0
================

network_qc.py

Part J: network quality control. Not every inferred edge is
biologically meaningful -- this module summarizes edge-score
distribution, regulator out-degree, and target in-degree so that
downstream candidate-regulator selection (Part K) is grounded in real
network statistics rather than an assumed-good network.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd


def summarize_network(network: pd.DataFrame, top_n: int = 30) -> dict[str, Any]:
    """`network` must have columns ['TF', 'target', 'importance']."""

    if network.empty:
        return {"n_edges": 0, "warning": "empty network -- no edges to summarize"}

    importance = network["importance"].to_numpy()
    tf_degree = network.groupby("TF").size().sort_values(ascending=False)
    tf_summed_importance = network.groupby("TF")["importance"].sum().sort_values(ascending=False)
    target_degree = network.groupby("target").size().sort_values(ascending=False)

    top_regulators_by_summed_importance = [
        {"TF": tf, "summed_importance": float(val), "n_targets": int(tf_degree.get(tf, 0))}
        for tf, val in tf_summed_importance.head(top_n).items()
    ]

    # A network where nearly every regulator connects to nearly every
    # target (median out-degree close to the total target count) means
    # no top-K-per-target pruning was applied -- degree-based
    # conclusions are not meaningful until that's fixed (see
    # final_phase5_report.md Section 11 for a real case of this).
    n_targets_total = int(network["target"].nunique())
    dense_network_warning = bool(n_targets_total > 0 and tf_degree.median() >= 0.9 * n_targets_total)

    stats: dict[str, Any] = {
        "n_edges": int(len(network)),
        "n_unique_regulators": int(network["TF"].nunique()),
        "n_unique_targets": int(network["target"].nunique()),
        "importance_distribution": {
            "min": float(importance.min()), "max": float(importance.max()),
            "mean": float(importance.mean()), "median": float(np.median(importance)),
            "p95": float(np.percentile(importance, 95)),
        },
        "regulator_out_degree_distribution": {
            "min": int(tf_degree.min()), "max": int(tf_degree.max()), "median": float(tf_degree.median()),
        },
        "target_in_degree_distribution": {
            "min": int(target_degree.min()), "max": int(target_degree.max()), "median": float(target_degree.median()),
        },
        "top_regulators_by_summed_importance": top_regulators_by_summed_importance,
        "dense_network_warning": dense_network_warning,
        "dense_network_note": (
            "Regulator out-degree is close to the total target count -- no top-K-per-target "
            "pruning has been applied. n_targets/degree-based rankings are NOT currently "
            "discriminating; only summed_importance varies meaningfully across regulators. "
            "Apply pruning before drawing topological conclusions."
            if dense_network_warning else None
        ),
    }

    return stats


__all__ = ["summarize_network"]
