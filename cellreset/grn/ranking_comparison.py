"""
CELL-RESET v8.0
================

ranking_comparison.py

Part J3: reusable, tested regulator-ranking construction and
before/after comparison logic. Promoted out of the Phase 3 pruning
analysis script (where this logic first appeared ad hoc) into a shared
module for Phase 4's confounder (GRN-007) and stability (GRN-008)
comparisons, so the same, once-tested comparison semantics are reused
rather than redrifting across call sites -- the same lesson DEF-001
taught about `select_focal_cluster_by_malignant_resistance`.

Never mutates its inputs. Every output ordering is deterministic
(ties broken by TF name) so repeated calls on identical input produce
byte-identical results.
"""

from __future__ import annotations

from typing import Any

import pandas as pd
from scipy.stats import spearmanr

_REQUIRED_COLUMNS = ("TF", "target", "importance")


def full_regulator_ranking(network: pd.DataFrame) -> pd.DataFrame:
    """
    Every regulator present in `network`, ranked by summed importance
    (descending), with `n_targets` (count of edges for that TF) and a
    1-indexed `rank`. Ties in summed importance are broken by TF name
    (ascending) for determinism. Does not clean or deduplicate its
    input -- callers (e.g. `pruning.py`) are expected to have already
    done that; a duplicate (TF, target) row here simply contributes
    its importance twice to that TF's sum, which is documented
    behavior, not a silent bug.

    Returns a DataFrame with columns [TF, summed_importance, n_targets, rank],
    indexed 0..n-1 in rank order. Empty input returns an empty frame
    with the same columns (no error).
    """

    missing = [c for c in _REQUIRED_COLUMNS if c not in network.columns]
    if missing:
        raise ValueError(f"network is missing required column(s): {missing}")

    if network.empty:
        return pd.DataFrame(columns=["TF", "summed_importance", "n_targets", "rank"])

    grouped = network.groupby("TF", observed=True).agg(
        summed_importance=("importance", "sum"), n_targets=("target", "size"),
    )
    ranked = (
        grouped.reset_index()
        .sort_values(["summed_importance", "TF"], ascending=[False, True])
        .reset_index(drop=True)
    )
    ranked["rank"] = ranked.index + 1
    return ranked[["TF", "summed_importance", "n_targets", "rank"]]


def compare_rankings(ranking_a: pd.DataFrame, ranking_b: pd.DataFrame, top_n: int = 30) -> dict[str, Any]:
    """
    Compares two rankings (each the output of `full_regulator_ranking`,
    or any frame with TF/rank/summed_importance columns) over their
    COMMON regulator universe. Never mutates either input.

    `top_n` is the denominator used for the overlap-fraction metrics
    below -- it is NOT the size of either ranking or of the common
    universe, and is stated explicitly in the result so a reader never
    has to guess which denominator was used.

    Handles degenerate cases without raising: empty rankings, zero
    common regulators, and a `top_n` larger than either ranking's size
    (the overlap counts are then correspondingly small, not padded).
    """

    if top_n <= 0:
        raise ValueError(f"top_n must be >= 1, got {top_n}")

    set_a, set_b = set(ranking_a["TF"]), set(ranking_b["TF"])
    common = sorted(set_a & set_b)

    rank_a = ranking_a.set_index("TF")["rank"]
    rank_b = ranking_b.set_index("TF")["rank"]

    if len(common) > 1:
        ranks_a_common = [int(rank_a[tf]) for tf in common]
        ranks_b_common = [int(rank_b[tf]) for tf in common]
        rho, pvalue = spearmanr(ranks_a_common, ranks_b_common)
        rho = float(rho)
        pvalue = float(pvalue)
    else:
        rho, pvalue = None, None

    top_a = set(ranking_a.loc[ranking_a["rank"] <= top_n, "TF"])
    top_b = set(ranking_b.loc[ranking_b["rank"] <= top_n, "TF"])
    overlap = top_a & top_b

    return {
        "top_n_denominator": top_n,
        "n_regulators_a": len(set_a),
        "n_regulators_b": len(set_b),
        "n_regulators_common": len(common),
        "n_regulators_only_in_a": len(set_a - set_b),
        "n_regulators_only_in_b": len(set_b - set_a),
        "spearman_rho_common_universe": rho,
        "spearman_pvalue": pvalue,
        "top_n_in_a": len(top_a),
        "top_n_in_b": len(top_b),
        "top_n_overlap_count": len(overlap),
        "top_n_overlap_fraction_of_denominator": len(overlap) / top_n,
        "top_n_dropped_from_a_to_b": sorted(top_a - top_b),
        "top_n_newly_entered_in_b": sorted(top_b - top_a),
    }


def regulator_detail(ranking: pd.DataFrame, regulator: str) -> dict[str, Any] | None:
    """Rank/summed_importance/n_targets for one regulator, or None if absent from this ranking (a 'missing gene' case)."""

    row = ranking.loc[ranking["TF"] == regulator]
    if row.empty:
        return None
    row = row.iloc[0]
    return {"rank": int(row["rank"]), "summed_importance": float(row["summed_importance"]), "n_targets": int(row["n_targets"])}


__all__ = ["full_regulator_ranking", "compare_rankings", "regulator_detail"]
