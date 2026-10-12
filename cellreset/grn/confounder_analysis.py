"""
CELL-RESET v8.0
================

confounder_analysis.py

Part J4 (Phase 4 / GRN-007): dissociation-stress confounder sensitivity
for the GRN regulator ranking. Operates by excluding predefined genes
from the already-FITTED edge table (`grn_network_edges.csv`) before
re-applying `pruning.prune_top_k_per_target` -- not by re-fitting the
`ExtraTreesRegressor` ensemble with those genes removed as candidate
features. This is a deliberate, documented scope limitation, not a
design choice presented as equivalent to a true refit-based ablation:

  - This module's exclusion answers "if we stop counting a TF's (or a
    target's) already-fitted contribution, does the ranking change?"
  - It does NOT answer "would the OTHER TFs' fitted importance values
    themselves change if the excluded genes had never been offered to
    the tree ensemble as candidate features in the first place?" --
    that would require a full refit, which this machine could not
    complete this session (two confirmed `MemoryError` failures, see
    `defect_register.md`'s DEF-028 addendum and
    `phase4_grn_confounder_report.md`).

Both the broad (van den Brink et al. 2017) and narrow (core AP-1/IEG +
heat-shock) stress-gene definitions are exposed here with their exact
provenance, so a caller never has to guess which list, or why, was
used for a given comparison.
"""

from __future__ import annotations

from typing import Any

import pandas as pd

from cellreset.validation.cluster_comparison import DISSOCIATION_STRESS_MARKERS

_REQUIRED_COLUMNS = ("TF", "target", "importance")

# Set A (broad, primary): the project's existing, already-cited
# literature panel (van den Brink et al. 2017) -- unchanged, reused
# as-is, not redefined for this phase.
STRESS_GENE_SET_BROAD: tuple[str, ...] = DISSOCIATION_STRESS_MARKERS

# Set B (narrow, alternative): the core AP-1/immediate-early + heat-
# shock genes explicitly named in the Phase 4 task specification
# itself ("FOS, JUN, JUNB, FOSB, EGR1, and ATF3, plus the heat-shock-
# associated genes identified in the project") -- a literal subset of
# Set A, used only as an independently-specified alternative
# definition for the required cross-definition sensitivity check, not
# as a replacement for Set A.
STRESS_GENE_SET_NARROW: tuple[str, ...] = ("FOS", "JUN", "JUNB", "FOSB", "EGR1", "ATF3", "HSPA1A", "HSPA1B")

assert set(STRESS_GENE_SET_NARROW) <= set(STRESS_GENE_SET_BROAD), "narrow stress set must be a subset of the broad one"


def _validate(network: pd.DataFrame) -> None:
    missing = [c for c in _REQUIRED_COLUMNS if c not in network.columns]
    if missing:
        raise ValueError(f"network is missing required column(s): {missing}")


def exclude_regulators(network: pd.DataFrame, excluded_tfs: tuple[str, ...] | set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Drops every edge whose TF is in `excluded_tfs`. Returns the
    filtered network (a new frame; `network` is never mutated) plus
    metadata recording exactly which of the requested genes were
    actually present as regulators (vs. a no-op, e.g. a gene that is
    only ever a target in this network, never a TF).
    """

    _validate(network)
    excluded = set(excluded_tfs)
    present_as_regulator = excluded & set(network["TF"].unique()) if not network.empty else set()
    filtered = network.loc[~network["TF"].isin(excluded)].reset_index(drop=True)

    metadata = {
        "exclusion_type": "regulator",
        "genes_requested_for_exclusion": sorted(excluded),
        "genes_actually_present_as_regulators": sorted(present_as_regulator),
        "genes_requested_but_not_regulators_in_this_network": sorted(excluded - present_as_regulator),
        "n_edges_before": len(network),
        "n_edges_after": len(filtered),
        "n_edges_removed": len(network) - len(filtered),
    }
    return filtered, metadata


def exclude_targets(network: pd.DataFrame, excluded_targets: tuple[str, ...] | set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Drops every edge whose target is in `excluded_targets`. Mirrors
    `exclude_regulators`; changes the network's TARGET universe, which
    changes the meaning (estimand) of the resulting summed-importance
    score for every surviving regulator -- callers must not describe
    this variant's ranking as measuring "the same thing" as baseline,
    only as measuring centrality over a smaller target set.
    """

    _validate(network)
    excluded = set(excluded_targets)
    present_as_target = excluded & set(network["target"].unique()) if not network.empty else set()
    filtered = network.loc[~network["target"].isin(excluded)].reset_index(drop=True)

    metadata = {
        "exclusion_type": "target",
        "genes_requested_for_exclusion": sorted(excluded),
        "genes_actually_present_as_targets": sorted(present_as_target),
        "genes_requested_but_not_targets_in_this_network": sorted(excluded - present_as_target),
        "n_edges_before": len(network),
        "n_edges_after": len(filtered),
        "n_edges_removed": len(network) - len(filtered),
        "n_targets_before": int(network["target"].nunique()) if not network.empty else 0,
        "n_targets_after": int(filtered["target"].nunique()) if not filtered.empty else 0,
    }
    return filtered, metadata


__all__ = ["STRESS_GENE_SET_BROAD", "STRESS_GENE_SET_NARROW", "exclude_regulators", "exclude_targets"]
