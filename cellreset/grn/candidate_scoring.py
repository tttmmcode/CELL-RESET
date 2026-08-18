"""
CELL-RESET v8.0
================

candidate_scoring.py

Part K (DISCOVERY SCORE only -- see module-level caveat below). A
transparent, multi-criteria first-pass ranking of candidate regulators
from network structure, cross-referenced against independent evidence
this project has already computed (NOT re-derived from the network
itself, to avoid circularity).

IMPORTANT SCOPING CAVEAT
--------------------------
This module computes only the DISCOVERY SCORE (network centrality +
independent DE/trajectory association). It explicitly does NOT
compute:
  - a VALIDATION SCORE (DepMap CRISPR/expression evidence) -- correctly
    deferred until real candidates exist (this module's job), to avoid
    picking DepMap-favorable genes and then "discovering" them here.
  - a stability score (bootstrap/subsample resampling of the GRN
    itself) -- not run this session (see final_phase5_report.md for
    why: compute-budget-bounded).
Any regulator ranked here is a DISCOVERY-STAGE CANDIDATE ONLY. Calling
one a "master regulator" requires the validation and stability layers
this module does not provide -- see master_regulator_report.md.
"""

from __future__ import annotations

from typing import Any

import pandas as pd


def score_candidates(
    network: pd.DataFrame,
    network_qc: dict[str, Any],
    de_evidence_genes: set[str] | None = None,
    trajectory_evidence_genes: set[str] | None = None,
    sclc_priority_tfs: set[str] | None = None,
    top_n: int = 30,
) -> list[dict[str, Any]]:
    """
    Returns a ranked list of dicts, one per top-N regulator by network
    centrality, each showing its individual evidence components
    (never a single opaque number) -- `de_evidence_genes` and
    `trajectory_evidence_genes` are independently-derived gene sets
    (e.g. cluster 5/7 pseudobulk DE hits, trajectory-associated genes)
    used only to check overlap with each regulator's OWN target set
    and identity, not used anywhere in building the network itself.
    """

    de_evidence_genes = de_evidence_genes or set()
    trajectory_evidence_genes = trajectory_evidence_genes or set()
    sclc_priority_tfs = sclc_priority_tfs or set()

    top_regulators = network_qc.get("top_regulators_by_summed_importance", [])[:top_n]
    candidates: list[dict[str, Any]] = []

    for entry in top_regulators:
        tf = entry["TF"]
        tf_targets = set(network.loc[network["TF"] == tf, "target"])

        targets_in_de_evidence = sorted(tf_targets & de_evidence_genes)
        targets_in_trajectory_evidence = sorted(tf_targets & trajectory_evidence_genes)

        candidates.append({
            "regulator": tf,
            "network_evidence": {
                "n_targets": entry["n_targets"],
                "summed_importance": entry["summed_importance"],
                "rank_by_network_centrality": len(candidates) + 1,
            },
            "independent_de_evidence": {
                "n_targets_overlapping_de_hits": len(targets_in_de_evidence),
                "targets_overlapping_de_hits": targets_in_de_evidence[:10],
            },
            "independent_trajectory_evidence": {
                "n_targets_overlapping_trajectory_genes": len(targets_in_trajectory_evidence),
                "targets_overlapping_trajectory_genes": targets_in_trajectory_evidence[:10],
            },
            "is_named_sclc_priority_tf": tf in sclc_priority_tfs,
            "validation_score": None,  # NOT computed this session -- see module docstring
            "stability_score": None,   # NOT computed this session -- see module docstring
            "tier": "DISCOVERY-STAGE CANDIDATE ONLY -- not validated, not stability-tested",
        })

    return candidates


__all__ = ["score_candidates"]
