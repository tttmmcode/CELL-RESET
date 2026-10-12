"""
CELL-RESET v8.0
================

reg004_scoring.py

REG-004: the full three-tier candidate-evidence scoring system,
applied to the full top-N pruned-network candidate list (N=30, the
same size this project has already used consistently for GRN-008's
and GRN-011's full-ranking comparisons -- not invented here).

This module does NOT redesign `candidate_scoring.py`'s existing
DISCOVERY-tier design -- that module's `score_candidates()` is left
completely unmodified (two existing scripts and a test file depend on
its current return shape). This module instead consumes the SAME kind
of discovery-tier record (now sourced from the DEF-034-fixed, pruned
-network rescoring in `grn_pruning_report_2026-10-11.json`, not the
stale dense-network `candidate_analysis.json`) and additively attaches
the two tiers that module's own docstring always said were deferred:

  VALIDATION tier -- DepMap CRISPR essentiality (REG-002), carrying
      REG-003's representativeness caveat on every populated entry.
  STABILITY tier -- kept as three SEPARATE, NAMED sub-axes, never
      merged into one opaque "stability score":
        - seed_stability (GRN-008: a different ExtraTreesRegressor
          random_state, same cells)
        - cell_cycle_sensitivity (GRN-011 Sec 1: cell-cycle target
          exclusion, post-hoc, no refit)
        - dominant_dataset_composition_sensitivity (GRN-011 Sec 3:
          a GENUINE refit excluding the single largest sample)
  A fourth, explicitly non-gating axis is also attached:
      TECHNICAL ASSOCIATION evidence (GRN-011 Sec 2: residual
      correlation with sequencing depth/library complexity) -- stated
      by this project's own standing characterization as "a technical
      association, not proof of rank bias," so it is reported, not
      used to penalize or disqualify any candidate.

Missing-evidence discipline: every evidence block is either
`{"available": True, ...real values...}` or
`{"available": False, "reason": "<specific, human-readable reason>"}`.
No evidence axis is ever silently defaulted to zero, None treated as a
negative finding, or an untested candidate marked as passing by
omission.
"""

from __future__ import annotations

from typing import Any

import pandas as pd

from cellreset.validation.cluster_comparison import DISSOCIATION_STRESS_MARKERS

from .ranking_comparison import regulator_detail

# Fixed in advance (GRN-007/008/011's own established convention,
# reused here unchanged, not re-derived): a rank change of more than
# this many positions is "material."
MATERIAL_CHANGE_RANK_THRESHOLD = 5


def _missing(reason: str) -> dict[str, Any]:
    return {"available": False, "reason": reason}


def build_validation_evidence(
    regulator: str, depmap_per_gene: dict[str, dict[str, Any]], representativeness_caveat: str,
) -> dict[str, Any]:
    """
    DepMap CRISPR-essentiality evidence (REG-002), for the subset of
    candidates REG-002 actually tested (the pruned-network top-15 --
    not every top-30 candidate). `representativeness_caveat` (REG-003)
    is attached to every populated entry, not left for the reader to
    remember separately.
    """

    row = depmap_per_gene.get(regulator)
    if row is None:
        return _missing(
            f"{regulator} was not among REG-002's DepMap-tested candidates "
            "(coverage was limited to the pruned-network top-15; this candidate's "
            "rank falls outside that set)."
        )

    return {
        "available": True,
        "pvalue_fdr_adjusted": row["pvalue_fdr_adjusted"],
        "significant_after_fdr_correction": row["significant_after_fdr_correction"],
        "sclc_selectively_essential_direction": row["sclc_selectively_essential_direction"],
        "representativeness_caveat": representativeness_caveat,
    }


def _ranking_axis(
    regulator: str, baseline_rank: int, variant_ranking: pd.DataFrame, variant_label: str, extra_caveat: str | None = None,
) -> dict[str, Any]:
    detail = regulator_detail(variant_ranking, regulator)
    if detail is None:
        return _missing(f"{regulator} is not present in the {variant_label} ranking.")

    variant_rank = detail["rank"]
    delta = variant_rank - baseline_rank
    out: dict[str, Any] = {
        "available": True,
        "baseline_rank": baseline_rank,
        "variant_rank": variant_rank,
        "delta": delta,
        "material_change": abs(delta) > MATERIAL_CHANGE_RANK_THRESHOLD,
    }
    if extra_caveat:
        out["caveat"] = extra_caveat
    return out


def build_stability_evidence(
    regulator: str,
    baseline_rank: int,
    seed_ranking: pd.DataFrame,
    cell_cycle_ranking: pd.DataFrame,
    dominant_excl_ranking: pd.DataFrame,
) -> dict[str, Any]:
    """
    Three separate, named stability sub-axes. Deliberately NOT
    combined into one score -- a candidate can pass one and fail
    another, and a reader must be able to see that directly (this is
    the specific lesson GRN-011 produced: HES6 passes seed_stability
    but fails dominant_dataset_composition_sensitivity).
    """

    return {
        "seed_stability": _ranking_axis(regulator, baseline_rank, seed_ranking, "GRN-008 seed1 refit"),
        "cell_cycle_sensitivity": _ranking_axis(regulator, baseline_rank, cell_cycle_ranking, "GRN-011 cell-cycle-target-excluded"),
        "dominant_dataset_composition_sensitivity": _ranking_axis(
            regulator, baseline_rank, dominant_excl_ranking, "GRN-011 dominant-dataset-excluded refit",
            extra_caveat=(
                "This refit's cell count was also reduced by ~29% alongside the composition "
                "change (2,141 -> 1,519 cells); the two effects are confounded and were not "
                "separated by a composition-matched control in this analysis."
            ),
        ),
    }


def build_technical_association_evidence(regulator: str, depth_per_regulator: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """
    Residual sequencing-depth/library-complexity correlation (GRN-011
    Sec 2). Reported for visibility only -- this project's own
    standing characterization of this evidence is "a technical
    association, not proof of rank bias," so it is never used as a
    disqualifying or scoring criterion anywhere in this module or in
    REG-005's decision rule.
    """

    row = depth_per_regulator.get(regulator)
    if row is None:
        return _missing(f"{regulator} was not among the top-30 regulators tested for depth/complexity association (GRN-011 Sec 2).")

    flagged = any(v["residually_depth_associated"] for v in row.values())
    return {
        "available": True,
        "per_covariate": row,
        "flagged": flagged,
        "interpretation_note": "Technical association with sequencing depth/library complexity; characterization only, not proof of rank bias. Not used as a gating criterion.",
    }


def score_candidates_full_evidence(
    discovery_candidates: list[dict[str, Any]],
    depmap_per_gene: dict[str, dict[str, Any]],
    seed_ranking: pd.DataFrame,
    cell_cycle_ranking: pd.DataFrame,
    dominant_excl_ranking: pd.DataFrame,
    depth_per_regulator: dict[str, dict[str, Any]],
    representativeness_caveat: str,
    top_n: int = 30,
) -> list[dict[str, Any]]:
    """
    `discovery_candidates`: the DEF-034-fixed, pruned-network rescored
    candidate list (`grn_pruning_report_2026-10-11.json`'s
    `rescored_candidates_pruned_network_def034_fixed`), already
    ordered by `network_evidence.rank_by_network_centrality` -- NOT
    `candidate_analysis.json`'s stale, pre-fix, dense-network list.

    Returns one dict per candidate (up to `top_n`), each carrying its
    own discovery/validation/stability/technical-association evidence
    blocks, fully traceable back to the artifacts above. Raises
    ValueError on empty input rather than returning an empty list
    silently.
    """

    if not discovery_candidates:
        raise ValueError("discovery_candidates must not be empty.")

    results: list[dict[str, Any]] = []
    for entry in discovery_candidates[:top_n]:
        regulator = entry["regulator"]
        baseline_rank = entry["network_evidence"]["rank_by_network_centrality"]
        is_stress = regulator in DISSOCIATION_STRESS_MARKERS

        results.append({
            "regulator": regulator,
            "discovery_evidence": {
                "network_evidence": entry["network_evidence"],
                "independent_de_evidence": entry["independent_de_evidence"],
                "independent_trajectory_evidence": entry["independent_trajectory_evidence"],
                "is_named_sclc_priority_tf": entry["is_named_sclc_priority_tf"],
            },
            "is_dissociation_stress_gene": is_stress,
            "validation_evidence": build_validation_evidence(regulator, depmap_per_gene, representativeness_caveat),
            "stability_evidence": build_stability_evidence(regulator, baseline_rank, seed_ranking, cell_cycle_ranking, dominant_excl_ranking),
            "technical_association_evidence": build_technical_association_evidence(regulator, depth_per_regulator),
            "ceiling_claim": "DISCOVERY-STAGE CANDIDATE ONLY -- not validated, not a master regulator. See REG-005 for the explicit decision-rule result, kept separate from this evidence record.",
        })

    return results


__all__ = [
    "MATERIAL_CHANGE_RANK_THRESHOLD",
    "build_validation_evidence", "build_stability_evidence", "build_technical_association_evidence",
    "score_candidates_full_evidence",
]
