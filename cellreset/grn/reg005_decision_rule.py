"""
CELL-RESET v8.0
================

reg005_decision_rule.py

REG-005: the literal, pre-committed minimum-evidence decision rule.
See `results/reports/phase5_grn011_2026-10-12/reg005_decision_rule_definition.md`
for the full rationale -- every threshold here is carried over
unchanged from that document (and, before it, from `feature_registry
.csv`'s own REG-005 example text and the `MATERIAL_CHANGE_RANK_THRESHOLD`
already fixed for GRN-007/008/011), not tuned to produce any
particular candidate outcome.

Consumes one candidate's evidence record as produced by
`reg004_scoring.score_candidates_full_evidence` -- this module does
not recompute any evidence itself, it only evaluates the five literal
clauses against what REG-004 already assembled.
"""

from __future__ import annotations

from typing import Any

NETWORK_CENTRALITY_RANK_CUTOFF = 15  # carried over verbatim from feature_registry.csv's REG-005 example

MEETS_CRITERIA = "MEETS_DISCOVERY_STAGE_CRITERIA"
DOES_NOT_MEET = "DOES_NOT_MEET_CRITERIA"
INSUFFICIENT_EVIDENCE = "INSUFFICIENT_EVIDENCE"

_CEILING_DISCLAIMER = (
    "A MEETS_DISCOVERY_STAGE_CRITERIA result is a computationally prioritized hypothesis, "
    "not a validated regulator, master regulator, or causal/experimentally-confirmed finding."
)


def _evaluate_network_centrality(evidence: dict[str, Any]) -> tuple[bool, str]:
    rank = evidence["discovery_evidence"]["network_evidence"]["rank_by_network_centrality"]
    ok = rank <= NETWORK_CENTRALITY_RANK_CUTOFF
    return ok, f"pruned-network rank {rank} {'<=' if ok else '>'} {NETWORK_CENTRALITY_RANK_CUTOFF}"


def _evaluate_not_stress_gene(evidence: dict[str, Any]) -> tuple[bool, str]:
    is_stress = evidence["is_dissociation_stress_gene"]
    ok = not is_stress
    return ok, "not a dissociation-stress-panel gene" if ok else "IS a dissociation-stress-panel gene (GRN-007 panel)"


def _evaluate_depmap(evidence: dict[str, Any]) -> tuple[bool | None, str]:
    validation = evidence["validation_evidence"]
    if not validation.get("available"):
        return None, f"DepMap evidence unavailable: {validation['reason']}"

    sig = validation["significant_after_fdr_correction"]
    direction = validation["sclc_selectively_essential_direction"]
    ok = bool(sig and direction)
    detail = f"significant={sig}, direction_favors_essentiality={direction}"
    return ok, (f"DepMap BH-FDR-significant and direction-consistent ({detail})" if ok else f"DepMap evidence does not meet the bar ({detail})")


def _evaluate_stability_axis(evidence: dict[str, Any], axis_key: str, axis_label: str) -> tuple[bool | None, str]:
    axis = evidence["stability_evidence"][axis_key]
    if not axis.get("available"):
        return None, f"{axis_label} unavailable: {axis['reason']}"

    ok = not axis["material_change"]
    detail = f"rank delta={axis['delta']:+d}"
    return ok, (f"{axis_label} stable ({detail})" if ok else f"{axis_label} MATERIALLY SENSITIVE ({detail}, exceeds the +/-5-position threshold)")


def apply_minimum_evidence_rule(evidence: dict[str, Any]) -> dict[str, Any]:
    """
    Evaluates the five literal clauses (network centrality, not-a
    -stress-gene, DepMap validation, seed stability, dominant-dataset
    composition stability) against one candidate's REG-004 evidence
    record. Returns a dict with `status` (one of MEETS_DISCOVERY_STAGE
    _CRITERIA / DOES_NOT_MEET_CRITERIA / INSUFFICIENT_EVIDENCE),
    `reasons` (a full per-clause explanation list), and a standing
    ceiling disclaimer attached to every result.

    Clauses 1-2 are always measurable (never `None`); clauses 3-5 can
    be `None` (unavailable). A measured failure on ANY clause forces
    DOES_NOT_MEET_CRITERIA even if another clause is also unavailable
    -- a definitive failure is never softened into "insufficient
    evidence" because of an unrelated gap elsewhere.
    """

    regulator = evidence["regulator"]

    centrality_ok, centrality_reason = _evaluate_network_centrality(evidence)
    stress_ok, stress_reason = _evaluate_not_stress_gene(evidence)
    depmap_ok, depmap_reason = _evaluate_depmap(evidence)
    seed_ok, seed_reason = _evaluate_stability_axis(evidence, "seed_stability", "Seed stability (GRN-008)")
    composition_ok, composition_reason = _evaluate_stability_axis(
        evidence, "dominant_dataset_composition_sensitivity", "Dominant-dataset composition stability (GRN-011)",
    )

    clauses = [
        ("network_centrality_top15", centrality_ok, centrality_reason),
        ("not_dissociation_stress_gene", stress_ok, stress_reason),
        ("depmap_validation", depmap_ok, depmap_reason),
        ("seed_stability", seed_ok, seed_reason),
        ("dominant_dataset_composition_stability", composition_ok, composition_reason),
    ]

    any_measured_failure = any(ok is False for _, ok, _ in clauses)
    any_unavailable = any(ok is None for _, ok, _ in clauses)

    if any_measured_failure:
        status = DOES_NOT_MEET
    elif any_unavailable:
        status = INSUFFICIENT_EVIDENCE
    else:
        status = MEETS_CRITERIA

    return {
        "regulator": regulator,
        "status": status,
        "clauses": [{"clause": name, "result": ok, "explanation": reason} for name, ok, reason in clauses],
        "non_gating_evidence_reported_only": {
            "cell_cycle_sensitivity": evidence["stability_evidence"]["cell_cycle_sensitivity"],
            "technical_association_evidence": evidence["technical_association_evidence"],
        },
        "ceiling_disclaimer": _CEILING_DISCLAIMER,
    }


def apply_rule_to_candidate_list(evidence_list: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Applies `apply_minimum_evidence_rule` to every candidate, preserving input order."""

    if not evidence_list:
        raise ValueError("evidence_list must not be empty.")
    return [apply_minimum_evidence_rule(e) for e in evidence_list]


__all__ = [
    "NETWORK_CENTRALITY_RANK_CUTOFF", "MEETS_CRITERIA", "DOES_NOT_MEET", "INSUFFICIENT_EVIDENCE",
    "apply_minimum_evidence_rule", "apply_rule_to_candidate_list",
]
