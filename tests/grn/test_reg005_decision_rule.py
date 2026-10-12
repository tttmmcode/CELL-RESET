import pytest

from cellreset.grn.reg005_decision_rule import (
    DOES_NOT_MEET,
    INSUFFICIENT_EVIDENCE,
    MEETS_CRITERIA,
    NETWORK_CENTRALITY_RANK_CUTOFF,
    apply_minimum_evidence_rule,
    apply_rule_to_candidate_list,
)


def _available_axis(delta):
    return {"available": True, "baseline_rank": 10, "variant_rank": 10 + delta, "delta": delta, "material_change": abs(delta) > 5}


def _unavailable_axis(reason="no data"):
    return {"available": False, "reason": reason}


def _evidence(
    regulator="GENE1", rank=10, is_stress=False,
    depmap=None, seed=None, composition=None, cell_cycle=None, technical=None,
):
    return {
        "regulator": regulator,
        "discovery_evidence": {"network_evidence": {"rank_by_network_centrality": rank, "summed_importance": 1.0, "n_targets": 50}},
        "is_dissociation_stress_gene": is_stress,
        "validation_evidence": depmap if depmap is not None else _unavailable_axis("not DepMap-tested"),
        "stability_evidence": {
            "seed_stability": seed if seed is not None else _available_axis(0),
            "cell_cycle_sensitivity": cell_cycle if cell_cycle is not None else _available_axis(0),
            "dominant_dataset_composition_sensitivity": composition if composition is not None else _available_axis(0),
        },
        "technical_association_evidence": technical if technical is not None else {"available": True, "flagged": False},
    }


def _depmap_sig():
    return {"available": True, "significant_after_fdr_correction": True, "sclc_selectively_essential_direction": True, "pvalue_fdr_adjusted": 1e-5}


def _depmap_not_sig():
    return {"available": True, "significant_after_fdr_correction": False, "sclc_selectively_essential_direction": True, "pvalue_fdr_adjusted": 0.5}


# --- the core, task-mandated guarantee ---

def test_seed_stability_cannot_override_composition_sensitivity_failure():
    # HES6-like: rank 12, not stress, DepMap-significant, seed-stable (delta=0), but composition-sensitive (delta=6).
    evidence = _evidence(regulator="HES6", rank=12, is_stress=False, depmap=_depmap_sig(), seed=_available_axis(0), composition=_available_axis(6))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == DOES_NOT_MEET
    seed_clause = next(c for c in result["clauses"] if c["clause"] == "seed_stability")
    comp_clause = next(c for c in result["clauses"] if c["clause"] == "dominant_dataset_composition_stability")
    assert seed_clause["result"] is True
    assert comp_clause["result"] is False
    # both clauses are independently visible -- the passing one does not erase the failing one
    assert "MATERIALLY SENSITIVE" in comp_clause["explanation"]


def test_ybx1_like_composition_sensitivity_remains_visible_even_with_other_failures():
    evidence = _evidence(regulator="YBX1", rank=4, is_stress=False, depmap=_depmap_not_sig(), seed=_available_axis(0), composition=_available_axis(9))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == DOES_NOT_MEET
    comp_clause = next(c for c in result["clauses"] if c["clause"] == "dominant_dataset_composition_stability")
    assert comp_clause["result"] is False
    depmap_clause = next(c for c in result["clauses"] if c["clause"] == "depmap_validation")
    assert depmap_clause["result"] is False


def test_ascl1_like_large_rank_change_remains_visible():
    evidence = _evidence(regulator="ASCL1", rank=7, is_stress=False, depmap=_depmap_not_sig(), seed=_available_axis(0), composition=_available_axis(23))

    result = apply_minimum_evidence_rule(evidence)

    comp_clause = next(c for c in result["clauses"] if c["clause"] == "dominant_dataset_composition_stability")
    assert comp_clause["explanation"].count("23") >= 1 or "+23" in comp_clause["explanation"]
    assert result["status"] == DOES_NOT_MEET


# --- full pass case ---

def test_candidate_meeting_every_clause_passes():
    evidence = _evidence(regulator="HYPOTHETICAL", rank=1, is_stress=False, depmap=_depmap_sig(), seed=_available_axis(0), composition=_available_axis(0))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == MEETS_CRITERIA
    assert all(c["result"] is True for c in result["clauses"])
    assert "not a validated regulator" in result["ceiling_disclaimer"]


# --- gating failures (always measurable) ---

def test_stress_gene_always_fails_regardless_of_other_evidence():
    evidence = _evidence(regulator="FOS", rank=1, is_stress=True, depmap=_depmap_sig(), seed=_available_axis(0), composition=_available_axis(0))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == DOES_NOT_MEET
    stress_clause = next(c for c in result["clauses"] if c["clause"] == "not_dissociation_stress_gene")
    assert stress_clause["result"] is False


def test_rank_above_cutoff_fails():
    evidence = _evidence(regulator="LOW_RANK_GENE", rank=NETWORK_CENTRALITY_RANK_CUTOFF + 1, is_stress=False, depmap=_depmap_sig(), seed=_available_axis(0), composition=_available_axis(0))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == DOES_NOT_MEET


def test_rank_exactly_at_cutoff_passes_that_clause():
    evidence = _evidence(rank=NETWORK_CENTRALITY_RANK_CUTOFF, is_stress=False, depmap=_depmap_sig(), seed=_available_axis(0), composition=_available_axis(0))

    result = apply_minimum_evidence_rule(evidence)

    centrality_clause = next(c for c in result["clauses"] if c["clause"] == "network_centrality_top15")
    assert centrality_clause["result"] is True


# --- missing-evidence handling (never auto-pass, never silently fail) ---

def test_unavailable_depmap_with_everything_else_passing_gives_insufficient_evidence_not_pass():
    evidence = _evidence(rank=10, is_stress=False, depmap=None, seed=_available_axis(0), composition=_available_axis(0))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == INSUFFICIENT_EVIDENCE
    assert result["status"] != MEETS_CRITERIA


def test_candidates_with_unavailable_sensitivity_are_marked_insufficient_not_automatically_robust():
    evidence = _evidence(rank=5, is_stress=False, depmap=_depmap_sig(), seed=_unavailable_axis("refit not run for this gene"), composition=_available_axis(0))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == INSUFFICIENT_EVIDENCE
    seed_clause = next(c for c in result["clauses"] if c["clause"] == "seed_stability")
    assert seed_clause["result"] is None


def test_measured_failure_takes_precedence_over_unrelated_unavailable_clause():
    # Stress gene (measured failure) + unavailable DepMap data -> must report DOES_NOT_MEET, not INSUFFICIENT_EVIDENCE.
    evidence = _evidence(rank=5, is_stress=True, depmap=None, seed=_available_axis(0), composition=_available_axis(0))

    result = apply_minimum_evidence_rule(evidence)

    assert result["status"] == DOES_NOT_MEET


# --- non-gating axes are reported but never affect status ---

def test_cell_cycle_and_technical_association_never_affect_status():
    evidence_sensitive_noise = _evidence(
        rank=1, is_stress=False, depmap=_depmap_sig(), seed=_available_axis(0), composition=_available_axis(0),
        cell_cycle=_available_axis(20),  # would be "material_change" if it were gating
        technical={"available": True, "flagged": True},
    )

    result = apply_minimum_evidence_rule(evidence_sensitive_noise)

    assert result["status"] == MEETS_CRITERIA
    assert all(c["clause"] not in ("cell_cycle_sensitivity", "technical_association") for c in result["clauses"])
    assert result["non_gating_evidence_reported_only"]["cell_cycle_sensitivity"]["material_change"] is True
    assert result["non_gating_evidence_reported_only"]["technical_association_evidence"]["flagged"] is True


# --- "validated regulator" language discipline ---

def test_ceiling_disclaimer_present_on_every_outcome():
    for depmap, seed, composition in [(_depmap_sig(), _available_axis(0), _available_axis(0)), (None, None, None), (_depmap_not_sig(), _available_axis(0), _available_axis(20))]:
        evidence = _evidence(depmap=depmap, seed=seed, composition=composition)
        result = apply_minimum_evidence_rule(evidence)
        assert "validated regulator" in result["ceiling_disclaimer"]
        assert "not a validated regulator" in result["ceiling_disclaimer"]


# --- batch application ---

def test_apply_rule_to_candidate_list_preserves_order_and_count():
    evidence_list = [_evidence(regulator=f"GENE{i}", rank=i + 1) for i in range(5)]

    results = apply_rule_to_candidate_list(evidence_list)

    assert [r["regulator"] for r in results] == [f"GENE{i}" for i in range(5)]


def test_apply_rule_to_candidate_list_rejects_empty_input():
    with pytest.raises(ValueError, match="empty"):
        apply_rule_to_candidate_list([])
