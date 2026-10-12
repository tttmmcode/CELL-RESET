import pandas as pd
import pytest

from cellreset.grn.reg004_scoring import (
    MATERIAL_CHANGE_RANK_THRESHOLD,
    build_stability_evidence,
    build_technical_association_evidence,
    build_validation_evidence,
    score_candidates_full_evidence,
)


def _ranking(rows):
    return pd.DataFrame(rows, columns=["TF", "summed_importance", "n_targets", "rank"])


def _discovery_entry(regulator, rank, n_de=5, n_traj=5, is_priority=False):
    return {
        "regulator": regulator,
        "network_evidence": {"n_targets": 50, "summed_importance": 1.0 / rank, "rank_by_network_centrality": rank},
        "independent_de_evidence": {"n_targets_overlapping_de_hits": n_de, "targets_overlapping_de_hits": []},
        "independent_trajectory_evidence": {"n_targets_overlapping_trajectory_genes": n_traj, "targets_overlapping_trajectory_genes": []},
        "is_named_sclc_priority_tf": is_priority,
    }


# --- build_validation_evidence ---

def test_build_validation_evidence_populates_from_depmap_row():
    depmap = {"HES6": {"pvalue_fdr_adjusted": 1.3e-5, "significant_after_fdr_correction": True, "sclc_selectively_essential_direction": True}}

    result = build_validation_evidence("HES6", depmap, "26-line set not representative, p=0.0049")

    assert result["available"] is True
    assert result["significant_after_fdr_correction"] is True
    assert result["representativeness_caveat"] == "26-line set not representative, p=0.0049"


def test_build_validation_evidence_marks_untested_candidate_explicitly():
    result = build_validation_evidence("ZNF706", {}, "caveat text")

    assert result["available"] is False
    assert "not among REG-002's DepMap-tested candidates" in result["reason"]
    assert "pvalue_fdr_adjusted" not in result


# --- build_stability_evidence ---

def test_build_stability_evidence_keeps_three_axes_fully_separate():
    seed_ranking = _ranking([("HES6", 0.5, 78, 12)])
    cc_ranking = _ranking([("HES6", 0.5, 78, 12)])
    excl_ranking = _ranking([("HES6", 0.3, 40, 18)])

    result = build_stability_evidence("HES6", baseline_rank=12, seed_ranking=seed_ranking, cell_cycle_ranking=cc_ranking, dominant_excl_ranking=excl_ranking)

    assert result["seed_stability"]["material_change"] is False
    assert result["cell_cycle_sensitivity"]["material_change"] is False
    assert result["dominant_dataset_composition_sensitivity"]["material_change"] is True
    assert result["dominant_dataset_composition_sensitivity"]["delta"] == 6
    # seed stability passing must never suppress or alter the composition-sensitivity result
    assert result["seed_stability"]["available"] is True
    assert "caveat" in result["dominant_dataset_composition_sensitivity"]


def test_build_stability_evidence_marks_missing_variant_ranking_as_unavailable_not_stable():
    seed_ranking = _ranking([("OTHER_GENE", 0.5, 78, 1)])
    cc_ranking = _ranking([("HES6", 0.5, 78, 12)])
    excl_ranking = _ranking([("HES6", 0.5, 78, 12)])

    result = build_stability_evidence("HES6", 12, seed_ranking, cc_ranking, excl_ranking)

    assert result["seed_stability"]["available"] is False
    assert "not present" in result["seed_stability"]["reason"]
    # must not default a missing axis to "stable"
    assert "material_change" not in result["seed_stability"]


@pytest.mark.parametrize("delta,expected", [(5, False), (6, True), (-5, False), (-6, True), (0, False)])
def test_material_change_threshold_boundary(delta, expected):
    baseline_rank = 10
    variant_rank = baseline_rank + delta
    ranking = _ranking([("G", 0.5, 10, variant_rank)])

    result = build_stability_evidence("G", baseline_rank, ranking, ranking, ranking)

    assert result["seed_stability"]["material_change"] is expected
    assert result["seed_stability"]["delta"] == delta


def test_material_change_threshold_constant_matches_project_convention():
    assert MATERIAL_CHANGE_RANK_THRESHOLD == 5


# --- build_technical_association_evidence ---

def test_build_technical_association_evidence_flags_when_any_covariate_crosses_threshold():
    depth = {"HES6": {"total_counts": {"spearman_rho": 0.417, "residually_depth_associated": True},
                       "complexity": {"spearman_rho": -0.1, "residually_depth_associated": False}}}

    result = build_technical_association_evidence("HES6", depth)

    assert result["available"] is True
    assert result["flagged"] is True
    assert "not proof of rank bias" in result["interpretation_note"]


def test_build_technical_association_evidence_missing_candidate():
    result = build_technical_association_evidence("UNKNOWN_GENE", {})
    assert result["available"] is False


# --- score_candidates_full_evidence ---

def test_score_candidates_full_evidence_integrates_all_tiers_for_contradictory_candidate():
    # HES6-like case: significant DepMap, seed-stable, but composition-sensitive -- contradictory evidence must all surface.
    discovery = [_discovery_entry("HES6", rank=12)]
    depmap = {"HES6": {"pvalue_fdr_adjusted": 1.3e-5, "significant_after_fdr_correction": True, "sclc_selectively_essential_direction": True}}
    seed_ranking = _ranking([("HES6", 0.5, 78, 12)])
    cc_ranking = _ranking([("HES6", 0.5, 78, 12)])
    excl_ranking = _ranking([("HES6", 0.3, 40, 18)])
    depth = {"HES6": {"total_counts": {"spearman_rho": 0.417, "residually_depth_associated": True}, "complexity": {"spearman_rho": -0.35, "residually_depth_associated": True}}}

    [result] = score_candidates_full_evidence(discovery, depmap, seed_ranking, cc_ranking, excl_ranking, depth, "not representative, p=0.0049")

    assert result["regulator"] == "HES6"
    assert result["is_dissociation_stress_gene"] is False
    assert result["validation_evidence"]["available"] is True
    assert result["stability_evidence"]["seed_stability"]["material_change"] is False
    assert result["stability_evidence"]["dominant_dataset_composition_sensitivity"]["material_change"] is True
    assert result["technical_association_evidence"]["flagged"] is True


def test_score_candidates_full_evidence_respects_top_n_and_order():
    discovery = [_discovery_entry("A", 1), _discovery_entry("B", 2), _discovery_entry("C", 3)]
    empty_ranking = _ranking([])

    results = score_candidates_full_evidence(discovery, {}, empty_ranking, empty_ranking, empty_ranking, {}, "caveat", top_n=2)

    assert [r["regulator"] for r in results] == ["A", "B"]


def test_score_candidates_full_evidence_rejects_empty_discovery_list():
    with pytest.raises(ValueError, match="empty"):
        score_candidates_full_evidence([], {}, _ranking([]), _ranking([]), _ranking([]), {}, "caveat")


def test_score_candidates_full_evidence_identifies_stress_genes_correctly():
    discovery = [_discovery_entry("FOS", 1), _discovery_entry("HES6", 12)]
    empty_ranking = _ranking([])

    results = score_candidates_full_evidence(discovery, {}, empty_ranking, empty_ranking, empty_ranking, {}, "caveat")

    by_gene = {r["regulator"]: r for r in results}
    assert by_gene["FOS"]["is_dissociation_stress_gene"] is True
    assert by_gene["HES6"]["is_dissociation_stress_gene"] is False
