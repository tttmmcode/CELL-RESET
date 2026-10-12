import pandas as pd
import pytest

from cellreset.grn.ranking_comparison import compare_rankings, full_regulator_ranking, regulator_detail


def _network(rows):
    return pd.DataFrame(rows, columns=["TF", "target", "importance"])


def test_full_regulator_ranking_orders_by_summed_importance_descending():
    network = _network([
        ("TF1", "G1", 0.9), ("TF1", "G2", 0.1),
        ("TF2", "G1", 0.05), ("TF2", "G2", 0.05),
    ])

    ranking = full_regulator_ranking(network)

    assert list(ranking["TF"]) == ["TF1", "TF2"]
    assert list(ranking["rank"]) == [1, 2]
    assert ranking.loc[ranking["TF"] == "TF1", "summed_importance"].iloc[0] == pytest.approx(1.0)
    assert ranking.loc[ranking["TF"] == "TF1", "n_targets"].iloc[0] == 2


def test_full_regulator_ranking_breaks_ties_by_tf_name():
    network = _network([("TF_B", "G1", 0.5), ("TF_A", "G1", 0.5)])

    ranking = full_regulator_ranking(network)

    assert list(ranking["TF"]) == ["TF_A", "TF_B"]


def test_full_regulator_ranking_handles_duplicate_tf_target_rows_by_summing():
    # Documented behavior, not a bug: this function does not deduplicate.
    network = _network([("TF1", "G1", 0.3), ("TF1", "G1", 0.3)])

    ranking = full_regulator_ranking(network)

    assert ranking.loc[ranking["TF"] == "TF1", "summed_importance"].iloc[0] == pytest.approx(0.6)


def test_full_regulator_ranking_empty_network_returns_empty_frame():
    network = pd.DataFrame(columns=["TF", "target", "importance"])

    ranking = full_regulator_ranking(network)

    assert ranking.empty
    assert list(ranking.columns) == ["TF", "summed_importance", "n_targets", "rank"]


def test_full_regulator_ranking_rejects_missing_columns():
    with pytest.raises(ValueError):
        full_regulator_ranking(pd.DataFrame({"regulator": ["TF1"], "gene": ["G1"], "score": [0.5]}))


def test_full_regulator_ranking_does_not_mutate_input():
    network = _network([("TF1", "G1", 0.5), ("TF2", "G1", 0.3)])
    original = network.copy()

    full_regulator_ranking(network)

    pd.testing.assert_frame_equal(network, original)


def test_full_regulator_ranking_is_reproducible():
    network = _network([(f"TF{i}", "G1", float(10 - i)) for i in range(10)])

    r1 = full_regulator_ranking(network)
    r2 = full_regulator_ranking(network)

    pd.testing.assert_frame_equal(r1, r2)


def test_compare_rankings_common_universe_and_overlap_with_explicit_denominator():
    ranking_a = full_regulator_ranking(_network([
        ("TF1", "G1", 0.9), ("TF2", "G1", 0.5), ("TF3", "G1", 0.1),
    ]))
    ranking_b = full_regulator_ranking(_network([
        ("TF1", "G1", 0.2), ("TF2", "G1", 0.9), ("TF4", "G1", 0.5),
    ]))

    result = compare_rankings(ranking_a, ranking_b, top_n=2)

    assert result["top_n_denominator"] == 2
    assert result["n_regulators_common"] == 2  # TF1, TF2
    assert result["n_regulators_only_in_a"] == 1  # TF3
    assert result["n_regulators_only_in_b"] == 1  # TF4
    # top-2 of A: TF1, TF2. top-2 of B: TF2, TF4. overlap = {TF2} = 1, denominator = 2.
    assert result["top_n_overlap_count"] == 1
    assert result["top_n_overlap_fraction_of_denominator"] == pytest.approx(0.5)
    assert result["top_n_dropped_from_a_to_b"] == ["TF1"]
    assert result["top_n_newly_entered_in_b"] == ["TF4"]


def test_compare_rankings_identical_rankings_give_perfect_correlation():
    ranking = full_regulator_ranking(_network([
        ("TF1", "G1", 0.9), ("TF2", "G1", 0.5), ("TF3", "G1", 0.1), ("TF4", "G1", 0.05),
    ]))

    result = compare_rankings(ranking, ranking, top_n=3)

    assert result["spearman_rho_common_universe"] == pytest.approx(1.0)
    assert result["top_n_overlap_fraction_of_denominator"] == pytest.approx(1.0)


def test_compare_rankings_handles_empty_rankings_without_crashing():
    empty = full_regulator_ranking(pd.DataFrame(columns=["TF", "target", "importance"]))
    non_empty = full_regulator_ranking(_network([("TF1", "G1", 0.5)]))

    result = compare_rankings(empty, non_empty, top_n=5)

    assert result["n_regulators_common"] == 0
    assert result["spearman_rho_common_universe"] is None


def test_compare_rankings_handles_no_common_regulators():
    ranking_a = full_regulator_ranking(_network([("TF1", "G1", 0.5)]))
    ranking_b = full_regulator_ranking(_network([("TF2", "G1", 0.5)]))

    result = compare_rankings(ranking_a, ranking_b, top_n=5)

    assert result["n_regulators_common"] == 0
    assert result["spearman_rho_common_universe"] is None
    assert result["top_n_overlap_count"] == 0


def test_compare_rankings_rejects_non_positive_top_n():
    ranking = full_regulator_ranking(_network([("TF1", "G1", 0.5)]))

    with pytest.raises(ValueError):
        compare_rankings(ranking, ranking, top_n=0)


def test_compare_rankings_does_not_mutate_inputs():
    ranking_a = full_regulator_ranking(_network([("TF1", "G1", 0.9), ("TF2", "G1", 0.1)]))
    ranking_b = full_regulator_ranking(_network([("TF1", "G1", 0.1), ("TF2", "G1", 0.9)]))
    copy_a, copy_b = ranking_a.copy(), ranking_b.copy()

    compare_rankings(ranking_a, ranking_b, top_n=2)

    pd.testing.assert_frame_equal(ranking_a, copy_a)
    pd.testing.assert_frame_equal(ranking_b, copy_b)


def test_regulator_detail_returns_none_for_missing_gene():
    ranking = full_regulator_ranking(_network([("TF1", "G1", 0.5)]))

    assert regulator_detail(ranking, "NOT_PRESENT") is None


def test_regulator_detail_returns_rank_and_score_for_present_gene():
    ranking = full_regulator_ranking(_network([("TF1", "G1", 0.9), ("TF2", "G1", 0.1)]))

    detail = regulator_detail(ranking, "TF1")

    assert detail == {"rank": 1, "summed_importance": pytest.approx(0.9), "n_targets": 1}
