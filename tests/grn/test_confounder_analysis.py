import pandas as pd
import pytest

from cellreset.grn.confounder_analysis import (
    STRESS_GENE_SET_BROAD, STRESS_GENE_SET_NARROW, exclude_regulators, exclude_targets,
)


def _network(rows):
    return pd.DataFrame(rows, columns=["TF", "target", "importance"])


def test_narrow_stress_set_is_a_subset_of_broad_stress_set():
    assert set(STRESS_GENE_SET_NARROW) <= set(STRESS_GENE_SET_BROAD)


def test_stress_sets_contain_the_phase4_named_core_genes():
    for gene in ("FOS", "JUN", "JUNB", "FOSB", "EGR1", "ATF3"):
        assert gene in STRESS_GENE_SET_NARROW
        assert gene in STRESS_GENE_SET_BROAD


def test_exclude_regulators_drops_only_matching_tf_rows():
    network = _network([("FOS", "G1", 0.5), ("HES6", "G1", 0.3), ("FOS", "G2", 0.2)])

    filtered, meta = exclude_regulators(network, {"FOS"})

    assert list(filtered["TF"]) == ["HES6"]
    assert meta["genes_actually_present_as_regulators"] == ["FOS"]
    assert meta["n_edges_removed"] == 2


def test_exclude_regulators_handles_genes_not_present_as_a_no_op():
    network = _network([("HES6", "G1", 0.3)])

    filtered, meta = exclude_regulators(network, {"FOS", "NOT_A_REAL_GENE"})

    assert len(filtered) == 1
    assert meta["genes_actually_present_as_regulators"] == []
    assert meta["genes_requested_but_not_regulators_in_this_network"] == ["FOS", "NOT_A_REAL_GENE"]
    assert meta["n_edges_removed"] == 0


def test_exclude_regulators_does_not_mutate_input():
    network = _network([("FOS", "G1", 0.5), ("HES6", "G1", 0.3)])
    original = network.copy()

    exclude_regulators(network, {"FOS"})

    pd.testing.assert_frame_equal(network, original)


def test_exclude_regulators_handles_empty_network():
    network = pd.DataFrame(columns=["TF", "target", "importance"])

    filtered, meta = exclude_regulators(network, {"FOS"})

    assert filtered.empty
    assert meta["n_edges_removed"] == 0


def test_exclude_targets_drops_only_matching_target_rows_and_tracks_target_counts():
    network = _network([("TF1", "FOS", 0.5), ("TF1", "HES6", 0.3), ("TF2", "FOS", 0.2)])

    filtered, meta = exclude_targets(network, {"FOS"})

    assert list(filtered["target"]) == ["HES6"]
    assert meta["n_targets_before"] == 2
    assert meta["n_targets_after"] == 1
    assert meta["n_edges_removed"] == 2


def test_exclude_targets_handles_genes_not_present_as_a_no_op():
    network = _network([("TF1", "HES6", 0.3)])

    filtered, meta = exclude_targets(network, {"FOS"})

    assert len(filtered) == 1
    assert meta["genes_requested_but_not_targets_in_this_network"] == ["FOS"]


def test_exclude_targets_does_not_mutate_input():
    network = _network([("TF1", "FOS", 0.5), ("TF1", "HES6", 0.3)])
    original = network.copy()

    exclude_targets(network, {"FOS"})

    pd.testing.assert_frame_equal(network, original)


def test_exclude_functions_reject_missing_columns():
    bad = pd.DataFrame({"regulator": ["TF1"], "gene": ["G1"], "score": [0.5]})

    with pytest.raises(ValueError):
        exclude_regulators(bad, {"FOS"})
    with pytest.raises(ValueError):
        exclude_targets(bad, {"FOS"})


def test_exclude_regulators_is_reproducible():
    network = _network([("FOS", "G1", 0.5), ("HES6", "G1", 0.3)])

    filtered_1, _ = exclude_regulators(network, {"FOS"})
    filtered_2, _ = exclude_regulators(network, {"FOS"})

    pd.testing.assert_frame_equal(filtered_1, filtered_2)
