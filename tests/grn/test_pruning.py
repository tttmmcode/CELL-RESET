import numpy as np
import pandas as pd
import pytest

from cellreset.grn.exceptions import PruningError
from cellreset.grn.pruning import prune_percentile_per_target, prune_top_k_per_target
from cellreset.grn.types import PruningConfig


def _network(rows):
    return pd.DataFrame(rows, columns=["TF", "target", "importance"])


def test_prune_top_k_keeps_only_the_top_k_regulators_per_target():
    network = _network([
        ("TF1", "G1", 0.9), ("TF2", "G1", 0.5), ("TF3", "G1", 0.1),
        ("TF1", "G2", 0.2), ("TF2", "G2", 0.8),
    ])

    pruned, meta = prune_top_k_per_target(network, PruningConfig(top_k_per_target=2))

    g1_tfs = set(pruned.loc[pruned["target"] == "G1", "TF"])
    assert g1_tfs == {"TF1", "TF2"}  # TF3 (lowest for G1) dropped
    assert set(pruned.loc[pruned["target"] == "G2", "TF"]) == {"TF1", "TF2"}  # both kept, only 2 existed
    assert meta["n_edges_before_pruning"] == 5
    assert meta["n_edges_after_pruning"] == 4
    assert meta["method"] == "top_k_per_target"
    assert meta["top_k_per_target"] == 2


def test_prune_top_k_ties_are_broken_deterministically_by_tf_name():
    network = _network([
        ("TF_B", "G1", 0.5), ("TF_A", "G1", 0.5), ("TF_C", "G1", 0.5),
    ])

    pruned_1, _ = prune_top_k_per_target(network, PruningConfig(top_k_per_target=2))
    pruned_2, _ = prune_top_k_per_target(network.sample(frac=1.0, random_state=42), PruningConfig(top_k_per_target=2))

    assert set(pruned_1["TF"]) == {"TF_A", "TF_B"}  # alphabetically-first 2 of the 3-way tie
    assert set(pruned_1["TF"]) == set(pruned_2["TF"])  # independent of input row order


def test_prune_top_k_is_reproducible_across_repeated_calls():
    network = _network([(f"TF{i}", "G1", float(i)) for i in range(10)])

    pruned_1, meta_1 = prune_top_k_per_target(network, PruningConfig(top_k_per_target=3))
    pruned_2, meta_2 = prune_top_k_per_target(network, PruningConfig(top_k_per_target=3))

    pd.testing.assert_frame_equal(pruned_1, pruned_2)
    assert meta_1["n_edges_after_pruning"] == meta_2["n_edges_after_pruning"] == 3


def test_prune_top_k_drops_self_edges():
    network = _network([("TF1", "TF1", 0.9), ("TF1", "G1", 0.3), ("TF2", "G1", 0.2)])

    pruned, meta = prune_top_k_per_target(network, PruningConfig(top_k_per_target=5))

    assert not ((pruned["TF"] == pruned["target"]).any())
    assert meta["input_cleaning"]["n_self_edges_removed"] == 1


def test_prune_top_k_drops_duplicate_tf_target_pairs_keeping_max_importance():
    network = _network([("TF1", "G1", 0.2), ("TF1", "G1", 0.9), ("TF2", "G1", 0.1)])

    pruned, meta = prune_top_k_per_target(network, PruningConfig(top_k_per_target=5))

    tf1_rows = pruned.loc[pruned["TF"] == "TF1"]
    assert len(tf1_rows) == 1
    assert tf1_rows["importance"].iloc[0] == pytest.approx(0.9)
    assert meta["input_cleaning"]["n_duplicate_tf_target_pairs_removed"] == 1


def test_prune_top_k_drops_non_finite_and_missing_weights():
    network = _network([
        ("TF1", "G1", np.nan), ("TF2", "G1", np.inf), ("TF3", "G1", -np.inf), ("TF4", "G1", 0.5),
    ])

    pruned, meta = prune_top_k_per_target(network, PruningConfig(top_k_per_target=5))

    assert list(pruned["TF"]) == ["TF4"]
    assert meta["input_cleaning"]["n_non_finite_or_missing_removed"] == 3


def test_prune_top_k_handles_empty_network_without_crashing():
    network = pd.DataFrame(columns=["TF", "target", "importance"])

    pruned, meta = prune_top_k_per_target(network, PruningConfig(top_k_per_target=10))

    assert pruned.empty
    assert meta["n_edges_before_pruning"] == 0
    assert "warning" in meta


def test_prune_top_k_rejects_non_positive_k():
    network = _network([("TF1", "G1", 0.5)])

    with pytest.raises(PruningError):
        prune_top_k_per_target(network, PruningConfig(top_k_per_target=0))


def test_prune_top_k_rejects_missing_columns():
    network = pd.DataFrame({"regulator": ["TF1"], "gene": ["G1"], "score": [0.5]})

    with pytest.raises(PruningError):
        prune_top_k_per_target(network)


def test_prune_top_k_reports_regulators_dropped_entirely():
    # TF_weak is never in anyone's top-1 -- should be fully absent after pruning, not just reduced.
    network = _network([
        ("TF_strong", "G1", 0.9), ("TF_weak", "G1", 0.1),
        ("TF_strong", "G2", 0.9), ("TF_weak", "G2", 0.1),
    ])

    pruned, meta = prune_top_k_per_target(network, PruningConfig(top_k_per_target=1))

    assert "TF_weak" not in set(pruned["TF"])
    assert meta["regulators_dropped_entirely"] == ["TF_weak"]
    assert meta["n_unique_regulators_before"] == 2
    assert meta["n_unique_regulators_after"] == 1


def test_prune_top_k_k_larger_than_available_keeps_all_without_padding():
    network = _network([("TF1", "G1", 0.9), ("TF2", "G1", 0.1)])

    pruned, meta = prune_top_k_per_target(network, PruningConfig(top_k_per_target=100))

    assert len(pruned) == 2
    assert meta["n_edges_after_pruning"] == 2


def test_prune_percentile_per_target_varies_retained_count_by_target_distribution():
    # G1's importances are tightly clustered (nothing clears a high percentile threshold
    # except the single max); G2's are spread out.
    network = _network([
        ("TF1", "G1", 0.34), ("TF2", "G1", 0.33), ("TF3", "G1", 0.33),
        ("TF1", "G2", 0.9), ("TF2", "G2", 0.05), ("TF3", "G2", 0.05),
    ])

    pruned, meta = prune_percentile_per_target(network, percentile=90.0)

    assert meta["method"] == "percentile_per_target"
    assert set(pruned.loc[pruned["target"] == "G2", "TF"]) == {"TF1"}


def test_prune_percentile_per_target_rejects_out_of_range_percentile():
    network = _network([("TF1", "G1", 0.5)])

    with pytest.raises(PruningError):
        prune_percentile_per_target(network, percentile=150.0)
