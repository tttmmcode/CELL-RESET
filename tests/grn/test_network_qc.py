import pandas as pd

from cellreset.grn.network_qc import summarize_network


def test_summarize_network_empty():
    stats = summarize_network(pd.DataFrame(columns=["TF", "target", "importance"]))
    assert stats["n_edges"] == 0


def test_summarize_network_computes_expected_statistics():
    network = pd.DataFrame({
        "TF": ["TF1", "TF1", "TF2", "TF2", "TF2"],
        "target": ["G1", "G2", "G1", "G3", "G4"],
        "importance": [0.5, 0.3, 0.9, 0.1, 0.2],
    })

    stats = summarize_network(network, top_n=2)

    assert stats["n_edges"] == 5
    assert stats["n_unique_regulators"] == 2
    assert stats["n_unique_targets"] == 4
    assert stats["regulator_out_degree_distribution"]["max"] == 3  # TF2 -> G1,G3,G4

    top = stats["top_regulators_by_summed_importance"]
    assert top[0]["TF"] == "TF2"  # 0.9+0.1+0.2 = 1.2 > TF1's 0.8
    assert top[0]["n_targets"] == 3
