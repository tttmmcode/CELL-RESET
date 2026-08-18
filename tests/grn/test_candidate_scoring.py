import pandas as pd

from cellreset.grn.candidate_scoring import score_candidates
from cellreset.grn.network_qc import summarize_network


def test_score_candidates_reports_transparent_components_and_no_fabricated_validation():
    network = pd.DataFrame({
        "TF": ["TF1", "TF1", "TF2"],
        "target": ["G1", "G2", "G3"],
        "importance": [0.9, 0.5, 0.2],
    })
    qc = summarize_network(network, top_n=5)

    candidates = score_candidates(
        network, qc,
        de_evidence_genes={"G1"}, trajectory_evidence_genes={"G2"},
        sclc_priority_tfs={"TF1"}, top_n=5,
    )

    tf1 = next(c for c in candidates if c["regulator"] == "TF1")
    assert tf1["independent_de_evidence"]["n_targets_overlapping_de_hits"] == 1
    assert tf1["independent_trajectory_evidence"]["n_targets_overlapping_trajectory_genes"] == 1
    assert tf1["is_named_sclc_priority_tf"] is True
    # Must not fabricate scores that were never computed.
    assert tf1["validation_score"] is None
    assert tf1["stability_score"] is None
    assert "not validated" in tf1["tier"].lower()
