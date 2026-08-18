from cellreset.grn.priority_targets import build_priority_target_genes


def test_build_priority_target_genes_falls_back_gracefully_without_reports(tmp_path, monkeypatch):
    # Point RESULTS_DIR-derived paths at an empty tmp dir so neither
    # cluster5_vs_cluster7.json nor trajectory_report.json exist --
    # must still return the literature-panel genes, not crash.
    monkeypatch.setattr("cellreset.grn.priority_targets.RESULTS_DIR", tmp_path)

    genes, provenance = build_priority_target_genes()

    assert len(genes) > 0
    assert provenance["n_genes_per_source"]["existing_literature_marker_panels"] > 0
    assert "cluster5_vs_7_top30_markers" not in provenance["n_genes_per_source"]
    assert genes == sorted(set(genes))
