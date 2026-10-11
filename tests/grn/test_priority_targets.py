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


def test_build_priority_target_genes_exposes_distinct_gene_sets_by_source(tmp_path, monkeypatch):
    # DEF-034: candidate scoring must be able to pull DE-specific and
    # trajectory-specific evidence genes SEPARATELY, not only the
    # fully-merged panel -- otherwise "independent" evidence checks
    # collapse into the same set passed twice.
    monkeypatch.setattr("cellreset.grn.priority_targets.RESULTS_DIR", tmp_path)

    genes, provenance = build_priority_target_genes()

    assert "gene_sets_by_source" in provenance
    assert provenance["gene_sets_by_source"]["existing_literature_marker_panels"]
    assert "cluster5_vs_7_pseudobulk_de_top" not in provenance["gene_sets_by_source"]
    for source_name, source_genes in provenance["gene_sets_by_source"].items():
        assert source_genes == sorted(set(source_genes)), f"{source_name} not sorted/deduplicated"
        assert set(source_genes) <= set(genes)
