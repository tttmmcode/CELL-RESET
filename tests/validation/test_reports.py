from cellreset.validation.reports import build_validation_report


def test_build_validation_report_summary_counts_pseudobulk_comparisons_correctly():
    # Regression test: comparisons are nested as {"stats": {...}, ...} --
    # the summary must look at comparison["stats"]["skipped"], not
    # comparison["skipped"] (that key doesn't exist at the top level and
    # previously made every comparison miscount as skipped).
    pseudobulk = {
        "comparisons": {
            "a_vs_b": {"stats": {"skipped": False}, "top_up_in_focal": ["GENE1"]},
            "c_vs_d": {"stats": {"skipped": False}, "top_up_in_focal": []},
            "e_vs_f": {"stats": {"skipped": True, "reason": "too few replicates"}},
        }
    }

    report = build_validation_report(
        circularity={"focal_cluster_survives_all_variants": True},
        sensitivity={},
        pseudobulk=pseudobulk,
        tf_coverage={"n_tfs_total": 100, "sclc_priority_tfs_missing_from_integrated": []},
        depmap={"n_sclc_lines_with_crispr_data": 10},
        runtime_seconds=1.0,
    )

    assert report["summary"]["n_pseudobulk_comparisons_run"] == 2
    assert report["summary"]["n_pseudobulk_comparisons_skipped"] == 1
