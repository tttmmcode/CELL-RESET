import pytest

import cellreset.validation.cluster_comparison as cluster_comparison
from cellreset.validation.cluster_comparison import compare_two_clusters, leave_one_sample_out_sensitivity
from cellreset.validation.exceptions import PseudobulkError, ValidationError

from .conftest import annotated_fixture  # noqa: F401


def _two_real_clusters(adata):
    clusters = sorted(adata.obs["leiden"].astype(str).unique(), key=lambda c: int(c) if c.isdigit() else c)
    if len(clusters) < 2:
        pytest.skip("Fixture produced <2 clusters")
    return clusters[0], clusters[1]


def test_compare_two_clusters_returns_evidence_tagged_fields(annotated_fixture):
    adata = annotated_fixture["adata"]
    a, b = _two_real_clusters(adata)

    result = compare_two_clusters(adata, a, b)

    assert result["cluster_a"] == a and result["cluster_b"] == b
    for cl in (a, b):
        row = result["per_cluster"][cl]
        for field_name in ("n_cells", "malignant_fraction", "resistance_score_malignant_only", "dissociation_stress_score_all_cells"):
            assert "value" in row[field_name] and "evidence" in row[field_name]

    # The synthetic fixture's genes are named GENE0..GENEn, not real
    # symbols, so the dissociation/HR/cell-cycle panels legitimately have
    # zero overlap here -- confirm that's handled gracefully (empty panel
    # list, not a crash), rather than assuming real-gene availability.
    assert result["extra_panels_used"]["dissociation_stress_markers"] == []
    assert "score_dissociation_stress" not in adata.obs.columns


def test_compare_two_clusters_raises_on_unknown_cluster(annotated_fixture):
    adata = annotated_fixture["adata"]
    with pytest.raises(ValidationError):
        compare_two_clusters(adata, "does_not_exist", "0")


def test_compare_two_clusters_pseudobulk_error_is_caught_and_reported(annotated_fixture, monkeypatch):
    """STAT-005/DEF-025: a documented, expected PseudobulkError must still be
    caught and reported as pseudobulk_comparison['error'], not propagate."""
    adata = annotated_fixture["adata"]
    a, b = _two_real_clusters(adata)

    def _raise_pseudobulk_error(*args, **kwargs):
        raise PseudobulkError("too few replicates for this cluster pair")

    monkeypatch.setattr(cluster_comparison, "build_pseudobulk", _raise_pseudobulk_error)

    result = compare_two_clusters(adata, a, b)

    assert result["pseudobulk_comparison"]["error_type"] == "PseudobulkError"
    assert "too few replicates" in result["pseudobulk_comparison"]["error"]


def test_compare_two_clusters_unexpected_bug_propagates_not_silently_caught(annotated_fixture, monkeypatch):
    """STAT-005/DEF-025 regression: narrowing from a bare `except Exception`
    means a genuine bug (not a documented pseudobulk failure mode) must raise,
    not be silently reported as if the comparison were merely skipped."""
    adata = annotated_fixture["adata"]
    a, b = _two_real_clusters(adata)

    def _raise_unexpected_bug(*args, **kwargs):
        raise AttributeError("simulated unrelated programming bug, not a pseudobulk-specific failure")

    monkeypatch.setattr(cluster_comparison, "build_pseudobulk", _raise_unexpected_bug)

    with pytest.raises(AttributeError, match="simulated unrelated programming bug"):
        compare_two_clusters(adata, a, b)


def test_leave_one_sample_out_sensitivity_structure(annotated_fixture):
    adata = annotated_fixture["adata"]
    a, _ = _two_real_clusters(adata)

    result = leave_one_sample_out_sensitivity(adata, a)

    assert result["cluster"] == a
    assert isinstance(result["max_abs_delta"], float)
    assert isinstance(result["single_sample_driven"], bool)
    assert len(result["leave_one_out"]) <= result["n_contributing_datasets"]


def test_leave_one_sample_out_flags_single_sample_driven_signal():
    # Construct a directly-controlled scenario: a cluster's malignant
    # resistance signal comes almost entirely from ONE dataset with an
    # extreme score -- removing it must collapse the mean.
    import numpy as np
    import pandas as pd
    import anndata as ad

    n = 60
    obs = pd.DataFrame({
        "leiden": ["X"] * n,
        "is_malignant": [True] * n,
        "dataset_name": ["ds_outlier"] * 5 + [f"ds_normal_{i}" for i in range(55)],
        "resistance_score": [10.0] * 5 + list(np.random.default_rng(0).normal(0.0, 0.1, 55)),
    })
    adata = ad.AnnData(X=np.zeros((n, 1), dtype=np.float32), obs=obs)

    result = leave_one_sample_out_sensitivity(adata, "X")
    outlier_row = next(r for r in result["leave_one_out"] if r["excluded_dataset"] == "ds_outlier")

    assert result["single_sample_driven"] is True
    assert abs(outlier_row["delta_from_full"]) > 0.5
