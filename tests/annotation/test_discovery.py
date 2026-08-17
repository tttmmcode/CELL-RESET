import numpy as np
import pytest

from cellreset.annotation.discovery import synthesize_biological_findings
from cellreset.annotation.exceptions import AnnotationError

from .conftest import make_integrated_adata


def _fully_annotated(adata):
    n = adata.n_obs
    rng = np.random.default_rng(3)

    adata.obs["leiden"] = np.where(np.arange(n) < n // 2, "0", "1")
    adata.obs["is_malignant"] = True
    adata.obs["cell_type"] = "malignant_NE_tumor"
    # Cluster "1" is enriched for hybrid/NE_indeterminate + high resistance +
    # drug exposure -- should be the top-priority cluster.
    subtype = np.where(adata.obs["leiden"] == "1", "NE_indeterminate", "SCLC-A")
    adata.obs["sclc_subtype"] = subtype
    resistance_score = np.where(adata.obs["leiden"] == "1", rng.normal(2.0, 0.3, n), rng.normal(0.0, 0.3, n))
    adata.obs["resistance_score"] = resistance_score
    adata.obs["resistance_class"] = np.where(resistance_score > 1.0, "resistant_like", "intermediate")
    adata.obs["treatment_class"] = np.where(adata.obs["leiden"] == "1", "drug_exposed", "treatment_naive")
    adata.obs["cell_line"] = "SC_TEST"
    adata.obs["slfn11_expression"] = rng.normal(1.0, 0.1, n)
    return adata


def test_synthesize_biological_findings_ranks_the_planted_interesting_cluster_first():
    adata = make_integrated_adata(n_cells=100)
    adata = _fully_annotated(adata)

    result = synthesize_biological_findings(adata)

    assert result["priority_ranking"][0] == "1"
    assert "1" in result["findings"]["most_biologically_interesting_populations"]
    assert isinstance(result["findings"]["single_most_important_finding"], str)
    assert "Cluster 1" in result["findings"]["single_most_important_finding"]


def test_synthesize_biological_findings_raises_on_missing_columns():
    adata = make_integrated_adata(n_cells=30)

    with pytest.raises(AnnotationError):
        synthesize_biological_findings(adata)


def test_mean_resistance_score_excludes_non_malignant_cells():
    # Regression test for a real bug found during the Phase 3 rigor
    # audit: on real data, a cluster's headline mean_resistance_score
    # was computed over ALL cells in the cluster (including
    # myeloid/T-cell/fibroblast/unclassified cells sharing that Leiden
    # cluster), inconsistent with subtype_composition (already
    # malignant-only in the same function) and with resistance.py's own
    # convention that resistance is a tumor-cell-only concept. Plant a
    # cluster that is mostly non-malignant cells with a very different
    # (much higher) resistance score than its malignant minority, and
    # verify the reported mean_resistance_score reflects only the
    # malignant minority, not the non-malignant majority.
    adata = make_integrated_adata(n_cells=200)
    rng = np.random.default_rng(11)

    adata.obs["leiden"] = "0"
    # 80% non-malignant with a very high resistance_score, 20% malignant
    # with a modest resistance_score -- the two must not be pooled.
    is_malignant = np.arange(200) >= 160
    adata.obs["is_malignant"] = is_malignant
    adata.obs["cell_type"] = np.where(is_malignant, "malignant_NE_tumor", "myeloid")
    adata.obs["sclc_subtype"] = np.where(is_malignant, "SCLC-A", "non_malignant")
    resistance_score = np.where(is_malignant, rng.normal(0.5, 0.05, 200), rng.normal(5.0, 0.05, 200))
    adata.obs["resistance_score"] = resistance_score
    adata.obs["resistance_class"] = np.where(is_malignant, "intermediate", "non_malignant")
    adata.obs["treatment_class"] = "treatment_naive"
    adata.obs["cell_line"] = "SC_TEST"
    adata.obs["slfn11_expression"] = rng.normal(1.0, 0.1, 200)

    result = synthesize_biological_findings(adata)
    row = next(r for r in result["cluster_summary"] if r["cluster"] == "0")

    assert row["mean_resistance_score"] == pytest.approx(0.5, abs=0.1)  # malignant-only, NOT pooled with the 5.0 majority
    assert row["mean_resistance_score_all_cells"] > 3.0  # the (now non-headline) all-cells figure is still reported
