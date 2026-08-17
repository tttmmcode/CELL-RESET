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
