import numpy as np
import pytest

from cellreset.annotation.markers import rank_group_markers
from cellreset.annotation.exceptions import MarkerAnalysisError
from cellreset.annotation.types import MarkerAnalysisConfig

from .conftest import make_integrated_adata


def test_rank_group_markers_finds_the_planted_marker_gene():
    adata = make_integrated_adata(n_cells=200, n_genes=60)
    group_a = np.arange(0, 100)
    group_b = np.arange(100, 200)
    adata.obs["test_group"] = ["A"] * 100 + ["B"] * 100

    # Plant a strong, unambiguous marker for group A on the log-normalized X.
    X = adata.X.toarray()
    X[group_a, 0] = 5.0
    X[group_b, 0] = 0.0
    import scipy.sparse as sp
    adata.X = sp.csr_matrix(X)

    adata, stats = rank_group_markers(adata, "test_group", MarkerAnalysisConfig(n_genes=10, min_log2fc=0.5))

    assert stats["n_groups"] == 2
    top_genes_a = [m["gene"] for m in stats["marker_tables"]["A"]]
    assert "GENE0" in top_genes_a
    assert f"rank_genes_test_group" in adata.uns


def test_rank_group_markers_raises_with_fewer_than_two_groups():
    adata = make_integrated_adata(n_cells=30)
    adata.obs["single_group"] = "only_one"

    with pytest.raises(MarkerAnalysisError):
        rank_group_markers(adata, "single_group")


def test_rank_group_markers_raises_on_missing_column():
    adata = make_integrated_adata(n_cells=30)

    with pytest.raises(MarkerAnalysisError):
        rank_group_markers(adata, "does_not_exist")
