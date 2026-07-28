import numpy as np

from cellreset.preprocessing.hvg import select_hvgs
from cellreset.preprocessing.normalization import normalize
from cellreset.preprocessing.types import HVGConfig

from .conftest import make_synthetic_adata


def test_select_hvgs_flags_subset_without_dropping_genes():
    adata = make_synthetic_adata(n_cells=200, n_genes=300, seed=1)
    normalized, _ = normalize(adata)

    result, stats = select_hvgs(normalized, HVGConfig(n_top_genes=50, batch_key=None))

    assert result.n_vars == 300  # no genes physically dropped
    assert "highly_variable" in result.var.columns
    assert result.var["highly_variable"].sum() == stats["n_highly_variable"]
    assert stats["n_highly_variable"] <= 50


def test_select_hvgs_never_mutates_input():
    adata = make_synthetic_adata(n_cells=200, n_genes=300, seed=1)
    normalized, _ = normalize(adata)

    assert "highly_variable" not in normalized.var.columns

    select_hvgs(normalized, HVGConfig(n_top_genes=50, batch_key=None))

    assert "highly_variable" not in normalized.var.columns  # input untouched


def test_select_hvgs_caps_n_top_genes_at_available_gene_count():
    adata = make_synthetic_adata(n_cells=100, n_genes=20, seed=2)
    normalized, _ = normalize(adata)

    _, stats = select_hvgs(normalized, HVGConfig(n_top_genes=5000, batch_key=None))

    assert stats["n_top_genes_requested"] == 20
