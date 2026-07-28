import numpy as np
import pytest

from cellreset.preprocessing.normalization import normalize, scale
from cellreset.preprocessing.exceptions import NormalizationError
from cellreset.preprocessing.types import NormalizationConfig

from .conftest import make_synthetic_adata


def test_normalize_never_mutates_input():
    adata = make_synthetic_adata(n_cells=50, n_genes=40)
    original_sum = float(np.asarray(adata.X.sum()))

    normalize(adata)

    assert float(np.asarray(adata.X.sum())) == original_sum  # input untouched


def test_normalize_preserves_raw_counts_in_layer():
    adata = make_synthetic_adata(n_cells=50, n_genes=40)
    raw_sum = float(np.asarray(adata.X.sum()))

    normalized, stats = normalize(adata)

    assert "counts" in normalized.layers
    assert float(np.asarray(normalized.layers["counts"].sum())) == raw_sum
    assert stats["raw_counts_preserved"] is True


def test_normalize_changes_x_via_normalize_total_and_log1p():
    adata = make_synthetic_adata(n_cells=50, n_genes=40)

    normalized, _ = normalize(adata, NormalizationConfig(target_sum=1e4, log_transform=True))

    # log1p'd, normalized data should differ from raw counts.
    assert not np.allclose(
        np.asarray(normalized.X.todense()),
        np.asarray(normalized.layers["counts"].todense()),
    )


def test_normalize_zero_cells_raises():
    import anndata as ad
    import scipy.sparse as sp

    adata = ad.AnnData(X=sp.csr_matrix((0, 5)))

    with pytest.raises(NormalizationError):
        normalize(adata)


def test_scale_returns_new_object_clipped_at_max_value_and_does_not_mutate_input():
    adata = make_synthetic_adata(n_cells=50, n_genes=40, lam=20.0)  # high counts -> real variance
    normalized, _ = normalize(adata)
    normalized_X_before = np.asarray(normalized.X.todense())

    scaled = scale(normalized, NormalizationConfig(max_value=1.0))

    assert np.asarray(scaled.X).max() <= 1.0 + 1e-6
    # scale() must not mutate its input -- normalized.X (still sparse,
    # log1p'd, unscaled) must be unchanged after the call.
    assert np.array_equal(np.asarray(normalized.X.todense()), normalized_X_before)
