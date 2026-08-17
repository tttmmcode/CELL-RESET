import numpy as np

from cellreset.annotation.verification import verify_integrated_dataset

from .conftest import make_integrated_adata


def test_verify_integrated_dataset_passes_on_valid_input():
    adata = make_integrated_adata()
    result = verify_integrated_dataset(adata)

    assert result["is_valid"] is True
    assert result["errors"] == []
    assert result["checks"]["n_cells"] == adata.n_obs
    assert result["checks"]["n_datasets"] == 3


def test_verify_integrated_dataset_flags_missing_harmony_embedding():
    adata = make_integrated_adata()
    del adata.obsm["X_pca_harmony"]

    result = verify_integrated_dataset(adata)

    assert result["is_valid"] is False
    assert any("X_pca_harmony" in e for e in result["errors"])


def test_verify_integrated_dataset_flags_missing_raw_counts_layer():
    adata = make_integrated_adata()
    del adata.layers["counts"]

    result = verify_integrated_dataset(adata)

    assert result["is_valid"] is False
    assert any("counts" in e for e in result["errors"])


def test_verify_integrated_dataset_flags_nan_in_X():
    adata = make_integrated_adata()
    X = adata.X.toarray()
    X[0, 0] = np.nan
    import scipy.sparse as sp
    adata.X = sp.csr_matrix(X)

    result = verify_integrated_dataset(adata)

    assert result["is_valid"] is False
    assert any("NaN" in e for e in result["errors"])


def test_verify_integrated_dataset_flags_harmony_identical_to_pca_with_multiple_batches():
    adata = make_integrated_adata(n_datasets=3)
    adata.obsm["X_pca_harmony"] = adata.obsm["X_pca"].copy()

    result = verify_integrated_dataset(adata)

    assert result["is_valid"] is False
    assert any("does not appear to have run" in e for e in result["errors"])


def test_verify_integrated_dataset_flags_zero_hvgs():
    adata = make_integrated_adata()
    adata.var["highly_variable"] = False

    result = verify_integrated_dataset(adata)

    assert result["is_valid"] is False
    assert any("variable" in e for e in result["errors"])
