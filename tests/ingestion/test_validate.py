import numpy as np
import pytest
from scipy import sparse

from cellreset.ingestion.validate import (
    validate_dataset,
    validate_matrix_basic,
    validate_duplicates,
    validate_constant_features,
    validate_shape,
    validate_anndata,
)


def test_validate_dataset_clean_matrix():
    matrix = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])

    report = validate_dataset("test", matrix)

    assert report.is_valid is True
    assert report.n_cells == 3
    assert report.n_genes == 2
    assert report.errors == []


def test_validate_dataset_flags_infinite_values():
    matrix = np.array([[1.0, np.inf], [3.0, 4.0]])

    report = validate_dataset("test", matrix)

    assert report.is_valid is False
    assert any("Infinite" in e for e in report.errors)


def test_validate_dataset_flags_nan_values():
    # Regression test: validate_matrix_basic() computed nan_values but
    # validate_dataset() never checked it, unlike negative_values/inf_values
    # -- a matrix with explicit NaNs silently passed validation.
    matrix = np.array([[1.0, np.nan], [3.0, 4.0]])

    report = validate_dataset("test", matrix)

    assert report.is_valid is False
    assert any("NaN" in e for e in report.errors)


def test_validate_dataset_flags_nan_in_sparse_matrix():
    matrix = sparse.csr_matrix(np.array([[1.0, 0.0], [0.0, 4.0]]))
    matrix.data[0] = np.nan  # inject an explicit NaN into stored values

    report = validate_dataset("test", matrix)

    assert report.is_valid is False
    assert any("NaN" in e for e in report.errors)


def test_validate_dataset_strict_raises_on_error():
    matrix = np.array([[1.0, np.inf]])

    with pytest.raises(ValueError):
        validate_dataset("test", matrix, strict=True)


def test_validate_matrix_basic_sparse_checks_only_stored_values():
    matrix = sparse.csr_matrix(np.array([[0.0, -1.0], [0.0, 0.0]]))

    issues = validate_matrix_basic(matrix)

    assert issues["negative_values"] == 1.0
    assert issues["inf_values"] == 0.0
    assert issues["nan_values"] == 0.0


def test_validate_duplicates_detects_duplicate_cells():
    # Rows 0 and 2 are identical duplicate cell profiles. validate_duplicates
    # counts distinct value-groups that recur (1 group here), not total
    # excess row instances.
    matrix = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [1.0, 2.0, 3.0]])

    dup_cells = validate_duplicates(matrix, axis=0)

    assert dup_cells == 1


def test_validate_duplicates_no_false_positives_on_unique_rows():
    matrix = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])

    assert validate_duplicates(matrix, axis=0) == 0


def test_validate_duplicates_detects_duplicate_genes():
    # Columns 0 and 2 are identical duplicate gene profiles.
    matrix = np.array([[1.0, 2.0, 1.0], [3.0, 4.0, 3.0]])

    dup_genes = validate_duplicates(matrix, axis=1)

    assert dup_genes == 1


def test_validate_duplicates_logs_and_returns_zero_on_expected_failure(monkeypatch, caplog):
    """STAT-006/DEF-026: a documented, expected np.unique failure (e.g. a
    dtype/shape issue) must still return 0 (unchanged contract) but log an
    explicit warning distinguishing it from a genuine zero-duplicates result."""
    import cellreset.ingestion.validate as validate_module

    def _raise_value_error(*args, **kwargs):
        raise ValueError("simulated np.unique failure")

    monkeypatch.setattr(validate_module.np, "unique", _raise_value_error)
    matrix = np.array([[1.0, 2.0], [3.0, 4.0]])

    with caplog.at_level("WARNING"):
        result = validate_duplicates(matrix, axis=0)

    assert result == 0
    assert any("could not run" in rec.message for rec in caplog.records)


def test_validate_duplicates_unexpected_bug_propagates_not_silently_caught(monkeypatch):
    """STAT-006/DEF-026 regression: narrowing from a bare `except Exception`
    means a genuine bug (not an expected np.unique failure mode) must raise,
    not be silently reported as a zero-duplicates result."""
    import cellreset.ingestion.validate as validate_module

    def _raise_unexpected_bug(*args, **kwargs):
        raise AttributeError("simulated unrelated programming bug")

    monkeypatch.setattr(validate_module.np, "unique", _raise_unexpected_bug)
    matrix = np.array([[1.0, 2.0], [3.0, 4.0]])

    with pytest.raises(AttributeError, match="simulated unrelated programming bug"):
        validate_duplicates(matrix, axis=0)


def test_validate_dataset_reports_duplicate_names():
    matrix = np.array([[1.0, 2.0], [3.0, 4.0]])

    report = validate_dataset(
        "test",
        matrix,
        gene_names=["GENE1", "GENE1"],
        cell_names=["cellA", "cellB"],
    )

    assert any("Duplicate gene names" in w for w in report.warnings)


def test_validate_constant_features_detects_constant_gene():
    # Gene column 0 is constant (all cells report 5.0).
    matrix = np.array([[5.0, 1.0], [5.0, 2.0], [5.0, 3.0]])

    const_genes = validate_constant_features(matrix, axis=1)

    assert const_genes == 1


def test_validate_constant_features_handles_empty_matrix():
    # Regression test: an empty (0-cell) matrix used to crash with
    # IndexError (matrix[[0], :] indexes into a nonexistent row), exposed
    # by Phase 2 calling validate_anndata() on a zero-cell edge case.
    matrix = np.zeros((0, 5))

    assert validate_constant_features(matrix, axis=0) == 0
    assert validate_constant_features(matrix, axis=1) == 0

    matrix_no_genes = np.zeros((5, 0))

    assert validate_constant_features(matrix_no_genes, axis=0) == 0
    assert validate_constant_features(matrix_no_genes, axis=1) == 0


def test_validate_shape():
    matrix = np.zeros((5, 7))
    assert validate_shape(matrix) == (5, 7)


def test_validate_anndata_wrapper():
    import anndata

    adata = anndata.AnnData(X=np.array([[1.0, 2.0], [3.0, 4.0]]))
    adata.var_names = ["g1", "g2"]
    adata.obs_names = ["c1", "c2"]

    report = validate_anndata(adata, dataset_name="test")

    assert report.n_cells == 2
    assert report.n_genes == 2
    assert report.is_valid is True
