import tarfile

import pandas as pd
import pytest

from cellreset.ingestion.loaders import (
    load_10x_directory,
    load_10x_archive,
    load_csv_matrix,
    load_reference_table,
    load_dataset,
    extract_10x_archive,
)
from cellreset.ingestion.types import DatasetInfo, FileType, DatasetCategory
from cellreset.ingestion.exceptions import LoaderError

from .conftest import (
    write_minimal_10x_dir,
    write_prefixed_10x_dir,
    write_dense_10x_dir,
    make_10x_archive,
)


def test_load_10x_directory(tmp_path):
    d = write_minimal_10x_dir(tmp_path / "sample", n_genes=3, n_cells=2)

    adata = load_10x_directory(d)

    assert adata.n_obs == 2
    assert adata.n_vars == 3


def test_load_10x_directory_corrupted_matrix_raises_loader_error(tmp_path):
    d = write_minimal_10x_dir(tmp_path / "sample", n_genes=3, n_cells=2)
    (d / "matrix.mtx").write_text("this is not a valid matrix market file\n")

    with pytest.raises(LoaderError):
        load_10x_directory(d)


def test_load_10x_directory_with_sample_prefixed_names(tmp_path):
    # Mirrors GSM4851437/38: files named "SC53cis.matrix.mtx" instead of
    # the canonical "matrix.mtx" -- must be normalized before scanpy can
    # read them.
    d = write_prefixed_10x_dir(tmp_path / "sample", prefix="SC53cis", n_genes=3, n_cells=2)

    adata = load_10x_directory(d)

    assert adata.n_obs == 2
    assert adata.n_vars == 3


def test_load_10x_directory_with_dense_matrix_txt(tmp_path):
    # Mirrors GSM4104163-166: a dense tab-delimited "matrix.txt" with no
    # MatrixMarket banner, alongside plain genes.txt/barcodes.txt.
    d = write_dense_10x_dir(tmp_path / "sample", n_genes=3, n_cells=2)

    adata = load_10x_directory(d)

    assert adata.n_obs == 2
    assert adata.n_vars == 3


def test_load_10x_archive_extracts_and_loads(tmp_path):
    src = write_minimal_10x_dir(tmp_path / "src", n_genes=4, n_cells=3)
    archive = make_10x_archive(tmp_path / "sample.tar.gz", src)
    interim = tmp_path / "interim"

    adata = load_10x_archive(archive, "sample", interim)

    assert adata.n_obs == 3
    assert adata.n_vars == 4
    assert (interim / "sample" / "matrix.mtx").exists()


def test_extract_10x_archive_is_idempotent(tmp_path):
    src = write_minimal_10x_dir(tmp_path / "src", n_genes=2, n_cells=2)
    archive = make_10x_archive(tmp_path / "sample.tar.gz", src)
    interim = tmp_path / "interim"

    first = extract_10x_archive(archive, interim, "sample")
    second = extract_10x_archive(archive, interim, "sample")

    assert first == second


def test_extract_10x_archive_rejects_path_traversal(tmp_path):
    evil_dir = tmp_path / "evil"
    evil_dir.mkdir()
    evil_file = evil_dir / "escape.txt"
    evil_file.write_text("nope")

    archive = tmp_path / "evil.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(evil_file, arcname="../../escape.txt")

    with pytest.raises(LoaderError):
        extract_10x_archive(archive, tmp_path / "interim", "evil")


def test_load_csv_matrix(tmp_path):
    csv_path = tmp_path / "expr.csv"
    csv_path.write_text(
        "cell,GENE1,GENE2,GENE3\n"
        "cellA,1,0,3\n"
        "cellB,0,5,0\n"
    )

    adata = load_csv_matrix(csv_path, chunk_rows=1)

    assert adata.shape == (2, 3)
    assert list(adata.var_names) == ["GENE1", "GENE2", "GENE3"]
    assert list(adata.obs_names) == ["cellA", "cellB"]


def test_load_csv_matrix_recovers_from_truncated_first_row(tmp_path):
    # Mirrors the real GSE281740_sclc_cellranger.csv corruption: a
    # truncated/short first line, followed by uniform gene x cell rows
    # with gene-symbol labels and no real header at all.
    csv_path = tmp_path / "expr.csv"
    csv_path.write_text(
        ",0.0\n"  # truncated first line -- fewer fields than the rest
        "GENE1,1,0,3\n"
        "GENE2,0,5,0\n"
    )

    adata = load_csv_matrix(csv_path, chunk_rows=1)

    assert adata.shape == (3, 2)  # 3 cells x 2 genes
    assert list(adata.var_names) == ["GENE1", "GENE2"]
    assert list(adata.obs_names) == ["cell_0", "cell_1", "cell_2"]
    assert adata.uns["cellreset_dropped_rows"]["rows_dropped"] == 1


def test_load_csv_matrix_row_drop_tolerates_non_numeric_cells(tmp_path):
    # Regression test for the pandas-free rewrite of the row-drop recovery
    # path: a stray non-numeric value should coerce to 0.0, matching
    # pd.to_numeric(errors="coerce").fillna(0.0) elsewhere, not crash.
    csv_path = tmp_path / "expr.csv"
    csv_path.write_text(
        ",0.0\n"
        "GENE1,1,NA,3\n"
        "GENE2,0,5,0\n"
    )

    adata = load_csv_matrix(csv_path, chunk_rows=1)

    assert adata.shape == (3, 2)
    assert adata.X.toarray()[1, 0] == 0.0  # the "NA" cell coerced to 0.0


def test_load_reference_table(tmp_path):
    csv_path = tmp_path / "ref.csv"
    csv_path.write_text("id,valueA,valueB\nrow1,1,2\nrow2,3,4\n")

    df = load_reference_table(csv_path)

    assert isinstance(df, pd.DataFrame)
    assert df.shape == (2, 2)


def test_load_reference_table_rejects_empty(tmp_path):
    csv_path = tmp_path / "empty.csv"
    csv_path.write_text("id\n")

    with pytest.raises(LoaderError):
        load_reference_table(csv_path)


def test_load_dataset_dispatches_reference_table(tmp_path):
    csv_path = tmp_path / "CCLE_expression.csv"
    csv_path.write_text("id,g1,g2\nA,1,2\nB,3,4\n")

    dataset = DatasetInfo(
        name="CCLE_expression",
        path=csv_path,
        file_type=FileType.CSV,
        size_bytes=csv_path.stat().st_size,
        extension=".csv",
        is_directory=False,
        category=DatasetCategory.REFERENCE_TABLE,
    )

    result = load_dataset(dataset, tmp_path / "interim")

    assert isinstance(result, pd.DataFrame)


def test_load_dataset_dispatches_single_cell_csv(tmp_path):
    csv_path = tmp_path / "expr.csv"
    csv_path.write_text("cell,GENE1,GENE2\ncellA,1,2\n")

    dataset = DatasetInfo(
        name="expr",
        path=csv_path,
        file_type=FileType.CSV,
        size_bytes=csv_path.stat().st_size,
        extension=".csv",
        is_directory=False,
        category=DatasetCategory.SINGLE_CELL,
    )

    result = load_dataset(dataset, tmp_path / "interim")

    assert result.shape == (1, 2)
