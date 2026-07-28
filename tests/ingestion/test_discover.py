import pytest

from cellreset.ingestion.discover import (
    discover_datasets,
    infer_dataset_name,
    infer_source_hint,
)
from cellreset.ingestion.types import FileType
from cellreset.ingestion.exceptions import DatasetNotFoundError

from .conftest import write_minimal_10x_dir, make_10x_archive


def test_discover_datasets_missing_root(tmp_path):
    with pytest.raises(DatasetNotFoundError):
        discover_datasets(tmp_path / "does_not_exist")


def test_discover_datasets_finds_csv_and_10x_dir(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()

    (raw / "CCLE_expression.csv").write_text("a,b\n1,2\n")

    geo_dir = raw / "GSE999999_RAW"
    write_minimal_10x_dir(geo_dir / "sample1")

    datasets = discover_datasets(raw)

    names = {d.name for d in datasets}
    assert "CCLE_expression" in names
    assert "sample1" in names

    tenx = next(d for d in datasets if d.name == "sample1")
    assert tenx.file_type == FileType.TENX
    assert tenx.is_directory is True
    assert tenx.source_hint == "GSE999999"


def test_discover_datasets_detects_10x_archive(tmp_path):
    raw = tmp_path / "raw"
    geo_dir = raw / "GSE555555_RAW"
    geo_dir.mkdir(parents=True)

    src = write_minimal_10x_dir(tmp_path / "src")
    make_10x_archive(geo_dir / "GSM1_sample.matrix.tar.gz", src)

    datasets = discover_datasets(raw)

    assert len(datasets) == 1
    ds = datasets[0]
    assert ds.file_type == FileType.TENX_ARCHIVE
    assert ds.source_hint == "GSE555555"
    assert ds.name == "GSM1_sample.matrix"


def test_discover_ignores_hidden_and_temp_files(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / ".DS_Store").write_text("junk")
    (raw / "notes.tmp").write_text("junk")
    (raw / "data.csv").write_text("a,b\n1,2\n")

    datasets = discover_datasets(raw)

    assert len(datasets) == 1
    assert datasets[0].name == "data"


def test_discover_skips_unsupported_rdata(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "sample.raw.RData.gz").write_bytes(b"placeholder")

    datasets = discover_datasets(raw)

    assert datasets == []


def test_infer_dataset_name_unique_per_sample(tmp_path):
    a = tmp_path / "GSM1_sample.matrix.tar.gz"
    b = tmp_path / "GSM2_sample.matrix.tar.gz"
    a.touch()
    b.touch()

    assert infer_dataset_name(a) == "GSM1_sample.matrix"
    assert infer_dataset_name(b) == "GSM2_sample.matrix"
    assert infer_dataset_name(a) != infer_dataset_name(b)


def test_infer_source_hint(tmp_path):
    nested = tmp_path / "GSE138267_RAW" / "GSM1_sample.tar.gz"
    nested.parent.mkdir(parents=True)
    nested.touch()

    assert infer_source_hint(nested) == "GSE138267"
    assert infer_source_hint(tmp_path / "no_accession.csv") is None
