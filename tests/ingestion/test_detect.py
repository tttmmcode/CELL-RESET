import tarfile

from cellreset.ingestion.detect import (
    detect_file_type,
    is_10x_directory,
    is_10x_archive,
    get_file_size,
)
from cellreset.ingestion.types import FileType

from .conftest import write_minimal_10x_dir, write_prefixed_10x_dir, write_dense_10x_dir


def test_detect_csv(tmp_path):
    f = tmp_path / "data.csv"
    f.write_text("a,b\n1,2\n")
    assert detect_file_type(f) == FileType.CSV


def test_detect_h5ad(tmp_path):
    f = tmp_path / "data.h5ad"
    f.write_bytes(b"placeholder")
    assert detect_file_type(f) == FileType.H5AD


def test_detect_unknown_extension(tmp_path):
    f = tmp_path / "notes.docx"
    f.write_text("hello")
    assert detect_file_type(f) == FileType.UNKNOWN


def test_detect_missing_path(tmp_path):
    assert detect_file_type(tmp_path / "missing.csv") == FileType.UNKNOWN


def test_detect_gzipped_single_file(tmp_path):
    f = tmp_path / "matrix.mtx.gz"
    f.write_bytes(b"placeholder")
    assert detect_file_type(f) == FileType.MTX


def test_detect_rdata_gz_is_unknown(tmp_path):
    f = tmp_path / "sample.raw.RData.gz"
    f.write_bytes(b"placeholder")
    assert detect_file_type(f) == FileType.UNKNOWN


def test_is_10x_directory(tmp_path):
    d = write_minimal_10x_dir(tmp_path / "sample")
    assert is_10x_directory(d) is True
    assert detect_file_type(d) == FileType.TENX


def test_is_10x_directory_incomplete(tmp_path):
    d = tmp_path / "incomplete"
    d.mkdir()
    (d / "matrix.mtx").write_text("x")
    assert is_10x_directory(d) is False


def test_is_10x_archive(tmp_path):
    src = write_minimal_10x_dir(tmp_path / "src")

    archive_path = tmp_path / "sample.tar.gz"
    with tarfile.open(archive_path, "w:gz") as tar:
        for f in src.iterdir():
            tar.add(f, arcname=f.name)

    assert is_10x_archive(archive_path) is True
    assert detect_file_type(archive_path) == FileType.TENX_ARCHIVE


def test_is_10x_archive_rejects_non_10x_tarball(tmp_path):
    other = tmp_path / "other.txt"
    other.write_text("hi")

    archive_path = tmp_path / "plain.tar.gz"
    with tarfile.open(archive_path, "w:gz") as tar:
        tar.add(other, arcname=other.name)

    assert is_10x_archive(archive_path) is False
    assert detect_file_type(archive_path) == FileType.UNKNOWN


def test_get_file_size(tmp_path):
    f = tmp_path / "data.csv"
    f.write_text("hello world")
    assert get_file_size(f) == len("hello world")


def test_get_file_size_missing(tmp_path):
    assert get_file_size(tmp_path / "missing.csv") == 0


def test_is_10x_directory_recognizes_sample_prefixed_names(tmp_path):
    # Real-world quirk seen in GSE138267 (GSM4851437/38): files named
    # "SC53cis.matrix.mtx" instead of the canonical "matrix.mtx".
    d = write_prefixed_10x_dir(tmp_path / "sample", prefix="SC53cis")
    assert is_10x_directory(d) is True


def test_is_10x_directory_recognizes_txt_extension_variant(tmp_path):
    # Real-world quirk seen in GSE138267 (GSM4104163-166): "matrix.txt"
    # instead of "matrix.mtx".
    d = write_dense_10x_dir(tmp_path / "sample")
    assert is_10x_directory(d) is True
