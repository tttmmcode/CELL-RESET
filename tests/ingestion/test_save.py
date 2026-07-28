import json

import anndata
import numpy as np

from cellreset.ingestion.save import (
    sanitized_name,
    save_h5ad,
    save_dataset,
    verify_saved_file,
)
from cellreset.ingestion.types import DatasetInfo, FileType


def _dataset(tmp_path) -> DatasetInfo:
    return DatasetInfo(
        name="Test Dataset/Name",
        path=tmp_path / "in.h5ad",
        file_type=FileType.H5AD,
        size_bytes=0,
        extension=".h5ad",
        is_directory=False,
    )


def test_sanitized_name():
    assert sanitized_name("GSE138267") == "GSE138267"
    assert sanitized_name("Lung Tumor Dataset") == "Lung_Tumor_Dataset"
    assert sanitized_name("a/b:c") == "a_b_c"


def test_save_h5ad(tmp_path):
    dataset = _dataset(tmp_path)
    adata = anndata.AnnData(X=np.ones((2, 2)))

    out = save_h5ad(adata, tmp_path / "out", dataset)

    assert out.exists()
    assert verify_saved_file(out)


def test_save_dataset_full(tmp_path):
    dataset = _dataset(tmp_path)
    adata = anndata.AnnData(X=np.ones((2, 2)))

    outputs = save_dataset(
        adata=adata,
        dataset=dataset,
        output_dir=tmp_path / "out",
        metadata={"a": 1},
        validation_report={"is_valid": True},
    )

    assert set(outputs) == {"h5ad", "metadata", "validation"}

    for path in outputs.values():
        assert path.exists()

    saved_metadata = json.loads(outputs["metadata"].read_text())
    assert saved_metadata["a"] == 1


def test_verify_saved_file_rejects_empty(tmp_path):
    empty = tmp_path / "empty.txt"
    empty.write_text("")

    assert verify_saved_file(empty) is False


def test_verify_saved_file_rejects_missing(tmp_path):
    assert verify_saved_file(tmp_path / "missing.txt") is False
