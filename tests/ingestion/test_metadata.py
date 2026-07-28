from pathlib import Path

import anndata
import numpy as np
import pandas as pd

from cellreset.ingestion.metadata import extract_metadata, attach_metadata_to_anndata
from cellreset.ingestion.types import DatasetInfo, FileType, DatasetCategory


def _dataset() -> DatasetInfo:
    return DatasetInfo(
        name="sample",
        path=Path("sample.h5ad"),
        file_type=FileType.H5AD,
        size_bytes=123,
        extension=".h5ad",
        is_directory=False,
        category=DatasetCategory.SINGLE_CELL,
        source_hint="GSE000000",
    )


def test_extract_metadata_anndata():
    dataset = _dataset()
    adata = anndata.AnnData(X=np.ones((3, 4)))

    metadata = extract_metadata(dataset, adata, load_time_seconds=1.5)

    assert metadata.dataset_name == "sample"
    assert metadata.cells == 3
    assert metadata.genes == 4
    assert metadata.load_time_seconds == 1.5
    assert metadata.additional["is_reference_table"] is False
    assert metadata.additional["source_hint"] == "GSE000000"


def test_extract_metadata_reference_table():
    dataset = _dataset()
    dataset.category = DatasetCategory.REFERENCE_TABLE

    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})

    metadata = extract_metadata(dataset, df)

    assert metadata.cells == 2
    assert metadata.genes == 2
    assert metadata.additional["is_reference_table"] is True


def test_attach_metadata_to_anndata():
    dataset = _dataset()
    adata = anndata.AnnData(X=np.ones((2, 2)))
    metadata = extract_metadata(dataset, adata)

    result = attach_metadata_to_anndata(adata, metadata)

    assert "cellreset_metadata" in result.uns
    assert result.uns["cellreset_metadata"]["dataset_name"] == "sample"
