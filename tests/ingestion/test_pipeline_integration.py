"""
End-to-end tests for cellreset.ingestion.pipeline.run_pipeline against a
synthetic data/raw-shaped temp tree, covering both the single-cell and
reference-table branches.
"""

from cellreset.ingestion.pipeline import run_pipeline

from .conftest import write_minimal_10x_dir, make_10x_archive


def test_run_pipeline_end_to_end(tmp_path):
    raw = tmp_path / "raw"
    processed = tmp_path / "processed"
    interim = tmp_path / "interim"

    # Single-cell dataset: 10x archive under a GEO-style folder, mirroring
    # how GSE138267 is actually shipped.
    geo_dir = raw / "GSE000001_RAW"
    src = write_minimal_10x_dir(tmp_path / "src", n_genes=5, n_cells=4)
    make_10x_archive(geo_dir / "GSM1_sample.matrix.tar.gz", src)

    # Reference-table dataset: DepMap-style CSV.
    raw.mkdir(exist_ok=True)
    (raw / "CCLE_expression.csv").write_text(
        "DepMap_ID,GENE1,GENE2\nACH-1,1.0,2.0\nACH-2,3.0,4.0\n"
    )

    summary = run_pipeline(
        raw_data_path=raw,
        output_path=processed,
        interim_path=interim,
    )

    assert summary["total"] == 2
    assert summary["successful"] == 2
    assert summary["failed"] == 0

    single_cell_files = list((processed / "single_cell").glob("*.h5ad"))
    assert len(single_cell_files) == 1

    reference_files = list((processed / "reference").glob("*.csv"))
    assert len(reference_files) == 1


def test_run_pipeline_isolates_per_dataset_failures(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()

    # Header-only reference table -> empty DataFrame -> LoaderError.
    (raw / "CCLE_expression.csv").write_text("DepMap_ID\n")

    # A valid dataset alongside it.
    (raw / "expr.csv").write_text("cell,GENE1\ncellA,1\n")

    summary = run_pipeline(
        raw_data_path=raw,
        output_path=tmp_path / "processed",
        interim_path=tmp_path / "interim",
    )

    assert summary["total"] == 2
    assert summary["successful"] == 1
    assert summary["failed"] == 1
    assert summary["failures"][0]["dataset"] == "CCLE_expression"
