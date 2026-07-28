"""
End-to-end tests for cellreset.preprocessing.pipeline.run_preprocessing_pipeline
against a synthetic Phase-1-output-shaped temp tree.
"""

import json

import anndata as ad
import numpy as np

import cellreset.preprocessing.pipeline as pipeline_module
from cellreset.preprocessing.pipeline import run_preprocessing_pipeline

from .conftest import make_synthetic_adata


def _write_dataset(path, **kwargs):
    adata = make_synthetic_adata(**kwargs)
    adata.write_h5ad(path)
    return adata


def test_run_preprocessing_pipeline_end_to_end(tmp_path):
    input_dir = tmp_path / "single_cell"
    input_dir.mkdir()

    _write_dataset(
        input_dir / "sample_a.h5ad", n_cells=120, n_genes=500, dataset_name="sample_a", source_hint="GSE_X", seed=1,
    )
    _write_dataset(
        input_dir / "sample_b.h5ad", n_cells=90, n_genes=500, dataset_name="sample_b", source_hint="GSE_X", seed=2,
    )

    summary = run_preprocessing_pipeline(
        input_dir=input_dir,
        output_dir=tmp_path / "preprocessed",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
    )

    assert summary["total"] == 2
    assert summary["successful"] == 2
    assert summary["failed"] == 0
    assert summary["integrated_output"] is not None
    assert summary["integration_error"] is None

    integrated = ad.read_h5ad(summary["integrated_output"])
    assert integrated.n_obs > 0
    assert "X_pca_harmony" in integrated.obsm
    assert "cellreset_provenance" in integrated.uns

    per_sample_files = list((tmp_path / "preprocessed" / "per_sample").glob("*.h5ad"))
    assert len(per_sample_files) == 2

    report = json.loads((tmp_path / "reports" / "preprocessing_report.json").read_text())
    assert report["summary"]["successful_datasets"] == 2


def test_run_preprocessing_pipeline_isolates_corrupted_dataset(tmp_path):
    input_dir = tmp_path / "single_cell"
    input_dir.mkdir()

    _write_dataset(input_dir / "good_a.h5ad", n_cells=80, n_genes=500, dataset_name="good_a", seed=1)
    _write_dataset(input_dir / "good_b.h5ad", n_cells=80, n_genes=500, dataset_name="good_b", seed=2)
    (input_dir / "corrupted.h5ad").write_bytes(b"not a real h5ad file")

    summary = run_preprocessing_pipeline(
        input_dir=input_dir,
        output_dir=tmp_path / "preprocessed",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
    )

    assert summary["total"] == 3
    assert summary["successful"] == 2
    assert summary["failed"] == 1
    assert summary["failures"][0]["dataset_name"] == "corrupted"
    # The two good datasets must still integrate despite the third failing.
    assert summary["integrated_output"] is not None


def test_run_preprocessing_pipeline_isolates_dataset_that_fails_filtering(tmp_path):
    # A dataset with too few genes for any cell to ever clear the default
    # min_genes_per_cell=200 threshold -- filter_dataset() raises
    # FilteringError deep inside _preprocess_one_dataset, which must be
    # caught by the pipeline's fail-safe per-dataset loop (not just by
    # filter_cells() in isolation, see test_filtering.py).
    input_dir = tmp_path / "single_cell"
    input_dir.mkdir()

    _write_dataset(input_dir / "too_sparse.h5ad", n_cells=50, n_genes=50, dataset_name="too_sparse", seed=1)
    _write_dataset(input_dir / "good.h5ad", n_cells=80, n_genes=500, dataset_name="good", seed=2)

    summary = run_preprocessing_pipeline(
        input_dir=input_dir,
        output_dir=tmp_path / "preprocessed",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
    )

    assert summary["total"] == 2
    assert summary["successful"] == 1
    assert summary["failed"] == 1
    failed_names = {f["dataset_name"] for f in summary["failures"]}
    assert failed_names == {"too_sparse"}
    assert summary["failures"][0]["type"] == "FilteringError"
    # The one surviving dataset should still produce integrated output.
    assert summary["integrated_output"] is not None


def test_run_preprocessing_pipeline_empty_input_does_not_crash(tmp_path):
    input_dir = tmp_path / "single_cell"
    input_dir.mkdir()

    summary = run_preprocessing_pipeline(
        input_dir=input_dir,
        output_dir=tmp_path / "preprocessed",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
    )

    assert summary["total"] == 0
    assert summary["successful"] == 0
    assert summary["integrated_output"] is None
    assert summary["integration_error"] is not None


def test_run_preprocessing_pipeline_excludes_configured_datasets(tmp_path, monkeypatch):
    # A dataset named in integration.exclude_datasets must still get a
    # full per-sample QC/filter/report output, but must be left out of
    # gene harmonization + integration entirely (see config/preprocessing.yaml
    # for the real-data motivation: a handful of outlier datasets can
    # collapse the common-gene-space intersection for everyone else).
    input_dir = tmp_path / "single_cell"
    input_dir.mkdir()

    _write_dataset(input_dir / "sample_a.h5ad", n_cells=100, n_genes=500, dataset_name="sample_a", seed=1)
    _write_dataset(input_dir / "sample_b.h5ad", n_cells=100, n_genes=500, dataset_name="sample_b", seed=2)
    _write_dataset(input_dir / "outlier.h5ad", n_cells=100, n_genes=500, dataset_name="outlier", seed=3)

    def fake_load_preprocessing_config(path=None):
        return {"integration": {"exclude_datasets": ["outlier"]}}

    monkeypatch.setattr(pipeline_module, "load_preprocessing_config", fake_load_preprocessing_config)

    summary = run_preprocessing_pipeline(
        input_dir=input_dir,
        output_dir=tmp_path / "preprocessed",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
    )

    assert summary["total"] == 3
    assert summary["successful"] == 3
    assert summary["failed"] == 0

    # Excluded dataset still gets a per-sample output on disk.
    per_sample_files = {p.stem for p in (tmp_path / "preprocessed" / "per_sample").glob("*.h5ad")}
    assert per_sample_files == {"sample_a", "sample_b", "outlier"}

    report = json.loads((tmp_path / "reports" / "preprocessing_report.json").read_text())
    assert report["summary"]["excluded_from_integration"] == ["outlier"]

    outlier_result = next(r for r in report["per_dataset"] if r["dataset_name"] == "outlier")
    assert outlier_result["excluded_from_integration"] is True
    assert outlier_result["success"] is True

    kept_result = next(r for r in report["per_dataset"] if r["dataset_name"] == "sample_a")
    assert kept_result["excluded_from_integration"] is False

    # Integrated object must only contain the two non-excluded datasets.
    integrated = ad.read_h5ad(summary["integrated_output"])
    assert set(integrated.obs["dataset_name"].unique()) == {"sample_a", "sample_b"}
    assert report["integration"]["n_datasets"] == 2


def test_run_preprocessing_pipeline_is_reproducible(tmp_path):
    input_dir = tmp_path / "single_cell"
    input_dir.mkdir()

    _write_dataset(input_dir / "sample_a.h5ad", n_cells=100, n_genes=500, dataset_name="sample_a", seed=1)
    _write_dataset(input_dir / "sample_b.h5ad", n_cells=100, n_genes=500, dataset_name="sample_b", seed=2)

    summary1 = run_preprocessing_pipeline(
        input_dir=input_dir, output_dir=tmp_path / "run1",
        figures_dir=tmp_path / "figures1", reports_dir=tmp_path / "reports1",
    )
    summary2 = run_preprocessing_pipeline(
        input_dir=input_dir, output_dir=tmp_path / "run2",
        figures_dir=tmp_path / "figures2", reports_dir=tmp_path / "reports2",
    )

    a1 = ad.read_h5ad(summary1["integrated_output"])
    a2 = ad.read_h5ad(summary2["integrated_output"])

    # Deterministic, run-independent structure: gene order (sorted in
    # harmonize_gene_space), cell order, and raw counts must match exactly.
    assert a1.shape == a2.shape
    assert list(a1.var_names) == list(a2.var_names)
    assert list(a1.obs_names) == list(a2.obs_names)
    assert np.array_equal(
        np.asarray(a1.layers["counts"].todense()),
        np.asarray(a2.layers["counts"].todense()),
    )
    assert a1.obsm["X_pca_harmony"].shape == a2.obsm["X_pca_harmony"].shape
