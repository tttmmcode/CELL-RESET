"""
End-to-end test for cellreset.annotation.pipeline.run_annotation_pipeline
against a synthetic Phase-2-integrated-output-shaped temp tree.
"""

import json
import warnings

import anndata as ad

from cellreset.annotation.pipeline import run_annotation_pipeline

from .conftest import make_integrated_adata, write_synthetic_phase1_outputs


def test_run_annotation_pipeline_end_to_end(tmp_path):
    warnings.filterwarnings("ignore")

    adata = make_integrated_adata(n_cells=400, n_genes=120, n_datasets=4, n_hvg=60, n_pcs=15)
    input_path = tmp_path / "input" / "integrated.h5ad"
    input_path.parent.mkdir(parents=True)
    adata.write_h5ad(input_path)

    single_cell_dir = tmp_path / "single_cell"
    write_synthetic_phase1_outputs(single_cell_dir, adata)

    summary = run_annotation_pipeline(
        input_path=input_path,
        output_dir=tmp_path / "annotated",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
        single_cell_dir=single_cell_dir,
    )

    assert summary["n_cells"] == 400
    assert summary["n_clusters"] >= 1
    assert isinstance(summary["single_most_important_finding"], str) and len(summary["single_most_important_finding"]) > 0

    annotated = ad.read_h5ad(summary["annotated_output"])
    for col in (
        "leiden", "cell_type", "is_malignant", "sclc_subtype", "resistance_score",
        "resistance_class", "treatment", "treatment_class", "cell_line",
    ):
        assert col in annotated.obs.columns

    assert "X_umap" in annotated.obsm
    assert "X_pca_harmony" in annotated.obsm  # Phase 2's embedding preserved through Phase 3

    report = json.loads((tmp_path / "reports" / "annotation_report.json").read_text())
    for key in (
        "part1_verification", "part2_pca", "part3_neighbors", "part4_umap", "part5_clustering",
        "part6_cell_type_annotation", "part7_sclc_subtype_annotation", "part8_resistance_annotation",
        "part9_biological_discovery", "part10_cluster_markers",
    ):
        assert key in report

    figure_files = list((tmp_path / "figures").glob("*.png"))
    assert len(figure_files) > 5


def test_run_annotation_pipeline_preserves_phase2_provenance(tmp_path):
    warnings.filterwarnings("ignore")

    adata = make_integrated_adata(n_cells=200, n_genes=80, n_datasets=3, n_hvg=40, n_pcs=10)
    input_path = tmp_path / "input" / "integrated.h5ad"
    input_path.parent.mkdir(parents=True)
    adata.write_h5ad(input_path)

    single_cell_dir = tmp_path / "single_cell"
    write_synthetic_phase1_outputs(single_cell_dir, adata)

    summary = run_annotation_pipeline(
        input_path=input_path,
        output_dir=tmp_path / "annotated",
        figures_dir=tmp_path / "figures",
        reports_dir=tmp_path / "reports",
        single_cell_dir=single_cell_dir,
    )

    annotated = ad.read_h5ad(summary["annotated_output"])
    assert "cellreset_provenance" in annotated.uns
    assert "cellreset_integration" in annotated.uns
    assert set(annotated.uns["cellreset_provenance"].keys()) == set(adata.uns["cellreset_provenance"].keys())
