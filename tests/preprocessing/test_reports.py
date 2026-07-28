import json

from cellreset.preprocessing.reports import build_preprocessing_report, save_preprocessing_report


def test_build_preprocessing_report_summarizes_success_and_failure_counts():
    per_dataset = [
        {"dataset_name": "a", "success": True},
        {"dataset_name": "b", "success": True},
        {"dataset_name": "c", "success": False, "error": "boom"},
    ]

    report = build_preprocessing_report(
        per_dataset,
        gene_harmonization_stats={"n_common_genes": 100},
        integration_stats={"n_cells_total": 500},
        normalization_stats={"target_sum": None},
        hvg_stats={"n_highly_variable": 50},
        batch_correction_stats={"method": "harmony"},
        runtime_seconds=12.5,
    )

    assert report["summary"]["total_datasets"] == 3
    assert report["summary"]["successful_datasets"] == 2
    assert report["summary"]["failed_datasets"] == 1
    assert report["gene_harmonization"]["n_common_genes"] == 100


def test_save_preprocessing_report_writes_valid_json(tmp_path):
    report = build_preprocessing_report([], None, None, None, None, None, 0.0)

    output_path = save_preprocessing_report(report, tmp_path / "report.json")

    assert output_path.exists()
    loaded = json.loads(output_path.read_text())
    assert loaded["summary"]["total_datasets"] == 0
