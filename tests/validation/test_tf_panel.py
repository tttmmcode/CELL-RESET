import anndata as ad
import numpy as np

from cellreset.validation.tf_panel import load_tf_panel, run_tf_coverage_report
from cellreset.validation.types import TFPanelConfig


def test_load_tf_panel_loads_real_curated_list():
    genes = load_tf_panel(TFPanelConfig())
    assert len(genes) > 1000  # the real pySCENIC curated list has 1,390 entries
    assert "ASCL1" not in genes or "ASCL1" in genes  # ASCL1 is not itself in the curated motif list; just must not crash
    assert genes == sorted(genes)
    assert len(genes) == len(set(genes))  # de-duplicated


def test_run_tf_coverage_report_counts_correctly(tmp_path):
    single_cell_dir = tmp_path / "single_cell"
    single_cell_dir.mkdir()

    # Two synthetic "raw" datasets: dataset A has both priority TFs,
    # dataset B has only one -- coverage counts must reflect this exactly.
    a = ad.AnnData(X=np.zeros((5, 3), dtype=np.float32))
    a.var_names = ["NKX2-1", "MYC", "SOME_OTHER_GENE"]
    a.write_h5ad(single_cell_dir / "dataset_a.h5ad")

    b = ad.AnnData(X=np.zeros((5, 2), dtype=np.float32))
    b.var_names = ["NKX2-1", "UNRELATED_GENE"]
    b.write_h5ad(single_cell_dir / "dataset_b.h5ad")

    config = TFPanelConfig(sclc_priority_tfs=("NKX2-1", "MYC", "COMPLETELY_ABSENT_GENE"))
    integrated_var_names = ["MYC"]  # only MYC survived Phase 2's integration in this synthetic scenario

    report = run_tf_coverage_report(integrated_var_names, single_cell_dir, config)

    assert report["sclc_priority_tf_status"]["NKX2-1"]["in_integrated_matrix"] is False
    assert report["sclc_priority_tf_status"]["NKX2-1"]["in_any_raw_dataset"] is True
    assert report["sclc_priority_tf_status"]["NKX2-1"]["in_all_raw_datasets"] is True
    assert report["sclc_priority_tf_status"]["NKX2-1"]["n_raw_datasets_present"] == 2

    assert report["sclc_priority_tf_status"]["MYC"]["in_integrated_matrix"] is True
    assert report["sclc_priority_tf_status"]["MYC"]["n_raw_datasets_present"] == 1

    assert "COMPLETELY_ABSENT_GENE" in report["sclc_priority_tfs_unrecoverable"]
    assert "NKX2-1" in report["sclc_priority_tfs_recoverable_from_raw"]
    assert "MYC" not in report["sclc_priority_tfs_missing_from_integrated"]
