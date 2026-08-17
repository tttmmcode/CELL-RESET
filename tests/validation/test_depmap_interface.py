import pandas as pd

from cellreset.validation.depmap_interface import build_depmap_interface, load_sclc_cell_lines
from cellreset.validation.types import DepMapConfig


def _write_synthetic_depmap(tmp_path):
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()

    sample_info = pd.DataFrame({
        "DepMap_ID": ["ACH-001", "ACH-002", "ACH-003", "ACH-004"],
        "Subtype": [
            "Small Cell Lung Cancer (SCLC)",
            "Small Cell Lung Cancer (SCLC)",
            "Non-Small Cell Lung Cancer (NSCLC), Adenocarcinoma",
            "Small Cell Carcinoma of the Ovary Hypercalcemic Type (SCCOHT)",
        ],
    })
    sample_info.to_csv(reference_dir / "sample_info.csv", index=False)

    ccle = pd.DataFrame({
        "Unnamed: 0": ["ACH-001", "ACH-002", "ACH-003"],
        "MYC (4609)": [1.0, 2.0, 3.0],
        "ASCL1 (429)": [0.5, 0.1, 0.2],
    })
    ccle.to_csv(reference_dir / "CCLE_expression.csv", index=False)

    crispr = pd.DataFrame({
        "Unnamed: 0": ["ACH-001", "ACH-003", "ACH-004"],
        "MYC (4609)": [-0.8, -0.1, -0.2],
    })
    crispr.to_csv(reference_dir / "CRISPRGeneEffect.csv", index=False)

    return reference_dir


def test_load_sclc_cell_lines_excludes_nsclc_and_non_lung_small_cell(tmp_path):
    reference_dir = _write_synthetic_depmap(tmp_path)

    sclc = load_sclc_cell_lines(reference_dir, DepMapConfig())

    # Only the two rows with the exact "Small Cell Lung Cancer (SCLC)"
    # label -- NOT NSCLC, and NOT the ovarian small-cell-carcinoma line.
    assert set(sclc["DepMap_ID"]) == {"ACH-001", "ACH-002"}


def test_build_depmap_interface_computes_coverage_correctly(tmp_path):
    reference_dir = _write_synthetic_depmap(tmp_path)

    report = build_depmap_interface(reference_dir, DepMapConfig())

    assert report["n_sclc_lines_total"] == 2  # ACH-001, ACH-002
    assert report["n_sclc_lines_with_crispr_data"] == 1  # only ACH-001 is SCLC AND has CRISPR data
    assert report["n_sclc_lines_with_expression_data"] == 2  # ACH-001, ACH-002 both in CCLE
    assert report["n_genes_in_crispr_table"] == 1
    assert report["n_genes_in_expression_table"] == 2
    assert report["id_join_key"] == "DepMap_ID"
