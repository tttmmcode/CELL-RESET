import pandas as pd
import pytest

from cellreset.grn.depmap_validation import validate_candidates_against_depmap
from cellreset.validation.exceptions import DepMapInterfaceError
from cellreset.validation.types import DepMapConfig


def _write_synthetic_depmap(tmp_path):
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()

    n_sclc, n_other = 5, 5
    sclc_ids = [f"ACH-S{i}" for i in range(n_sclc)]
    other_ids = [f"ACH-O{i}" for i in range(n_other)]

    sample_info = pd.DataFrame({
        "DepMap_ID": sclc_ids + other_ids,
        "Subtype": ["Small Cell Lung Cancer (SCLC)"] * n_sclc + ["Non-Small Cell Lung Cancer (NSCLC), Adenocarcinoma"] * n_other,
    })
    sample_info.to_csv(reference_dir / "sample_info.csv", index=False)

    # GENE_ESSENTIAL is clearly more negative (more essential) in SCLC lines.
    crispr = pd.DataFrame({
        "Unnamed: 0": sclc_ids + other_ids,
        "GENE_ESSENTIAL (1)": [-1.5, -1.6, -1.4, -1.55, -1.45] + [-0.1, -0.05, 0.0, -0.02, 0.05],
        "GENE_NEUTRAL (2)": [-0.1, 0.0, 0.05, -0.05, 0.02] + [-0.08, 0.03, -0.02, 0.01, 0.0],
    })
    crispr.to_csv(reference_dir / "CRISPRGeneEffect.csv", index=False)

    ccle = pd.DataFrame({"Unnamed: 0": sclc_ids, "GENE_ESSENTIAL (1)": [5.0] * n_sclc})
    ccle.to_csv(reference_dir / "CCLE_expression.csv", index=False)

    return reference_dir


def test_validate_candidates_detects_selective_essentiality(tmp_path):
    reference_dir = _write_synthetic_depmap(tmp_path)

    result = validate_candidates_against_depmap(
        ["GENE_ESSENTIAL", "GENE_NEUTRAL", "NOT_IN_DEPMAP"], reference_dir, DepMapConfig(),
    )

    assert result["n_candidates_with_crispr_data"] == 2
    assert result["n_statistical_tests_run"] == 2

    essential = result["per_gene"]["GENE_ESSENTIAL"]
    assert essential["sclc_selectively_essential_direction"] is True
    assert essential["sclc_mean_is_essential_by_absolute_threshold"] is True  # mean ~-1.5, well past the -0.5 threshold
    assert essential["significant_after_fdr_correction"] is True

    neutral = result["per_gene"]["GENE_NEUTRAL"]
    assert neutral["significant_after_fdr_correction"] is False


def test_validate_candidates_does_not_mislabel_genes_when_request_order_differs_from_file_order(tmp_path):
    # DEF-035 regression test: pandas.read_csv(usecols=...) returns columns
    # in FILE order, not the order given in `usecols`. The file here lists
    # GENE_NEUTRAL before GENE_ESSENTIAL; requesting them in the OPPOSITE
    # order must still attribute each gene's own CRISPR scores to itself,
    # not swap them. The original bug would have labeled GENE_ESSENTIAL's
    # column as GENE_NEUTRAL's data and vice versa under this ordering.
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()

    n_sclc, n_other = 5, 5
    sclc_ids = [f"ACH-S{i}" for i in range(n_sclc)]
    other_ids = [f"ACH-O{i}" for i in range(n_other)]

    sample_info = pd.DataFrame({
        "DepMap_ID": sclc_ids + other_ids,
        "Subtype": ["Small Cell Lung Cancer (SCLC)"] * n_sclc + ["Non-Small Cell Lung Cancer (NSCLC), Adenocarcinoma"] * n_other,
    })
    sample_info.to_csv(reference_dir / "sample_info.csv", index=False)

    # File column order: GENE_NEUTRAL first, GENE_ESSENTIAL second --
    # deliberately the reverse of the request order below.
    crispr = pd.DataFrame({
        "Unnamed: 0": sclc_ids + other_ids,
        "GENE_NEUTRAL (2)": [-0.1, 0.0, 0.05, -0.05, 0.02] + [-0.08, 0.03, -0.02, 0.01, 0.0],
        "GENE_ESSENTIAL (1)": [-1.5, -1.6, -1.4, -1.55, -1.45] + [-0.1, -0.05, 0.0, -0.02, 0.05],
    })
    crispr.to_csv(reference_dir / "CRISPRGeneEffect.csv", index=False)

    ccle = pd.DataFrame({"Unnamed: 0": sclc_ids, "GENE_NEUTRAL (2)": [5.0] * n_sclc})
    ccle.to_csv(reference_dir / "CCLE_expression.csv", index=False)

    # Request order: GENE_ESSENTIAL first, GENE_NEUTRAL second -- opposite of the file.
    result = validate_candidates_against_depmap(
        ["GENE_ESSENTIAL", "GENE_NEUTRAL"], reference_dir, DepMapConfig(),
    )

    essential = result["per_gene"]["GENE_ESSENTIAL"]
    assert essential["sclc_mean_is_essential_by_absolute_threshold"] is True  # must be ~-1.5, not GENE_NEUTRAL's ~0 data
    assert essential["significant_after_fdr_correction"] is True

    neutral = result["per_gene"]["GENE_NEUTRAL"]
    assert neutral["sclc_mean_is_essential_by_absolute_threshold"] is False  # must be ~0, not GENE_ESSENTIAL's ~-1.5 data
    assert neutral["significant_after_fdr_correction"] is False


def test_validate_candidates_handles_no_matching_genes(tmp_path):
    reference_dir = _write_synthetic_depmap(tmp_path)

    result = validate_candidates_against_depmap(["TOTALLY_ABSENT_GENE"], reference_dir, DepMapConfig())

    assert result["n_candidates_with_crispr_data"] == 0
    assert result["per_gene"] == {}


def test_validate_candidates_raises_when_reference_missing(tmp_path):
    # load_sclc_cell_lines (reused validation infrastructure) is the
    # first thing this function calls, so its own exception type
    # propagates -- not wrapped into a GRNError, since that would hide
    # which layer actually failed.
    with pytest.raises(DepMapInterfaceError):
        validate_candidates_against_depmap(["ANY_GENE"], tmp_path / "does_not_exist", DepMapConfig())
