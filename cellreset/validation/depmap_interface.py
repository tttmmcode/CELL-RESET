"""
CELL-RESET v8.0
================

depmap_interface.py

Clean, read-only interface to the DepMap reference tables Phase 1
already ingested (`data/processed/reference/`) but that no later phase
has used yet. This is the natural external-functional-validation
resource for Phase 5/6: "is a transcriptionally-nominated candidate
regulator also functionally important (CRISPR-essential) in real SCLC
cell lines?"

This module only builds the interface and reports coverage. It
deliberately does NOT run any statistical test yet -- per the audit's
explicit instruction, arbitrary tests before Phase 5 has nominated
actual candidate regulators would be a second circularity risk
(picking genes to test based on what looks significant here, then
"discovering" them again in Phase 5).

A note on a corrected number
------------------------------
An earlier informal count reported "235 SCLC cell lines" in DepMap.
Verified here precisely: `sample_info.csv`'s `Subtype` column contains
exactly 77 lines labeled "Small Cell Lung Cancer (SCLC)" (matching
`lineage_subtype == "SCLC"` exactly, 77/77 -- two independent DepMap
metadata columns agree). The 272 rows with `primary_disease == "Lung
Cancer"` include 85 NSCLC-adenocarcinoma, 33 NSCLC-squamous, and other
NSCLC subtypes alongside the 77 true SCLC lines -- 235 does not match
any single natural grouping in this file and was very likely an
uncorrected broader "lung" substring match. Use 77, not 235, going
forward.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import logging

import pandas as pd

from cellreset.constants import PROCESSED_DIR, REFERENCE_TABLE_SUBDIR
from .exceptions import DepMapInterfaceError
from .types import DepMapConfig

logger = logging.getLogger(__name__)

# The precise, verified filter (see module docstring) -- exact string
# match on sample_info.csv's `Subtype` column, not a loose substring
# match against `primary_disease` (which conflates SCLC with NSCLC).
_SCLC_SUBTYPE_LABEL = "Small Cell Lung Cancer (SCLC)"


def _parse_gene_symbol(column_name: str) -> str:
    """CCLE/CRISPR gene columns are formatted 'SYMBOL (entrez_id)' -- strip the Entrez suffix."""
    return column_name.split(" (")[0].strip()


def load_sclc_cell_lines(reference_dir: Path = PROCESSED_DIR / REFERENCE_TABLE_SUBDIR, config: DepMapConfig | None = None) -> pd.DataFrame:
    """Returns sample_info.csv rows for genuine SCLC lines (Subtype == 'Small Cell Lung Cancer (SCLC)')."""

    config = config or DepMapConfig()
    path = reference_dir / config.sample_info_filename
    if not path.exists():
        raise DepMapInterfaceError(f"DepMap sample_info not found: {path}")

    sample_info = pd.read_csv(path)
    if "Subtype" not in sample_info.columns:
        raise DepMapInterfaceError("sample_info.csv missing expected 'Subtype' column.")

    sclc = sample_info[sample_info["Subtype"] == _SCLC_SUBTYPE_LABEL].copy()
    return sclc


def build_depmap_interface(
    reference_dir: Path = PROCESSED_DIR / REFERENCE_TABLE_SUBDIR,
    config: DepMapConfig | None = None,
) -> dict[str, Any]:
    """
    Builds a coverage report: how many verified SCLC lines have CRISPR
    dependency data, how many genes are covered, and the exact ID
    mapping strategy Phase 5/6 should use (DepMap_ID as the join key).
    """

    config = config or DepMapConfig()
    sclc_lines = load_sclc_cell_lines(reference_dir, config)
    sclc_ids = set(sclc_lines["DepMap_ID"])

    crispr_path = reference_dir / config.crispr_effect_filename
    ccle_path = reference_dir / config.ccle_expression_filename
    if not crispr_path.exists() or not ccle_path.exists():
        raise DepMapInterfaceError(f"DepMap CRISPR/CCLE tables not found under {reference_dir}.")

    crispr_ids = pd.read_csv(crispr_path, usecols=[0]).iloc[:, 0]
    ccle_ids = pd.read_csv(ccle_path, usecols=[0]).iloc[:, 0]

    crispr_id_set = set(crispr_ids)
    ccle_id_set = set(ccle_ids)

    sclc_with_crispr = sclc_ids & crispr_id_set
    sclc_with_ccle = sclc_ids & ccle_id_set
    sclc_with_both = sclc_with_crispr & sclc_with_ccle

    crispr_gene_cols = pd.read_csv(crispr_path, nrows=0).columns[1:]
    ccle_gene_cols = pd.read_csv(ccle_path, nrows=0).columns[1:]
    crispr_genes = {_parse_gene_symbol(c) for c in crispr_gene_cols}
    ccle_genes = {_parse_gene_symbol(c) for c in ccle_gene_cols}

    report: dict[str, Any] = {
        "id_join_key": "DepMap_ID",
        "sclc_subtype_label_used": _SCLC_SUBTYPE_LABEL,
        "n_sclc_lines_total": len(sclc_ids),
        "n_sclc_lines_with_crispr_data": len(sclc_with_crispr),
        "n_sclc_lines_with_expression_data": len(sclc_with_ccle),
        "n_sclc_lines_with_both": len(sclc_with_both),
        "n_genes_in_crispr_table": len(crispr_genes),
        "n_genes_in_expression_table": len(ccle_genes),
        "dependency_metric": "CERES/Chronos gene effect score (CRISPRGeneEffect.csv) -- more negative = more essential; ~0 = non-essential.",
        "corrected_note": (
            "Earlier informal reports cited 235 SCLC cell lines; the verified, precise "
            "count using sample_info.csv's exact 'Subtype' label is 77 (matches "
            "lineage_subtype=='SCLC' exactly). 235 conflated SCLC with other lung-cancer "
            "subtypes (NSCLC) and should not be used."
        ),
        "recommended_usage": (
            "Phase 5/6, once GRN inference nominates candidate master regulators from the "
            "transcriptional trajectory: pull each candidate gene's CRISPRGeneEffect score "
            "across the n_sclc_lines_with_crispr_data lines, and ask whether it is "
            "significantly more essential in SCLC lines than in a matched non-SCLC "
            "comparison set (do not run this test yet -- no candidates exist)."
        ),
    }

    logger.info(
        "DepMap interface: %d verified SCLC lines, %d with CRISPR data, %d with expression data (%d genes/%d genes)",
        report["n_sclc_lines_total"], report["n_sclc_lines_with_crispr_data"],
        report["n_sclc_lines_with_expression_data"], report["n_genes_in_crispr_table"], report["n_genes_in_expression_table"],
    )

    return report


__all__ = ["load_sclc_cell_lines", "build_depmap_interface"]
