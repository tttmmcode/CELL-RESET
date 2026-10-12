"""
CELL-RESET v8.0
================

REG-003: cross-references the DepMap SCLC-line subtype distribution
(derived here, since DepMap does not supply one -- see
depmap_subtype_check.py's module docstring) against the PDX cohort's
own subtype distribution (read directly from the existing, already-
computed `annotation_report.json`, not recomputed). Requires no h5ad
load -- only `data/processed/reference/{sample_info,CCLE_expression,
CRISPRGeneEffect}.csv` and the existing annotation report.

Usage: python scripts/run_reg003_depmap_subtype_check.py
"""

from __future__ import annotations

import json
import logging
from datetime import datetime, timezone

import pandas as pd

from cellreset.annotation.types import SCLC_SUBTYPE_MARKERS
from cellreset.constants import PROCESSED_DIR, RESULTS_DIR, REFERENCE_TABLE_SUBDIR
from cellreset.grn.depmap_subtype_check import compare_subtype_distributions, score_cell_line_subtypes
from cellreset.validation.depmap_interface import load_sclc_cell_lines

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger("reg003_depmap_subtype_check")

REFERENCE_DIR = PROCESSED_DIR / REFERENCE_TABLE_SUBDIR
OUT_DIR = RESULTS_DIR / "reports" / "reg003_depmap_subtype_representativeness_2026-10-11"


def _parse_gene_symbol(column_name: str) -> str:
    return column_name.split(" (")[0].strip()


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    sample_info = pd.read_csv(REFERENCE_DIR / "sample_info.csv")
    sclc_lines = load_sclc_cell_lines(REFERENCE_DIR)
    sclc_ids = set(sclc_lines["DepMap_ID"])
    logger.info("Loaded %d SCLC lines (Subtype == 'Small Cell Lung Cancer (SCLC)')", len(sclc_ids))

    # Confirm (not assume) DepMap's own molecular-subtype columns are unusable for SCLC lines.
    depmap_native_subtype_availability = {
        col: int(sclc_lines[col].notna().sum()) for col in ("lineage_subtype", "lineage_sub_subtype", "lineage_molecular_subtype")
    }
    logger.info("DepMap native subtype-column non-null counts for the %d SCLC lines: %s", len(sclc_ids), depmap_native_subtype_availability)

    crispr_ids = set(pd.read_csv(REFERENCE_DIR / "CRISPRGeneEffect.csv", usecols=[0]).iloc[:, 0])
    sclc_with_crispr = sclc_ids & crispr_ids
    logger.info("%d of %d SCLC lines have CRISPR data (the population REG-002's functional validation actually tested)", len(sclc_with_crispr), len(sclc_ids))

    all_marker_genes = sorted({g for genes in SCLC_SUBTYPE_MARKERS.values() for g in genes})
    ccle_cols = pd.read_csv(REFERENCE_DIR / "CCLE_expression.csv", nrows=0).columns
    gene_to_col = {_parse_gene_symbol(c): c for c in ccle_cols}
    usecols = ["Unnamed: 0"] + [gene_to_col[g] for g in all_marker_genes if g in gene_to_col]
    missing_markers = [g for g in all_marker_genes if g not in gene_to_col]
    if missing_markers:
        logger.warning("Marker genes absent from CCLE_expression.csv entirely: %s", missing_markers)

    ccle = pd.read_csv(REFERENCE_DIR / "CCLE_expression.csv", usecols=usecols)
    # "Unnamed: 0" -> "DepMap_ID" must win over the gene-symbol rename:
    # _parse_gene_symbol("Unnamed: 0") == "Unnamed: 0" (no " (" to split on),
    # so it is also (self-)present in the inverted gene_to_col map -- put
    # the explicit ID rename last so it is not silently overwritten.
    ccle = ccle.rename(columns={**{v: k for k, v in gene_to_col.items()}, "Unnamed: 0": "DepMap_ID"})
    logger.info("Loaded CCLE expression for %d marker genes across %d cell lines (all lineages)", len(usecols) - 1, len(ccle))

    results: dict[str, dict] = {}
    for label, ids in [("all_77_sclc_lines", sclc_ids), ("26_sclc_lines_with_crispr_data", sclc_with_crispr)]:
        subset = ccle[ccle["DepMap_ID"].isin(ids)].copy()
        scored = score_cell_line_subtypes(subset, dict(SCLC_SUBTYPE_MARKERS))
        n_with_ccle_data = len(scored)
        dominant_counts = scored["dominant_subtype"].value_counts().to_dict()
        results[label] = {
            "n_lines_requested": len(ids),
            "n_lines_with_ccle_expression_data": n_with_ccle_data,
            "dominant_subtype_counts": dominant_counts,
            "per_line_calls": scored[["DepMap_ID", "dominant_subtype"]].to_dict("records"),
        }
        logger.info("%s: %d/%d lines have CCLE data, dominant-subtype counts: %s", label, n_with_ccle_data, len(ids), dominant_counts)

    annotation_report_path = RESULTS_DIR / "reports" / "annotation" / "annotation_report.json"
    annotation_report = json.loads(annotation_report_path.read_text(encoding="utf-8"))
    pdx_counts_malignant_only = annotation_report["part7_sclc_subtype_annotation"]["subtype_counts_malignant_only"]
    logger.info("PDX cohort (malignant cells only) subtype_counts: %s", pdx_counts_malignant_only)

    comparisons = {}
    for label in results:
        depmap_calls = pd.Series([r["dominant_subtype"] for r in results[label]["per_line_calls"]])
        comparisons[label] = compare_subtype_distributions(depmap_calls, pdx_counts_malignant_only)
        logger.info("%s vs. PDX cohort: chi2=%s, p=%s", label, comparisons[label]["chi2_statistic"], comparisons[label]["chi2_pvalue"])

    output = {
        "executed_at_utc": datetime.now(timezone.utc).isoformat(),
        "marker_panels_used": {k: list(v) for k, v in SCLC_SUBTYPE_MARKERS.items()},
        "depmap_native_subtype_column_availability_for_sclc_lines": depmap_native_subtype_availability,
        "scoring_results": results,
        "pdx_cohort_subtype_counts_malignant_only_source": "results/reports/annotation/annotation_report.json:part7_sclc_subtype_annotation.subtype_counts_malignant_only",
        "pdx_cohort_subtype_counts_malignant_only": pdx_counts_malignant_only,
        "comparisons_vs_pdx_cohort": comparisons,
    }

    out_path = OUT_DIR / "reg003_depmap_subtype_representativeness.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, default=str)
    logger.info("Wrote %s", out_path)


if __name__ == "__main__":
    main()
