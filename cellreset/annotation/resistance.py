"""
CELL-RESET v8.0
================

resistance.py

Part 8 of the Phase 3 checklist: therapy resistance annotation.

Two independent lines of evidence are combined, which is the whole
point of this module -- marker scores alone are inferential, but this
cohort (GSE138267, Stewart et al. 2020 Nat Med PDX models) actually
encodes real drug-exposure conditions in its sample names:

1. Marker-based resistance score: SLFN11 (inverted -- low SLFN11 is the
   single best-validated platinum/PARPi chemosensitivity biomarker in
   SCLC) combined with MDR efflux, anti-apoptotic, MYC-activity,
   EMT/plasticity, and DNA-damage-response gene panels (see types.py
   docstring for literature citations).
2. Experimental ground truth parsed directly from dataset_name:
   cisplatin ("...SC53cis..."), a PARP inhibitor ("...Talazoparib..."),
   a CHK1 inhibitor ("...LY2606368..."), and an explicit
   chemo-resistant derivative line ("...SC68_cr..." paired against its
   "...SC68_veh..." vehicle control) -- all present as literal treatment
   conditions in this specific cohort, not inferred.

Where the same PDX cell line has both a treatment-naive and a
drug-exposed/resistant-derivative sample, a paired within-cell-line
comparison of the marker-based resistance score is computed -- far
stronger evidence than a marginal (cell-line-confounded) comparison,
since it holds genetic background constant.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging
import re

import numpy as np
import pandas as pd
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import ResistanceAnnotationError
from .marker_expression import score_genes_n_bins
from .types import CHEMOSENSITIVITY_MARKER, RESISTANCE_MARKERS, ResistanceConfig

logger = logging.getLogger(__name__)

# Ordered: more specific patterns first. Each maps to (human-readable
# label, treatment_class). treatment_class values:
#   "resistant_derivative" -- explicitly labeled a resistant line (ground truth)
#   "drug_exposed"         -- sampled under active drug treatment
#   "treatment_naive"      -- vehicle/baseline/untreated
_TREATMENT_PATTERNS: tuple[tuple[re.Pattern, str, str], ...] = (
    (re.compile(r"LY2606368"), "LY2606368 (CHK1 inhibitor, prexasertib)", "drug_exposed"),
    (re.compile(r"Talazoparib"), "Talazoparib (PARP inhibitor)", "drug_exposed"),
    (re.compile(r"(?<=\d)cis(?=[._]|$)"), "Cisplatin", "drug_exposed"),
    (re.compile(r"_cr(?=[._]|$)"), "Chemo-resistant derivative", "resistant_derivative"),
    (re.compile(r"_veh(?=[._]|$)"), "Vehicle control", "treatment_naive"),
)
_CELL_LINE_PATTERN = re.compile(r"_SC(\d+(?:-\d+)?)")


def parse_treatment_condition(dataset_name: str) -> tuple[str, str, str]:
    """
    Parses (cell_line, treatment_label, treatment_class) from a Phase 1
    dataset name. Falls back to the dataset name itself as the "cell
    line" grouping key for samples outside the SC## PDX naming
    convention (e.g. GSM4998196_SCLC2_filtered_feature_bc_matrix).
    """

    cell_line_match = _CELL_LINE_PATTERN.search(dataset_name)
    if cell_line_match:
        cell_line = f"SC{cell_line_match.group(1)}"
    else:
        parts = dataset_name.split("_")
        cell_line = parts[1] if len(parts) > 1 else dataset_name

    for pattern, label, treatment_class in _TREATMENT_PATTERNS:
        if pattern.search(dataset_name):
            return cell_line, label, treatment_class

    return cell_line, "Untreated/baseline", "treatment_naive"


def annotate_resistance(
    adata: "AnnData",
    marker_adata: "AnnData",
    config: ResistanceConfig | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Requires `adata.obs["is_malignant"]` (see celltype.annotate_cell_types,
    run first) -- resistance is scored for all cells but bucketed
    (resistant_like/sensitive_like/intermediate) among malignant cells
    only. Returns `(adata, stats)`.
    """

    config = config or ResistanceConfig()

    if "is_malignant" not in adata.obs.columns:
        raise ResistanceAnnotationError("adata.obs['is_malignant'] not found -- run annotate_cell_types() first.")
    if not adata.obs_names.equals(marker_adata.obs_names):
        raise ResistanceAnnotationError("adata and marker_adata obs_names do not match -- cannot annotate resistance.")
    if CHEMOSENSITIVITY_MARKER not in marker_adata.var_names:
        raise ResistanceAnnotationError(f"Chemosensitivity marker '{CHEMOSENSITIVITY_MARKER}' unavailable.")

    component_panels: dict[str, list[str]] = {}
    for component, genes in RESISTANCE_MARKERS.items():
        available = [g for g in genes if g in marker_adata.var_names]
        if not available:
            logger.warning("No marker genes available for resistance component '%s' -- skipping.", component)
            continue
        component_panels[component] = available
        n_bins = score_genes_n_bins(marker_adata.n_vars)
        try:
            sc.tl.score_genes(marker_adata, available, score_name=f"score_{component}", use_raw=False, random_state=0, n_bins=n_bins)
        except Exception as exc:
            raise ResistanceAnnotationError(f"score_genes failed for resistance component '{component}': {exc}") from exc
        adata.obs[f"score_{component}"] = marker_adata.obs[f"score_{component}"].to_numpy()

    if not component_panels:
        raise ResistanceAnnotationError("No resistance marker components available.")

    slfn11_expression = np.asarray(marker_adata[:, CHEMOSENSITIVITY_MARKER].X).ravel()
    adata.obs["slfn11_expression"] = slfn11_expression

    # Composite score: mean of z-scored components, minus z-scored SLFN11
    # (low SLFN11 => high resistance, hence the sign flip).
    component_cols = [f"score_{c}" for c in component_panels]
    component_df = adata.obs[component_cols]
    component_std = component_df.std(ddof=0).replace(0, 1.0)
    component_z = (component_df - component_df.mean()) / component_std

    slfn11_std = slfn11_expression.std() or 1.0
    slfn11_z = (slfn11_expression - slfn11_expression.mean()) / slfn11_std

    composite = component_z.mean(axis=1).to_numpy() - slfn11_z
    adata.obs["resistance_score"] = composite

    is_malignant = adata.obs["is_malignant"].to_numpy()
    malignant_scores = composite[is_malignant]
    if malignant_scores.size == 0:
        raise ResistanceAnnotationError("No malignant cells to score for resistance.")

    hi_cut = float(np.quantile(malignant_scores, config.resistant_percentile))
    lo_cut = float(np.quantile(malignant_scores, config.sensitive_percentile))

    resistance_class = np.where(
        composite >= hi_cut, "resistant_like",
        np.where(composite <= lo_cut, "sensitive_like", "intermediate"),
    )
    resistance_class = np.where(is_malignant, resistance_class, "non_malignant")
    adata.obs["resistance_class"] = pd.Categorical(resistance_class)

    dataset_names = adata.obs["dataset_name"].astype(str)
    parsed = [parse_treatment_condition(n) for n in dataset_names]
    adata.obs["cell_line"] = pd.Categorical([p[0] for p in parsed])
    adata.obs["treatment"] = pd.Categorical([p[1] for p in parsed])
    adata.obs["treatment_class"] = pd.Categorical([p[2] for p in parsed])

    paired_comparisons: dict[str, Any] = {}
    malignant_obs = adata.obs.loc[is_malignant]
    for cell_line, group in malignant_obs.groupby("cell_line", observed=True):
        classes_present = set(group["treatment_class"].unique())
        if "treatment_naive" not in classes_present:
            continue
        naive_scores = group.loc[group["treatment_class"] == "treatment_naive", "resistance_score"]
        for treatment_class in ("drug_exposed", "resistant_derivative"):
            if treatment_class not in classes_present:
                continue
            treated_scores = group.loc[group["treatment_class"] == treatment_class, "resistance_score"]
            treatments_seen = sorted(
                group.loc[group["treatment_class"] == treatment_class, "treatment"].astype(str).unique()
            )
            paired_comparisons[f"{cell_line}__{treatment_class}"] = {
                "cell_line": str(cell_line),
                "treatment_class": treatment_class,
                "treatments": treatments_seen,
                "n_naive_cells": int(naive_scores.shape[0]),
                "n_treated_cells": int(treated_scores.shape[0]),
                "naive_mean_resistance_score": float(naive_scores.mean()),
                "treated_mean_resistance_score": float(treated_scores.mean()),
                "delta_resistance_score": float(treated_scores.mean() - naive_scores.mean()),
                "naive_mean_slfn11": float(
                    adata.obs.loc[group.index[group["treatment_class"] == "treatment_naive"], "slfn11_expression"].mean()
                ),
                "treated_mean_slfn11": float(
                    adata.obs.loc[group.index[group["treatment_class"] == treatment_class], "slfn11_expression"].mean()
                ),
            }

    stats: dict[str, Any] = {
        "component_panels": component_panels,
        "chemosensitivity_marker": CHEMOSENSITIVITY_MARKER,
        "resistant_percentile": config.resistant_percentile,
        "sensitive_percentile": config.sensitive_percentile,
        "resistance_class_counts": {str(k): int(v) for k, v in adata.obs["resistance_class"].astype(str).value_counts().items()},
        "treatment_class_counts": {str(k): int(v) for k, v in adata.obs["treatment_class"].astype(str).value_counts().items()},
        "treatment_counts": {str(k): int(v) for k, v in adata.obs["treatment"].astype(str).value_counts().items()},
        "cell_lines_detected": sorted(adata.obs["cell_line"].astype(str).unique().tolist()),
        "paired_treated_vs_naive_comparisons": paired_comparisons,
    }

    logger.info(
        "Resistance annotation: %s | %d paired treated-vs-naive cell-line comparisons available",
        stats["resistance_class_counts"], len(paired_comparisons),
    )

    return adata, stats


__all__ = ["annotate_resistance", "parse_treatment_condition"]
