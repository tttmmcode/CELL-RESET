"""
CELL-RESET v8.0
================

subtype.py

Part 7 of the Phase 3 checklist: SCLC molecular subtype annotation
(SCLC-A/ASCL1, SCLC-N/NEUROD1, SCLC-P/POU2F3, SCLC-Y/YAP1) with
hybrid/transitional and ambiguous/non-NE state detection.

Classification logic (applied to malignant cells only -- subtype
identity is a tumor-cell concept):
- "hybrid_X_Y": the top two subtype scores are within `hybrid_margin`
  of each other and the top score clears threshold -- a real, literature
  -recognized phenomenon (SCLC tumors are known to contain mixed-subtype
  and transitional populations, e.g. Ireland et al. 2020 Cancer Cell).
- "NE_indeterminate": pan-neuroendocrine score is high but no single
  subtype TF program dominates -- biologically interesting: consistent
  with a transitional/plasticity state, not a scoring failure. Prioritize
  these for Phase 4/5/6 (see discovery.py).
- "ambiguous_non_NE": both pan-NE score and every subtype score are low
  -- either a dedifferentiated/non-NE malignant state or a cell type this
  panel doesn't capture well.
- "SCLC-A"/"SCLC-N"/"SCLC-P"/"SCLC-Y": clear single-subtype call.
- "non_malignant": cell_type annotation (celltype.py) already excluded
  this cell from the malignant compartment.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import SubtypeAnnotationError
from .marker_expression import score_genes_n_bins
from .types import NEUROENDOCRINE_MARKERS, SCLC_SUBTYPE_MARKERS, SubtypeConfig

logger = logging.getLogger(__name__)


def annotate_sclc_subtypes(
    adata: "AnnData",
    marker_adata: "AnnData",
    config: SubtypeConfig | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Requires `adata.obs["is_malignant"]` (see celltype.annotate_cell_types,
    run first). Writes `score_SCLC-*`, `score_NE`, and
    `adata.obs["sclc_subtype"]`. Returns `(adata, stats)`.
    """

    config = config or SubtypeConfig()

    if "is_malignant" not in adata.obs.columns:
        raise SubtypeAnnotationError("adata.obs['is_malignant'] not found -- run annotate_cell_types() first.")
    if not adata.obs_names.equals(marker_adata.obs_names):
        raise SubtypeAnnotationError("adata and marker_adata obs_names do not match -- cannot annotate subtypes.")

    subtype_names = list(SCLC_SUBTYPE_MARKERS.keys())
    panels_used: dict[str, list[str]] = {}

    for subtype, genes in SCLC_SUBTYPE_MARKERS.items():
        available = [g for g in genes if g in marker_adata.var_names]
        if not available:
            raise SubtypeAnnotationError(f"No marker genes available for subtype '{subtype}'.")
        panels_used[subtype] = available
        n_bins = score_genes_n_bins(marker_adata.n_vars)
        try:
            sc.tl.score_genes(marker_adata, available, score_name=f"score_{subtype}", use_raw=False, random_state=0, n_bins=n_bins)
        except Exception as exc:
            raise SubtypeAnnotationError(f"score_genes failed for subtype '{subtype}': {exc}") from exc
        adata.obs[f"score_{subtype}"] = marker_adata.obs[f"score_{subtype}"].to_numpy()

    ne_available = [g for g in NEUROENDOCRINE_MARKERS if g in marker_adata.var_names]
    if not ne_available:
        raise SubtypeAnnotationError("No pan-neuroendocrine marker genes available.")
    sc.tl.score_genes(
        marker_adata, ne_available, score_name="score_NE", use_raw=False, random_state=0,
        n_bins=score_genes_n_bins(marker_adata.n_vars),
    )
    adata.obs["score_NE"] = marker_adata.obs["score_NE"].to_numpy()

    scores_arr = adata.obs[[f"score_{s}" for s in subtype_names]].to_numpy()
    order = np.argsort(-scores_arr, axis=1)
    row_idx = np.arange(scores_arr.shape[0])
    top1_idx, top2_idx = order[:, 0], order[:, 1]

    subtype_names_arr = np.array(subtype_names)
    top1_name = subtype_names_arr[top1_idx]
    top2_name = subtype_names_arr[top2_idx]
    top1_val = scores_arr[row_idx, top1_idx]
    top2_val = scores_arr[row_idx, top2_idx]
    margin = top1_val - top2_val

    is_malignant = adata.obs["is_malignant"].to_numpy()
    ne_score = adata.obs["score_NE"].to_numpy()

    is_hybrid = (margin <= config.hybrid_margin) & (top1_val > config.subtype_score_threshold)
    is_low_subtype = top1_val <= config.subtype_score_threshold
    is_low_ne = ne_score <= config.neuroendocrine_score_threshold

    subtype_call = np.empty(adata.n_obs, dtype=object)
    subtype_call[:] = top1_name  # default: clear single-subtype call
    subtype_call[is_hybrid] = np.array(
        [f"hybrid_{a}_{b}" for a, b in zip(top1_name[is_hybrid], top2_name[is_hybrid])]
    )
    subtype_call[is_low_subtype & is_low_ne] = "ambiguous_non_NE"
    subtype_call[is_low_subtype & ~is_low_ne] = "NE_indeterminate"
    subtype_call[~is_malignant] = "non_malignant"

    adata.obs["sclc_subtype"] = pd.Categorical(subtype_call)
    adata.obs["subtype_margin"] = margin
    adata.obs["subtype_top_score"] = top1_val

    # .astype(str) drops the Categorical dtype's memory of unobserved
    # category levels (e.g. "non_malignant" would otherwise show up with
    # count 0 when counting only the malignant subset).
    malignant_counts = adata.obs.loc[is_malignant, "sclc_subtype"].astype(str).value_counts().to_dict()
    all_counts = adata.obs["sclc_subtype"].astype(str).value_counts().to_dict()

    stats: dict[str, Any] = {
        "panels_used": panels_used,
        "pan_ne_markers_used": ne_available,
        "hybrid_margin": config.hybrid_margin,
        "subtype_score_threshold": config.subtype_score_threshold,
        "neuroendocrine_score_threshold": config.neuroendocrine_score_threshold,
        "subtype_counts_malignant_only": {str(k): int(v) for k, v in malignant_counts.items()},
        "subtype_counts_all_cells": {str(k): int(v) for k, v in all_counts.items()},
        "n_hybrid": int(is_hybrid.sum()),
        "n_NE_indeterminate": int(((is_low_subtype & ~is_low_ne) & is_malignant).sum()),
        "n_ambiguous_non_NE": int(((is_low_subtype & is_low_ne) & is_malignant).sum()),
    }

    logger.info(
        "SCLC subtype annotation (malignant cells): %s",
        stats["subtype_counts_malignant_only"],
    )

    return adata, stats


__all__ = ["annotate_sclc_subtypes"]
