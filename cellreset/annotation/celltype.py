"""
CELL-RESET v8.0
================

celltype.py

Part 6 of the Phase 3 checklist: malignant vs. immune vs. stromal
cell-type annotation via marker-gene scoring (sc.tl.score_genes) on the
Phase-1-sourced marker expression companion object (see
marker_expression.py -- CELL_TYPE_MARKERS genes are largely absent from
the 9,306-gene integrated space).

Malignant SCLC tumor cells are epithelial-neuroendocrine and, crucially,
PTPRC (CD45) negative -- every non-malignant hematopoietic lineage here
is PTPRC positive. A cell is called malignant if its neuroendocrine/
epithelial marker score clears threshold AND it is not PTPRC+; among the
remaining (candidate non-malignant) cells, each is assigned to whichever
lineage panel (T cell, B cell, myeloid, NK, fibroblast, endothelial)
scores highest, provided that score clears a floor -- otherwise
"unclassified".
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

import numpy as np
import pandas as pd
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .exceptions import CellTypeAnnotationError
from .marker_expression import score_genes_n_bins
from .types import CELL_TYPE_MARKERS, IMMUNE_GATE_MARKER, CellTypeConfig

logger = logging.getLogger(__name__)

_MALIGNANT_PANEL = "malignant_ne"
_NON_MALIGNANT_LINEAGES = tuple(l for l in CELL_TYPE_MARKERS if l != _MALIGNANT_PANEL)


def annotate_cell_types(
    adata: "AnnData",
    marker_adata: "AnnData",
    config: CellTypeConfig | None = None,
) -> tuple["AnnData", dict[str, Any]]:
    """
    Scores every CELL_TYPE_MARKERS panel on `marker_adata`, writes
    `score_<lineage>` columns onto `adata.obs`, and assigns
    `adata.obs["cell_type"]` / `adata.obs["is_malignant"]`. `adata` and
    `marker_adata` must share identical obs_names/order (guaranteed by
    marker_expression.load_marker_expression). Returns `(adata, stats)`.
    """

    config = config or CellTypeConfig()

    if not adata.obs_names.equals(marker_adata.obs_names):
        raise CellTypeAnnotationError("adata and marker_adata obs_names do not match -- cannot annotate cell types.")

    panels_used: dict[str, list[str]] = {}
    for lineage, genes in CELL_TYPE_MARKERS.items():
        available = [g for g in genes if g in marker_adata.var_names]
        if not available:
            logger.warning("No marker genes available for lineage '%s' -- skipping.", lineage)
            continue
        panels_used[lineage] = available
        n_bins = score_genes_n_bins(marker_adata.n_vars)
        try:
            sc.tl.score_genes(marker_adata, available, score_name=f"score_{lineage}", use_raw=False, random_state=0, n_bins=n_bins)
        except Exception as exc:
            raise CellTypeAnnotationError(f"score_genes failed for lineage '{lineage}': {exc}") from exc
        adata.obs[f"score_{lineage}"] = marker_adata.obs[f"score_{lineage}"].to_numpy()

    if _MALIGNANT_PANEL not in panels_used:
        raise CellTypeAnnotationError("Malignant/NE marker panel unavailable -- cannot annotate cell types.")

    if IMMUNE_GATE_MARKER in marker_adata.var_names:
        ptprc_expression = np.asarray(marker_adata[:, IMMUNE_GATE_MARKER].X).ravel()
    else:
        logger.warning("Immune gate marker '%s' unavailable -- malignancy calls rely on NE score alone.", IMMUNE_GATE_MARKER)
        ptprc_expression = np.zeros(adata.n_obs, dtype=np.float32)
    adata.obs["ptprc_expression"] = ptprc_expression

    malignant_score = adata.obs[f"score_{_MALIGNANT_PANEL}"].to_numpy()
    is_malignant = (malignant_score > config.malignant_score_threshold) & (
        ptprc_expression <= config.immune_ptprc_expressed_threshold
    )

    available_lineages = [l for l in _NON_MALIGNANT_LINEAGES if l in panels_used]
    lineage_score_cols = [f"score_{l}" for l in available_lineages]
    lineage_scores = adata.obs[lineage_score_cols]
    best_lineage = lineage_scores.idxmax(axis=1).str.replace("score_", "", regex=False)
    best_lineage_score = lineage_scores.max(axis=1)

    cell_type = np.where(
        is_malignant,
        "malignant_NE_tumor",
        np.where(best_lineage_score.to_numpy() > config.lineage_score_threshold, best_lineage.to_numpy(), "unclassified"),
    )

    adata.obs["cell_type"] = pd.Categorical(cell_type)
    adata.obs["is_malignant"] = is_malignant

    # .astype(str) before value_counts() drops the Categorical dtype's
    # memory of unobserved category levels, so the report only lists
    # populations that actually occur (no misleading "0" entries).
    population_counts = adata.obs["cell_type"].astype(str).value_counts().to_dict()

    stats: dict[str, Any] = {
        "panels_used": panels_used,
        "malignant_score_threshold": config.malignant_score_threshold,
        "immune_ptprc_expressed_threshold": config.immune_ptprc_expressed_threshold,
        "lineage_score_threshold": config.lineage_score_threshold,
        "n_malignant": int(is_malignant.sum()),
        "n_non_malignant": int((~is_malignant).sum()),
        "malignant_fraction": float(is_malignant.mean()),
        "population_counts": {str(k): int(v) for k, v in population_counts.items()},
    }

    logger.info(
        "Cell-type annotation: %d/%d cells (%.1f%%) malignant; populations: %s",
        stats["n_malignant"], adata.n_obs, stats["malignant_fraction"] * 100, stats["population_counts"],
    )

    return adata, stats


__all__ = ["annotate_cell_types"]
