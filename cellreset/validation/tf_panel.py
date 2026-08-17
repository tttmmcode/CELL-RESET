"""
CELL-RESET v8.0
================

tf_panel.py

Transcription-factor gene-space coverage report for Phase 5 (GRN
inference) readiness.

The problem
------------
Phase 2's 9,306-gene integrated matrix is missing a meaningful fraction
of the SCLC field's named master regulators (NKX2-1, RB1, MYC, POU2F3,
YAP1, NOTCH1/2, ...) -- Phase 2's per-sample min-cells-per-gene filter
drops a sparsely-expressed gene in whichever dataset(s) happen to have
too few expressing cells, and the intersection across 24 datasets
propagates that dropout globally (see
cellreset/annotation/marker_expression.py's docstring for the same
issue affecting Phase 3's marker panels). Phase 5 (GRN inference) needs
a much larger TF panel than Phase 3's ~5-10 subtype TFs -- checking its
coverage now, before Phase 5 starts, avoids discovering the gap only
after a SCENIC run is underway.

This module measures coverage, it does not fix it: the fix (sourcing
the missing genes from Phase 1's raw per-dataset output, exactly as
marker_expression.py already does for Phase 3's smaller panel) is
Phase 5 implementation work, out of scope for this rigor audit.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import logging

import anndata as ad

from cellreset.constants import PROCESSED_DIR, SINGLE_CELL_SUBDIR
from .exceptions import TFPanelError
from .types import TFPanelConfig

logger = logging.getLogger(__name__)

_TF_PANEL_DIR = Path(__file__).resolve().parent.parent / "resources" / "tf_panels"


def load_tf_panel(config: TFPanelConfig | None = None) -> list[str]:
    """Loads the TF gene-symbol panel (see cellreset/resources/tf_panels/PROVENANCE.md)."""

    config = config or TFPanelConfig()
    path = _TF_PANEL_DIR / f"{config.panel_name}.txt"

    if not path.exists():
        raise TFPanelError(f"TF panel file not found: {path}")

    genes = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not genes:
        raise TFPanelError(f"TF panel file is empty: {path}")

    return sorted(set(genes))


def run_tf_coverage_report(
    integrated_var_names: list[str],
    single_cell_dir: Path = PROCESSED_DIR / SINGLE_CELL_SUBDIR,
    config: TFPanelConfig | None = None,
) -> dict[str, Any]:
    """
    Checks TF panel coverage against (a) Phase 2's integrated 9,306-gene
    space and (b) Phase 1's raw per-dataset output (backed-mode
    var_names read only -- no expression matrices are loaded).
    """

    config = config or TFPanelConfig()
    tf_panel = load_tf_panel(config)
    integrated_set = set(integrated_var_names)

    dataset_files = sorted(single_cell_dir.glob("*.h5ad"))
    if not dataset_files:
        raise TFPanelError(f"No Phase 1 raw output found under {single_cell_dir}.")

    per_dataset_var_names: dict[str, set[str]] = {}
    for path in dataset_files:
        try:
            a = ad.read_h5ad(path, backed="r")
            per_dataset_var_names[path.stem] = set(a.var_names)
            a.file.close()
        except Exception as exc:
            logger.warning("Could not read var_names from %s: %s", path, exc)

    tfs_in_integrated = sorted(g for g in tf_panel if g in integrated_set)
    tfs_missing_integrated = sorted(g for g in tf_panel if g not in integrated_set)

    # "present in raw" = present in at least one raw dataset; "present in
    # all usable datasets" = present in every raw dataset checked.
    tfs_in_any_raw = sorted(g for g in tf_panel if any(g in v for v in per_dataset_var_names.values()))
    n_datasets = len(per_dataset_var_names)
    tfs_in_all_raw = sorted(
        g for g in tf_panel
        if sum(g in v for v in per_dataset_var_names.values()) == n_datasets
    )
    tfs_absent_everywhere = sorted(g for g in tf_panel if g not in tfs_in_any_raw)

    priority_status = {}
    for tf in config.sclc_priority_tfs:
        priority_status[tf] = {
            "in_integrated_matrix": tf in integrated_set,
            "in_any_raw_dataset": tf in tfs_in_any_raw,
            "in_all_raw_datasets": tf in tfs_in_all_raw,
            "n_raw_datasets_present": sum(tf in v for v in per_dataset_var_names.values()),
        }
    priority_missing_from_integrated = [tf for tf, s in priority_status.items() if not s["in_integrated_matrix"]]
    priority_recoverable_from_raw = [tf for tf in priority_missing_from_integrated if priority_status[tf]["in_any_raw_dataset"]]
    priority_unrecoverable = [tf for tf in priority_missing_from_integrated if tf not in priority_recoverable_from_raw]

    report = {
        "panel_name": config.panel_name,
        "n_tfs_total": len(tf_panel),
        "n_tfs_in_integrated_matrix": len(tfs_in_integrated),
        "n_tfs_missing_from_integrated_matrix": len(tfs_missing_integrated),
        "n_tfs_present_in_any_raw_dataset": len(tfs_in_any_raw),
        "n_tfs_present_in_all_raw_datasets": len(tfs_in_all_raw),
        "n_tfs_absent_everywhere": len(tfs_absent_everywhere),
        "tfs_absent_everywhere": tfs_absent_everywhere,
        "n_raw_datasets_checked": n_datasets,
        "sclc_priority_tf_status": priority_status,
        "sclc_priority_tfs_missing_from_integrated": priority_missing_from_integrated,
        "sclc_priority_tfs_recoverable_from_raw": priority_recoverable_from_raw,
        "sclc_priority_tfs_unrecoverable": priority_unrecoverable,
    }

    logger.info(
        "TF coverage: %d/%d panel TFs in integrated matrix; %d/%d SCLC-priority TFs missing from integrated "
        "(%d of those recoverable from Phase 1 raw, %d not present anywhere)",
        report["n_tfs_in_integrated_matrix"], report["n_tfs_total"],
        len(priority_missing_from_integrated), len(config.sclc_priority_tfs),
        len(priority_recoverable_from_raw), len(priority_unrecoverable),
    )

    return report


__all__ = ["load_tf_panel", "run_tf_coverage_report"]
