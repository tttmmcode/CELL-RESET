"""
CELL-RESET v8.0
================

types.py

Configuration for the Phase 3 rigor / statistical-validation layer.
Mirrors cellreset/annotation/types.py's design: plain dataclasses, no
business logic. See each module's docstring for the scientific
rationale behind these defaults.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(slots=True)
class PseudobulkConfig:
    """
    Pseudobulk aggregation + DE parameters.

    The unit of replication is `sample_key` (default "dataset_name" --
    each value is one real GEO/PDX sample, the true independent
    biological replicate in this cohort), NOT individual cells.
    """

    sample_key: str = "dataset_name"
    counts_layer: str = "counts"
    # A (sample, group) pseudo-sample below this many contributing cells
    # is dropped -- too few cells makes the summed-count pseudo-sample an
    # unreliable representative of that sample's true expression.
    min_cells_per_pseudosample: int = 10
    # A comparison below this many pseudo-samples per side is not run
    # (DESeq2's dispersion estimation is unreliable with <2 replicates
    # per group; 3 is the field's conventional practical minimum).
    min_replicates_per_group: int = 3
    alpha: float = 0.05
    # Effect size floor for a gene to be called biologically notable,
    # independent of significance (see Part 5 of the rigor audit --
    # do not rank importance by p-value alone).
    min_abs_log2fc: float = 1.0


@dataclass(slots=True)
class CircularityConfig:
    """
    Marker-panel-overlap sensitivity-analysis parameters.

    Tests whether the VIM gene shared between the SCLC-Y subtype panel
    (YAP1, WWTR1, VIM) and the resistance emt_plasticity component
    (VIM, ZEB1, SNAI2) is inflating the apparent co-occurrence of an
    "SCLC-Y-like, EMT-high, resistance-elevated" cluster 7. See
    circularity.py for the four analysis variants (A: original panels,
    B: VIM removed from SCLC-Y, C: VIM removed from emt_plasticity,
    D: both).
    """

    focal_cluster_key: str = "leiden"
    random_state: int = 0


@dataclass(slots=True)
class SensitivityConfig:
    """
    Threshold-perturbation sensitivity-analysis parameters.

    Perturbation fractions applied multiplicatively to each baseline
    threshold (e.g. 0.75 * (1 - 0.20) = 0.60), per the audit's explicit
    request for approximately -20%/-10%/baseline/+10%/+20%.
    """

    perturbation_fractions: tuple[float, ...] = (-0.20, -0.10, 0.0, 0.10, 0.20)
    focal_cluster_key: str = "leiden"


@dataclass(slots=True)
class TFPanelConfig:
    """
    Transcription-factor gene-space coverage-report parameters.
    """

    panel_name: str = "hs_hgnc_curated_tfs_pyscenic"
    # SCLC-relevant TFs checked explicitly by name in the coverage
    # report, beyond the blanket panel-wide count -- these are the
    # field's named master regulators (Rudin et al. 2019; Gay et al.
    # 2021) plus RB1/MYC-family (canonical SCLC tumor-suppressor/
    # oncogene) and the NOTCH pathway (NE-to-non-NE plasticity driver,
    # Ireland et al. 2020; Lim et al. 2017 Nature).
    sclc_priority_tfs: tuple[str, ...] = (
        "ASCL1", "NEUROD1", "POU2F3", "YAP1", "WWTR1", "NKX2-1", "MYC", "MYCL",
        "MYCN", "RB1", "TP53", "SOX2", "SOX9", "INSM1", "NOTCH1", "NOTCH2",
        "NOTCH3", "HES1", "REST", "PROX1", "FOXA2", "ONECUT2", "ATOH1",
    )


@dataclass(slots=True)
class DepMapConfig:
    """
    DepMap reference-data interface parameters (Phase 5/6 external
    validation resource -- already ingested by Phase 1, unused so far).
    """

    ccle_expression_filename: str = "CCLE_expression.csv"
    crispr_effect_filename: str = "CRISPRGeneEffect.csv"
    sample_info_filename: str = "sample_info.csv"
    # Substring match (case-insensitive) against sample_info's disease
    # columns used to identify SCLC/small-cell-lung-cancer lines.
    sclc_keywords: tuple[str, ...] = ("small cell lung", "sclc")


@dataclass(slots=True)
class ValidationConfig:
    """Full Phase 3 rigor/validation configuration bundle."""

    pseudobulk: PseudobulkConfig = field(default_factory=PseudobulkConfig)
    circularity: CircularityConfig = field(default_factory=CircularityConfig)
    sensitivity: SensitivityConfig = field(default_factory=SensitivityConfig)
    tf_panel: TFPanelConfig = field(default_factory=TFPanelConfig)
    depmap: DepMapConfig = field(default_factory=DepMapConfig)


__all__ = [
    "PseudobulkConfig",
    "CircularityConfig",
    "SensitivityConfig",
    "TFPanelConfig",
    "DepMapConfig",
    "ValidationConfig",
]
