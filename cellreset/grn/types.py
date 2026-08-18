"""
CELL-RESET v8.0
================

types.py -- Phase 5 (GRN / master-regulator discovery) configuration.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(slots=True)
class GenePanelConfig:
    """
    Part E: GRN input gene panel construction.

    TF-side genes come from two sources, kept explicitly distinct and
    documented (never silently mixed): (1) TFs already in Phase 2's
    integrated matrix, normalized fresh from `layers["counts"]` (NOT
    Phase 2's scaled/clipped `.X` -- GRNBoost2 is a tree-based
    regression method and should not see negative/clipped values), and
    (2) TFs recoverable only from Phase 1 raw output, sourced via
    `cellreset.annotation.marker_expression.load_marker_expression`
    (already log1p(size-factor) normalized, same convention as (1)).
    Target genes are the full integrated gene set, same fresh
    log1p(size-factor) normalization as (1).
    """

    tf_panel_name: str = "hs_hgnc_curated_tfs_pyscenic"
    # A recovered (raw-sourced) gene missing from more than this fraction
    # of its cells' source datasets is dropped (mirrors marker_expression.py).
    max_missing_fraction: float = 0.5


@dataclass(slots=True)
class CellScopeConfig:
    """
    Part F: stratified GRN cell-scope subsample.

    Stratifies by (leiden cluster, dataset_name, treatment_class) so
    that sample diversity, cluster diversity, and treatment-exposure
    diversity are all preserved rather than randomly diluted away.
    """

    target_n_cells: int = 25_000
    min_cells_per_stratum_to_keep_whole: int = 10
    random_state: int = 0
    malignant_only: bool = True


@dataclass(slots=True)
class NetworkConfig:
    """
    Part H/I: tree-based GRN inference parameters (native scikit-learn
    GENIE3-equivalent -- see network.py for why arboreto/GRNBoost2 was
    not usable on this environment).
    """

    random_state: int = 0
    verbose: bool = False
    # GENIE3's literature default is a large forest (Huynh-Thu et al.
    # 2010 used 1000); reduced here for a documented pilot-scale run --
    # see priority_targets.py / network.py docstrings for the full
    # runtime-budget rationale. Part J's stability analysis (resampling)
    # is the actual check on whether this is enough trees for stable
    # importances, not an assumption.
    n_estimators: int = 250


@dataclass(slots=True)
class CandidateScoringConfig:
    """Part K: multi-evidence candidate-regulator scoring weights (transparent, not a black box)."""

    min_stability_fraction: float = 0.6  # must appear in >=60% of stability resamples' top-N to count as "stable"
    top_n_for_stability: int = 20
    n_bootstrap_resamples: int = 5


@dataclass(slots=True)
class GRNConfig:
    gene_panel: GenePanelConfig = field(default_factory=GenePanelConfig)
    cell_scope: CellScopeConfig = field(default_factory=CellScopeConfig)
    network: NetworkConfig = field(default_factory=NetworkConfig)
    candidate_scoring: CandidateScoringConfig = field(default_factory=CandidateScoringConfig)


__all__ = ["GenePanelConfig", "CellScopeConfig", "NetworkConfig", "CandidateScoringConfig", "GRNConfig"]
