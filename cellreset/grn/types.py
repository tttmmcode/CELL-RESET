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
    # Degree of joblib parallelism across target-gene regressions.
    # Default -1 (all cores) is unchanged from every prior run in this
    # project's history -- this field is purely an execution-strategy
    # knob (process count), not a statistical-method parameter: it
    # does not change n_estimators, max_features, random_state, or any
    # fitted value. Added 2026-10-11 (Phase 5/GRN-008) because joblib's
    # loky backend spawns one OS PROCESS per worker, each paying its
    # own Python/numpy/sklearn import overhead (roughly 100-300MB) --
    # at n_jobs=-1 on an 8-core machine that is ~1-2GB of baseline
    # process overhead before any tree is grown, which is the leading
    # hypothesis for why two prior full-scale refits failed with
    # MemoryError at 1.2GB and 3.1GB free (see defect_register.md's
    # DEF-028 addendum). Lowering n_jobs trades wall-clock time for
    # peak memory; it does not change what is being measured.
    n_jobs: int = -1


@dataclass(slots=True)
class CandidateScoringConfig:
    """Part K: multi-evidence candidate-regulator scoring weights (transparent, not a black box)."""

    min_stability_fraction: float = 0.6  # must appear in >=60% of stability resamples' top-N to count as "stable"
    top_n_for_stability: int = 20
    n_bootstrap_resamples: int = 5


@dataclass(slots=True)
class PruningConfig:
    """
    Part J2: top-K-per-target edge pruning (DEF-006/GRN-004).

    Edges are pruned per TARGET, not globally and not per-TF. Each
    target's ExtraTreesRegressor.feature_importances_ sum to 1.0 by
    construction (a property of how sklearn normalizes tree-ensemble
    importances, verified empirically on the Gate D output: every one
    of the 161 targets' per-target importance sum falls in
    0.99999994-0.99999997). That makes importances directly comparable
    ONLY within a single target's own regression -- a TF's importance
    for target A is not comparable to a different TF's importance for
    target B, because the two targets may differ in how concentrated
    or diffuse their true regulatory signal is (and in R^2, which
    feature_importances_ does not reflect at all). A single global
    top-K over all edges would therefore silently favor targets whose
    importance happens to concentrate on few TFs, which is not a valid
    basis for cross-target regulator ranking. Top-K-per-target avoids
    this by asking a well-posed question for each target independently:
    "which TFs best explain this target's expression, relative to all
    other candidate TFs considered for this same target?"
    """

    top_k_per_target: int = 20


@dataclass(slots=True)
class GRNConfig:
    gene_panel: GenePanelConfig = field(default_factory=GenePanelConfig)
    cell_scope: CellScopeConfig = field(default_factory=CellScopeConfig)
    network: NetworkConfig = field(default_factory=NetworkConfig)
    candidate_scoring: CandidateScoringConfig = field(default_factory=CandidateScoringConfig)
    pruning: PruningConfig = field(default_factory=PruningConfig)


__all__ = [
    "GenePanelConfig", "CellScopeConfig", "NetworkConfig", "CandidateScoringConfig", "PruningConfig", "GRNConfig",
]
