"""
CELL-RESET v8.0
================

types.py -- Phase 4 (trajectory) configuration.

Scientific scope note (see module docstrings in pseudotime.py/paga.py):
this is diffusion-map-based pseudotime + PAGA topology only. RNA
velocity (scvelo/cellrank) is NOT implemented -- Phase 1 never captured
spliced/unspliced count layers, so any velocity result would have to be
fabricated from data that does not exist. Pseudotime is explicitly NOT
equated with real biological/chronological time anywhere in this module
or its outputs.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(slots=True)
class NeighborsRebuildConfig:
    """
    Trajectory analysis is restricted to malignant cells (resistance/
    subtype identity is a tumor-cell concept -- see the Phase 3 rigor
    audit's discovery.py fix). The neighbor graph is REBUILT on just
    this subset rather than reusing Phase 3's full-121K-cell induced
    subgraph, which can fragment when a malignant cell's real nearest
    neighbors are non-malignant cells that get dropped.
    """

    use_rep: str = "X_pca_harmony"
    n_neighbors: int = 15
    random_state: int = 0


@dataclass(slots=True)
class DiffmapConfig:
    n_comps: int = 15
    random_state: int = 0


@dataclass(slots=True)
class PAGAConfig:
    groups: str = "leiden"


@dataclass(slots=True)
class PseudotimeConfig:
    """
    Root sensitivity: DPT is run once per entry in `candidate_root_clusters`
    (not just one assumed root), and pairwise Spearman correlation between
    the resulting pseudotime vectors is reported -- this is the "is the
    finding robust to root choice" check the audit explicitly required.
    The FIRST entry is used as the primary/reported root; it must be
    justified in prose wherever this config is used, not treated as
    self-evidently correct.
    """

    candidate_root_clusters: tuple[str, ...] = ()  # populated at runtime from real cluster IDs
    n_dcs: int = 10


@dataclass(slots=True)
class TrajectoryGeneConfig:
    """
    Trajectory-associated gene analysis, done at pseudobulk (sample)
    resolution -- NOT per-cell correlation -- for the same
    pseudoreplication reason cellreset.validation.pseudobulk exists.
    """

    n_pseudotime_bins: int = 5
    min_cells_per_pseudosample: int = 10
    min_pseudosamples: int = 6
    fdr_alpha: float = 0.05
    min_abs_spearman_rho: float = 0.4


@dataclass(slots=True)
class TrajectoryConfig:
    neighbors_rebuild: NeighborsRebuildConfig = field(default_factory=NeighborsRebuildConfig)
    diffmap: DiffmapConfig = field(default_factory=DiffmapConfig)
    paga: PAGAConfig = field(default_factory=PAGAConfig)
    pseudotime: PseudotimeConfig = field(default_factory=PseudotimeConfig)
    trajectory_genes: TrajectoryGeneConfig = field(default_factory=TrajectoryGeneConfig)


__all__ = [
    "NeighborsRebuildConfig", "DiffmapConfig", "PAGAConfig", "PseudotimeConfig",
    "TrajectoryGeneConfig", "TrajectoryConfig",
]
