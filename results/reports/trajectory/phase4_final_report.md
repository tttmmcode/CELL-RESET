# Phase 4 Final Report — Trajectory Analysis Closure

**CELL-RESET v8.0.** Hand-assembled (2026-11-21 provenance note, TRAJ-005/DEF-022) from
`results/reports/trajectory/trajectory_report.json` and
`results/reports/cluster_comparison/cluster5_vs_cluster7.json` (both produced by real runs
against `data/processed/annotated/annotated.h5ad`, 121,227 cells / 113,382 malignant) — no
script in this repository auto-generates this specific `.md`/`.json` pair; every number
below was copied from those two source files, not recomputed, and can be spot-checked
against them directly.

## Headline statement

**Pseudotime ≠ biological time. Cross-sectional single-cell data cannot establish lineage
direction.** Every finding below is reported as what it is — a computational ordering along
a diffusion-map manifold, anchored at a chosen root cell — not as an observed developmental
sequence. No RNA velocity was computed (Phase 1 never captured spliced/unspliced count
layers); none was fabricated.

## Root-invariant findings (survive both independently-justified roots)

- **Cluster 7 is the most pseudotime-distal population from both roots.** Root A (cluster 9,
  largest low-drug-exposure cluster): cluster 7 mean pseudotime 0.461, next-highest 0.177.
  Root B (cluster 0, lowest malignant resistance score): cluster 7 mean pseudotime 0.465,
  next-highest 0.129. This specific result — cluster 7 sitting at the extreme of the
  diffusion manifold — did not change with root choice.
- The malignant-cell neighbor graph is a single connected component (113,382/113,382 cells) —
  no disconnected subpopulations, so pseudotime and PAGA are defined everywhere.

## Root-sensitive findings (NOT robust — do not treat as established)

- **Overall cluster-to-cluster pseudotime ranking is root-dependent.** Pairwise Spearman
  correlation between Root A's and Root B's pseudotime vectors: **ρ = −0.26** (113,382 cells
  compared). Most clusters swap relative order depending on which root is chosen. Only
  cluster 7's extremal position (above) survived this swap.
- Any claim of the form "cluster X precedes cluster Y" beyond the cluster-7-is-distal finding
  is not supported by this analysis and must not be asserted.

## PAGA topology — a genuine negative result

The audit explicitly asked whether topology supports a Root → Cluster 7 (or → Cluster 5)
transition. **It does not, strongly.** Of 45 total cluster-pair edges in the malignant PAGA
graph:

| Edge | Connectivity | Rank (of 45) | Top-quartile? |
|---|---|---|---|
| Cluster 3 ↔ Cluster 4 (strongest edge overall) | 0.540 | 1 | Yes |
| Cluster 9 (Root A) ↔ Cluster 7 | 0.136 | 19 | No |
| Cluster 0 (Root B) ↔ Cluster 7 | 0.045 | 28 | No |
| Cluster 9 (Root A) ↔ Cluster 5 | 0.140 | 17 | No |
| Cluster 0 (Root B) ↔ Cluster 5 | 0.194 | 13 | No |
| Cluster 7 ↔ Cluster 5 | 0.103 | 20 | No |

None of the edges connecting either candidate root, cluster 7, or cluster 5 to each other rank
in the top quartile. The single strongest relationship in the entire malignant compartment is
between clusters 3 and 4 — neither a root nor a priority cluster. **This is reported as-is,
not forced into a narrative.**

## Trajectory-associated genes (pseudobulk-level, 115 pseudo-samples — not per-cell)

1,872/9,306 genes significant (padj<0.05, |Spearman ρ|≥0.4, sample-level replication).

- **Late-pseudotime genes** (toward the cluster-7 end): dominated by DNA-damage-response /
  homologous-recombination genes — **CHEK1, BRCA1, BRCA2, BRIP1**, plus proliferation/
  chromatin genes (EZH2, DTL, CHAF1A, STIL). This is mechanistically coherent with this
  cohort's actual treatment conditions (a CHK1 inhibitor and a PARP inhibitor are both present
  in the real sample metadata) — CLASSIFICATION: **INFERRED**, a plausible mechanistic
  connection, not a proven causal link.
- **Early-pseudotime genes**: dominated by ribosomal-protein genes (RPS/RPL family) and a few
  OXPHOS genes. This pattern is a well-known potential confound — ribosomal-gene correlation
  with pseudotime frequently reflects sequencing depth or cell size differences between
  samples rather than a genuine biological program (CLASSIFICATION: flagged as a plausible
  **technical confound**, not asserted as biology).

## Cluster 5 vs Cluster 7 — cross-referenced against Phase 4 topology

(Full comparison: `results/reports/cluster_comparison/cluster5_vs_cluster7.json`, see also
`results/reports/validation/validation_report.md`.)

- Zero shared genes in the two clusters' top-30 marker lists (Jaccard = 0.0) — transcriptionally
  distinct populations, not the same state sampled twice.
- PAGA connectivity between them is weak (rank 20/45) — not closely topologically linked.
- Cluster 5's marker profile is dominated by canonical dissociation-stress genes (see the
  validation report) — a confound that likely explains much of why it ranked #1 under the
  corrected `priority_score`, independent of anything trajectory-related.

## What Phase 4 demonstrates vs. infers vs. leaves open

| | |
|---|---|
| **OBSERVED** | Malignant-cell diffusion geometry is a single connected structure; cluster 7 sits at its extreme in both tested root framings. |
| **COMPUTED** | PAGA connectivity ranks; pseudobulk-level trajectory-gene correlations; root-pair pseudotime rank correlation (ρ=−0.26). |
| **INFERRED** | Late-pseudotime DDR/HR gene enrichment is mechanistically consistent with this cohort's CHK1i/PARPi exposure. |
| **HYPOTHESIZED / NOT ESTABLISHED** | That cluster 9 (or any tested root) is the true biological origin; that any directional transition into cluster 7 occurred; that pseudotime position reflects real chronological order; RNA velocity-based directionality (not computed — no data for it). |

## Recommended primary trajectory framework going forward

Diffusion pseudotime + PAGA, malignant-cell-only, exactly as implemented — this is the
scientifically appropriate toolset given the data actually available. CellRank/scVelo are
correctly NOT added: both require RNA velocity input this cohort does not have, and using
them without that input would not add real information, only the appearance of more
sophisticated methodology.
