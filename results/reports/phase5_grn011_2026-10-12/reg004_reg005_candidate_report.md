# REG-004 + REG-005 — Full Candidate Evidence and Decision-Rule Outcome

> **DepMap figures below superseded 2026-11-24 (DEF-035)** — a column-mislabeling bug attributed SOX4's real data to "HES6" and ASCL1's to "FOS." The 0/30 decision-rule outcome itself is unchanged (the rule's logic was always correct); which candidate fails on exactly one clause is not (SOX4 and ASCL1, not HES6 alone). The machine-readable companions below (`reg004_reg005_candidate_table.csv`, `reg004_reg005_candidate_evidence.json`) have been regenerated with corrected data — this narrative text has not, and still describes the original, incorrect attribution. See `defect_register.md` DEF-035 and `results/reports/phase5_grn011_2026-10-12/reg007_composite_ranking_report.md` for the corrected narrative.

Date: 2026-10-12. Machine-readable companion: `reg004_reg005_candidate_table.csv`, `reg004_reg005_candidate_evidence.json`. Rule definition (written before being applied): `reg005_decision_rule_definition.md`.

## Methods note (for a reader who does not want to open the JSON files)

Every candidate below is one of the pruned-network (K=20) top-30 regulators by summed importance — the same top-30 this project has consistently used for every full-ranking comparison since GRN-008. For each one, four kinds of evidence were assembled, each from an existing, previously-computed artifact (no new model was fit to build this table):

- **Discovery evidence** — network centrality (rank, summed importance) and independent DE/trajectory gene-set overlap, from the DEF-034-corrected re-scoring (`grn_pruning_report_2026-10-11.json`), not the older, stale `candidate_analysis.json` record.
- **Validation evidence** — DepMap CRISPR essentiality (REG-002), available only for the 15 candidates REG-002 actually tested (exactly the pruned top-15, by historical coincidence of that run's own candidate selection) — every other candidate's validation evidence is marked unavailable, never defaulted to a score.
- **Stability evidence — three separate, independent axes, never merged**:
  - *Seed stability* (GRN-008): rank under a different `ExtraTreesRegressor` random seed, same cells.
  - *Cell-cycle sensitivity* (GRN-011 Sec 1): rank with cell-cycle marker genes excluded from the target panel.
  - *Dominant-dataset composition sensitivity* (GRN-011 Sec 3): rank under a genuine refit excluding the single largest contributing sample (29.1% of the GRN cell scope). This axis also saw its cell count drop ~29%, a confound not separated out by this analysis.
- **Technical association evidence** (GRN-011 Sec 2): residual correlation between the candidate's own expression and sequencing depth/library complexity — reported, never used to penalize a candidate.

A literal, five-clause decision rule (`reg005_decision_rule_definition.md`) was then applied to every candidate: pruned rank ≤15, not a dissociation-stress gene, DepMap-significant with the correct direction, seed-stable, and — the new, independent, mandatory clause this task added — composition-stable under the dominant-dataset exclusion. Each candidate gets one of three outcomes: `MEETS_DISCOVERY_STAGE_CRITERIA`, `DOES_NOT_MEET_CRITERIA` (a measured clause failed), or `INSUFFICIENT_EVIDENCE` (no clause failed, but at least one was never measured for this candidate).

## Result: 0/30 candidates meet the discovery-stage bar

**Every one of the 30 candidates receives `DOES_NOT_MEET_CRITERIA`.** This is not a tuned or softened outcome — the five clause thresholds were fixed before being applied (carried over unchanged from this project's own pre-existing conventions: the registry's literal "top-15"/"not stress"/"DepMap-significant" wording, and the `MATERIAL_CHANGE_RANK_THRESHOLD=5` already used identically throughout GRN-007/008/011). No threshold was adjusted after seeing this result.

### The three closest candidates (fail exactly one clause)

| Candidate | Pruned rank | The one failing clause | Every other clause |
|---|---:|---|---|
| **HES6** | 12 | **Dominant-dataset composition stability** (rank 12→18, Δ=+6) | Centrality ✓, not-stress ✓, DepMap-significant ✓ (padj=1.3×10⁻⁵), seed-stable ✓ (Δ=0) |
| **FOS** | 1 | Not-a-dissociation-stress-gene (FOS is in the GRN-007 panel) | Centrality ✓, DepMap-significant ✓ (padj=5.3×10⁻³), seed-stable ✓, **composition-stable ✓** (Δ=+1) |
| **KLF6** | 13 | Not-a-dissociation-stress-gene (KLF6 is in the GRN-007 panel) | Centrality ✓, DepMap-significant ✓ (padj=2.9×10⁻⁴), seed-stable ✓, composition-stable ✓ (Δ=−4) |

**HES6 is the only one of these three that fails specifically on the new composition-sensitivity clause** — the clause this task mandated. FOS and KLF6 fail on an already-known, already-disclosed reason (dissociation-stress-panel membership) that predates this session. This is a materially informative distinction: HES6's path to ever meeting this rule runs through resolving (or further characterizing) composition sensitivity specifically, not through anything newly discovered this session about DepMap or seed stability.

### The rest (fail 2+ clauses)

Every other candidate fails on a combination of: not being DepMap-tested at all (ranks 16-30, 15 candidates), DepMap-tested but not significant (JUN, JUNB, YBX1, SOX4, SOX11, ASCL1, HMGN3, EGR1, ATF3, ZNF90, DLX5, JUND — 12 of the 15 tested), and/or composition sensitivity (**22 of 30** candidates show a >5-position rank change under the dominant-dataset exclusion — composition sensitivity is the norm, not the exception, across this network's top-30, though HES6/YBX1/ASCL1's +6/+9/+23 are not the most extreme shifts in the full list — several lower-ranked candidates, e.g. SOX11 (+168) and ZNF706 (+121), show far larger absolute changes). Full per-candidate, per-clause detail is in `reg004_reg005_candidate_table.csv`.

## Full candidate table (abbreviated; see the CSV for all columns)

| Rank | Candidate | Stress gene? | DepMap sig. | Seed Δ | Composition Δ | Depth/complexity flagged | REG-005 status |
|---:|---|---|---|---:|---:|---|---|
| 1 | FOS | Yes | Yes | 0 | +1 | Yes | DOES_NOT_MEET (stress) |
| 2 | JUNB | Yes | No | 0 | +2 | No | DOES_NOT_MEET (stress, DepMap) |
| 3 | JUN | Yes | No | 0 | 0 | No | DOES_NOT_MEET (stress, DepMap) |
| 4 | YBX1 | No | No | 0 | **+9** | Yes | DOES_NOT_MEET (DepMap, composition) |
| 7 | ASCL1 | No | No | 0 | **+23** | No | DOES_NOT_MEET (DepMap, composition) |
| 12 | **HES6** | No | Yes | 0 | **+6** | Yes | **DOES_NOT_MEET (composition only)** |
| 13 | KLF6 | Yes | Yes | 0 | −4 | Yes | DOES_NOT_MEET (stress only) |
| 16-30 | (15 others) | mixed | not tested | mixed | mixed | mixed | DOES_NOT_MEET (rank>15, not DepMap-tested, usually also composition-sensitive) |

## Interpretation — what this does and does not mean

- **This is not evidence that HES6, or any candidate, is biologically unimportant.** The rule is a conservative, literal, pre-committed screen for "sufficient, multi-axis computational evidence to call a candidate discovery-stage-prioritized" — it is not a biological validity test, and a 0/30 result reflects the rule's conservatism (five independent requirements, all carried over from pre-existing project conventions) at least as much as it reflects anything about the candidates themselves.
- **No candidate is a "validated regulator," "master regulator," or causally linked to chemoresistance** — this was already true before this analysis and remains true after it; the rule's own output never uses that language for any outcome.
- **The composition-sensitivity clause did real, visible work**: it is the sole disqualifying clause for HES6 and one of two disqualifying clauses for YBX1 and ASCL1 — exactly the outcome this task's mandatory, independent clause was designed to surface, not to average away.
- **This result should be revisited, not treated as final**, if any of the explicitly deferred analyses are later completed: the exhaustive 24-way leave-one-dataset-out sweep (would clarify whether HES6's composition sensitivity is specific to the one dominant sample or general), a composition-matched cell-count control (would separate the composition effect from the simultaneous 29% cell-count reduction), or external cross-dataset validation (not yet attempted anywhere in this project).
