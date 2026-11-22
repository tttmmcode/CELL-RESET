# REG-007: Ranked Candidate Regulators (Composite Evidence Score)

Date: 2026-11-22. Produced in response to a direct request for a ranked list of candidate regulators, biologically justified by real evidence, ahead of the 2026-11-28 deadline.

## Relationship to REG-004/REG-005 — read this first

**REG-005's result is unchanged: 0 of 30 candidates pass its pre-committed, five-clause, all-must-hold decision rule.** That rule was not re-run, re-weighted, or loosened to produce this document. This report answers a different question — not "which candidates clear every one of five independent bars simultaneously" (REG-005's question), but "given all the evidence gathered, how do these 30 already-fully-evidenced candidates rank relative to each other" (a weighted-composite question). Both are legitimate; they are not the same question, and this document does not claim to have found what REG-005 found could not be found.

No candidate outside the already-evidenced top-30 set is introduced here. The weights (equal, 0.20 per axis) were fixed in `reg007_methodology.md`, written and committed before this ranking was computed.

## A new, independent piece of evidence: GRN-012

One genuinely new analysis was run for this ranking: an **independent Spearman rank-correlation network** (`scripts/run_grn_correlation_crosscheck.py`), built from the identical 2,141-cell scope and identical 1,378-TF / 161-target gene panel as the original tree-ensemble (GENIE3-equivalent) network — same cells, same genes, same seed — but using a deliberately simpler, different statistical method (pairwise monotonic correlation instead of tree-ensemble feature importance). 205,087 of a possible 221,858 TF-target pairs were computable (104 TFs had zero expression variance in this cell scope and could not be correlated — disclosed, not silently dropped). This is reported in full in `results/reports/grn012_correlation_crosscheck_2026-11-22/`.

**Why this matters biologically**: a tree ensemble can detect complex, nonlinear, combinatorial relationships that a simple correlation cannot, so the two methods are not expected to agree perfectly. When a gene ranks highly under *both* a sophisticated nonlinear method and a simple, classical linear/monotonic one, that convergence is itself independent evidence — it means the signal is not an artifact of one specific modeling choice.

## The ranked list

| Rank | Gene | Composite score | Tree-ensemble rank | Correlation rank (of 1,274) | DepMap | Stress-gene flag | Composition-stable? |
|---:|---|---:|---:|---:|---|---|---|
| 1 | **HES6** | 0.907 | 12 | 66 | Significant, favors essentiality (padj=1.3×10⁻⁵) | No | **No** (rank shifts 12→18 when dominant sample excluded) |
| 2 | FOS | 0.884 | 1 | 53 | Significant (padj=5.3×10⁻³) | **Yes** | Yes |
| 3 | KLF6 | 0.854 | 13 | 21 | Significant (padj=2.9×10⁻⁴) | **Yes** | Yes |
| 4 | JUN | 0.761 | 3 | 162 | Not significant | **Yes** | Yes |
| 5 | JUNB | 0.758 | 2 | 211 | Not significant | **Yes** | Yes |
| 6 | YBX1 | 0.739 | 4 | 188 | Not significant | No | No (Δ=+9) |
| 7–30 | *(full table)* | — | — | — | — | — | — |

Full 30-row table with every input field: `reg007_composite_ranked_candidates.csv`.

## Reading the top of the list honestly, gene by gene

**HES6 — rank 1.** This is the same gene already identified as the closest near-miss under REG-005 (passing 4 of its 5 clauses). It now also separately ranks in the top 6% (66th of 1,274) under the independent correlation method — a real, converging signal across two different mathematical approaches. Its one disclosed weakness is unchanged and is not hidden by this ranking: its position shifts materially (12→18) when the single largest contributing sample is excluded from the analysis. It is not a stress-gene artifact.

**FOS and KLF6 — ranks 2–3.** Both carry strong DepMap essentiality evidence and strong centrality under both network methods. Both are flagged, prominently and without exception, as members of the dissociation-induced-stress gene panel (van den Brink et al. 2017) — a well-documented technical artifact in single-cell data caused by tissue handling, not necessarily biology. This is a pre-existing finding (GRN-007), not new, and it is why they rank below HES6 in every qualitative discussion in this project's reports despite scoring numerically close here. **The composite score does not resolve this; it is why the flag column exists.**

**JUN/JUNB — ranks 4–5.** Same stress-gene caveat as FOS/KLF6, and additionally not DepMap-significant.

**ASCL1 — rank 18 of 30.** Notably lower than its tree-ensemble centrality alone (rank 7) would suggest, once DepMap non-significance, composition-sensitivity (Δ=+23, the largest instability among the named candidates), and a weak correlation-network rank (823rd of 1,274) are all accounted for. This is consistent with this project's already-reported honest negative finding for the field's most literature-prominent SCLC lineage gene — this ranking does not rehabilitate it.

## What this document licenses and does not license

**Licenses**: presenting this ranked table as the project's candidate-prioritization deliverable, with HES6 as the top-ranked candidate under a transparent, pre-specified, multi-axis composite score, reinforced by a genuinely independent correlation-based cross-check.

**Does not license**: calling any candidate here "validated," "confirmed," or a "master regulator"; treating this ranking as having passed REG-005's stricter bar (it has not, and REG-005's 0/30 finding stands); or citing the composite score without also stating the candidate's stress-gene flag and composition-stability status in the same breath.
