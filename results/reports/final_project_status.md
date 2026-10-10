# CELL-RESET v8.0 — Final Project Status

*Synthesizes: `project_status/current_project_status.md`, `trajectory/phase4_final_report.md`,
`grn/tf_coverage_report.md`, `grn/grn_analysis_report.md`, `grn/master_regulator_report.md`,
`validation/validation_report.md`, `storage/storage_audit.md`, and
`cluster_comparison/cluster5_vs_cluster7.json` — all produced by real code run against real
data this session.*

## 1. Current project health score: **65/100**

Slightly down from the prior audit's 68/100 — not because anything broke, but because this
cycle's honest work (fixing the resistance-averaging bug, running real falsification tests,
finding the dissociation-artifact confound in cluster 5, getting a negative PAGA result)
replaced several optimistic assumptions with harder, more qualified truths. That is the
correct direction for the score to move under genuine rigor.

## 2–7. Phase status

| Phase | Status |
|---|---|
| **2. Phase 1** | COMPLETE WITH CAVEATS |
| **3. Phase 2** | COMPLETE |
| **4. Phase 3** | COMPLETE WITH SCIENTIFIC CAVEATS (one real bug found and fixed this cycle) |
| **5. Phase 4** | IMPLEMENTED, RUN, CONDITIONAL — mechanics solid, specific transition hypothesis NOT supported |
| **6. Phase 5** | NOT STARTED — toolchain investigated and scoped, TF panel ready, inference not run |
| **7. Phase 6** | NOT STARTED — blocked by Phase 5 |

## 8–9. Tests

**8. Total: 202. 9. Failed: 0.** (0 skipped.)

## 10. Reproducibility status

Strong for everything with a fixed seed (all of Phase 1–3, pseudobulk DE, circularity/
sensitivity sweeps). Phase 4's pseudotime is deterministic per root but **root-sensitive**
(ρ=−0.26 between two independently-justified roots) — this is a scientific-robustness
limitation, not a reproducibility failure; the same root always gives the same answer.

## 11. Statistical rigor status

Materially improved: cell-level pseudoreplication fixed via real sample-level pseudobulk DE
(pydeseq2), verified on synthetic data with a known planted effect before trusting it on real
data. Remaining limitation: 7–24 replicates per comparison group is adequate to run DESeq2
correctly but not enough to claim population-level generalizability without an independent
cohort.

## 12. Biological rigor status

Improved via active falsification: the resistance-score/malignant-fraction bug was found and
fixed (not just documented); the VIM-overlap circularity check, threshold-perturbation sweep,
and leave-one-sample-out sensitivity all ran on real data and are reported honestly, including
where they show robustness and where they show ambiguity (cluster 5's dissociation-artifact
confound).

## 13. Cluster 5 assessment

10,322 cells, 94% malignant. Near-baseline resistance score (0.056 SD). **Its defining
marker signature (top-20 DE genes) is dominated by canonical dissociation-induced stress/
immediate-early genes** (FOS, JUN, JUNB, FOSB, EGR1, ATF3, heat-shock genes) — flagged as a
likely technical artifact (van den Brink et al. 2017), not confirmed biology. Not enriched for
drug exposure (8.9%, below the ~19% cohort baseline). Extremely stable under leave-one-sample-
out (not driven by any single sample) — consistent with a broadly-recurring technical
phenomenon.

## 14. Cluster 7 assessment

1,801 cells, 34% malignant. Highest malignant-only resistance score of any cluster (0.315 SD),
robust to VIM removal, threshold perturbation, and malignant-only restriction. Enriched for
drug-exposed/resistant-derivative samples (27.3%, above the ~19% baseline). Not artifact-
flagged on the dissociation-stress check. Dominant subtype SCLC-Y, driven mainly by elevated
EMT/plasticity score. Not single-sample-driven, though its leave-one-out sensitivity (max
Δ=38% of its own value) is larger than cluster 5's — expected given its smaller n.

## 15. Whether Cluster 5 and 7 appear related

**No — they are transcriptionally distinct populations** (zero shared genes in their top-30
markers; weak PAGA connectivity, rank 20/45). Best-fit classification: not a continuum, not
contamination-of-one-type; cluster 5's high composite-priority ranking is best explained as
substantially artifact-driven rather than reflecting the same or an adjacent biological program
to cluster 7.

## 16. Trajectory conclusions

Cluster 7 is the most pseudotime-distal malignant population from two independently-justified
roots (robust). Overall cluster ordering is root-sensitive (ρ=−0.26, not robust). PAGA does
**not** strongly support any tested root→cluster-7 or root→cluster-5 transition (genuine
negative result — none of the tested edges are top-quartile; the single strongest edge in the
graph is unrelated, cluster 3↔4). Late-pseudotime genes are DDR/homologous-recombination-
pathway-enriched (CHEK1, BRCA1, BRCA2, BRIP1) — mechanistically plausible given this cohort's
real CHK1i/PARPi exposure, but not proof of a causal or temporal relationship. **Pseudotime is
not biological time**; no directionality claim is made.

## 17. TF coverage

1,390-TF reference panel (pySCENIC's curated Lambert et al. 2018-derived list, real source
documented). 678 already usable in the integrated matrix; 712 more recoverable from Phase 1 raw
data via existing infrastructure (of which 6 are named SCLC regulators: POU2F3, NKX2-1, MYC,
MYCN, FOXA2, ATOH1). 5 named regulators (YAP1, RB1, NOTCH1/2/3) are genuinely absent from every
one of the 27 raw datasets — a real data-coverage gap, not fixable by re-sourcing.

## 18. GRN status

**Not started.** Toolchain investigated: pySCENIC's dependency graph resolves on this Python
3.14.5 environment (numba/llvmlite already present and functional), but its motif-database
requirement is a storage/authorization risk. **Recommendation: start with arboreto/GRNBoost2**
(no database download needed), add pySCENIC's motif-based regulon pruning as a later, additive
step if authorized. Expanded TF+target gene panel and a principled stratified cell-subsampling
design are specified but not yet built/executed.

## 19. Candidate master regulators

**Zero.** None should exist yet — no GRN has been inferred. A 3-tier scoring framework
(discovery score / validation score / final priority score, explicitly non-circular) is
designed and documented, ready for use once Phase 5 produces real candidates.

## 20. DepMap validation

Interface built and verified: 77 real SCLC cell lines (corrected from a prior erroneous count
of 235), 26 with CRISPR dependency data, 50 with expression data, keyed on `DepMap_ID`.
**Not yet used for any hypothesis test** — correctly deferred until real candidate regulators
exist, avoiding a circularity risk.

## 21. External validation status

Not performed. No independent public SCLC dataset has been downloaded or evaluated this cycle
(correctly deferred per authorization requirements). Remains the single highest-value
unaddressed item for strengthening any claim beyond this one PDX cohort.

## 22. Remaining scientific limitations

- Single PDX cohort; no measured drug-response phenotype (IC50/viability) anywhere in the data.
- Cluster 5's artifact confound raises a broader question: has the dissociation-stress signal
  contaminated other clusters' scores too, just less dominantly? Not yet systematically checked.
- Root-sensitivity in Phase 4 limits any directional trajectory claim.
- No GRN yet, so no mechanistic regulatory story yet — everything upstream of that remains
  descriptive/associative, not mechanistic.

## 23. Remaining technical limitations

- pySCENIC not installed (investigated, not executed); full disk-footprint not yet measured.
- Free disk space trended down this session (~20GB→~18GB) for reasons not fully attributable to
  this project's own operations — worth independently monitoring before a large GRN run.
- `data/processed/Raw.h5ad` (208MB) and a few other flagged files remain undeleted pending your
  authorization.

## 24. Storage usage

~18–19GB free of 237GB total disk; `data/processed/` ~14GB; project total ~21.8GB (unchanged
in aggregate this session — only code and small JSON reports were added). Full detail:
`storage/storage_audit.md`.

## 25. Git status

Branch `main`, 6 commits before this cycle's final commit (see below), working tree clean
after committing this cycle's work (cluster_comparison.py, scripts/, new reports, tests).

## 26. Required next steps

1. Decide whether to revise the `priority_score` composite formula to account for the
   dissociation-stress confound (documented, not yet done).
2. Measure `arboreto`'s actual disk footprint, then install and smoke-test it on a small slice
   before any full run (Test 6/7 in the original request — not yet performed).
3. Build the expanded TF+target gene panel for GRN input.
4. Draw and save the stratified malignant-cell subsample per the documented design.
5. Identify a specific candidate external SCLC dataset for validation (not yet named).

## 27. Optional improvements

- Systematically check whether the dissociation-stress signal partially confounds any *other*
  cluster's scores, not just cluster 5's.
- Alias-mapping layer for the TF panel, only needed if a future gene list arrives in a
  non-HGNC-symbol format.

## 28. ISEF-readiness assessment

Improved in defensibility, not yet in "finished result." A judge asking "could this be a
technical artifact?" now has a real, pre-emptive answer for cluster 5 (yes, likely partially,
and here's the evidence) rather than a hand-wave — that is a meaningfully stronger position
than before, even though it removes one of the two headline clusters from serious contention.
Still not competitive at the top tier: no GRN, no external validation, no functional evidence
yet.

## 29. Whether Phase 5 is complete

**No.** Scoped and de-risked, not executed.

## 30. Whether Phase 6 can begin

**No.** Fully blocked by Phase 5.

---

## Final Decision: **C. CONDITIONAL GO**

Not (A) — no GRN evidence exists yet, so the strongest requirement for "ready for Phase 6"
cannot be met. Not (D) — nothing is scientifically or technically broken; every test passes,
every negative result is a real finding rather than a blocker, and a clear, de-risked path to
Phase 5 exists. **Conditional on**: resolving the `priority_score` formula's artifact
sensitivity (or at minimum documenting it prominently wherever cluster rankings are cited
downstream) before Phase 5 selects which cell populations to prioritize in GRN interpretation.

**Most important next step**: measure `arboreto`'s real disk footprint and run a small-scale
GRNBoost2 smoke test (Test 6 from the original request) — the first concrete, boundable unit of
Phase 5 work, deliberately scoped smaller than a full GRN run so it can be verified before
committing more time/storage to it.
