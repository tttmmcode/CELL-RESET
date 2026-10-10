# Master Regulator Report

**CELL-RESET v8.0.** Status: **NOT YET POSSIBLE.** Master regulator discovery requires a GRN
(Part J) as its direct input, and no GRN has been inferred yet (see `grn_analysis_report.md`).
Reporting this honestly rather than nominating "candidate regulators" from marker-gene lists
or trajectory-associated genes alone would violate the project's own stated multi-criteria
requirement — a gene must show evidence across regulon activity, network connectivity,
trajectory/state association, *and* ideally functional (DepMap) support before being called a
candidate regulator, not merely because it is differentially expressed or a famous SCLC gene.

## What exists that will feed this report once Phase 5 runs

- **TF panel and coverage**: complete (`tf_coverage_report.md`) — 1,390 candidate TFs, 678
  already usable, up to 718 more recoverable from raw data.
- **Differential-expression evidence already available as one input dimension** (not
  sufficient alone): pseudobulk DE cluster 7 vs other malignant (731 genes), cluster 7 vs
  cluster 9 (635 genes), cluster 5 vs cluster 7 (786 genes), drug-exposed vs naive (107 genes),
  and pseudobulk-level trajectory-associated genes (1,872 genes, dominated by DDR/HR pathway
  members at the late-pseudotime end — CHEK1, BRCA1, BRCA2, BRIP1). None of these lists should
  be treated as "candidate master regulators" on their own; DE status is one of the 12 planned
  scoring criteria, not a substitute for the whole score.
- **DepMap interface**: built and ready (`cellreset.validation.depmap_interface`) — 77 verified
  SCLC lines, 26 with CRISPR dependency data, 50 with expression data. **Not yet queried against
  any candidate** — correctly deferred, since testing against DepMap before real candidates
  exist would itself be a circularity risk (picking genes because they look good in DepMap,
  then "discovering" them again as regulators).

## Planned scoring framework (designed, not yet computed)

Consistent with the audit's explicit requirement to separate these three scores and avoid
circularity:

- **DISCOVERY SCORE**: regulon activity + differential regulon activity (cluster 5 vs 7 vs 9,
  drug-exposed vs naive, trajectory early vs late) + network connectivity (regulon size) +
  trajectory association — computed entirely from the GRN/regulon output, no DepMap or
  literature input.
- **VALIDATION SCORE**: DepMap CRISPR dependency evidence in the 26/77 SCLC lines with data +
  expression consistency across the 50/77 with expression data — computed entirely from DepMap,
  independent of the discovery score's inputs.
- **FINAL PRIORITY SCORE**: an explicit, documented combination of the two above (not a black
  box) — a candidate must clear a reasonable bar on both axes to be called high-priority, not
  just one.

No scores currently exist in any of these three categories.

## Verdict

Zero master regulator candidates are reported here. This report exists to define exactly
what evidence a candidate will need before being named, so that when Phase 5/GRN work
produces candidates, they are held to this standard rather than nominated informally.
