# PKG-002 — Final Claims Audit

Date: 2026-11-21. Checks every claim in `DOC-005_final_report.md` against `phase_status_matrix.md` and `scientific_validity_matrix.md` (both updated today to reflect this session's fixes before this audit was run, so the comparison is against current, not stale, ground truth).

**ADDENDUM 2026-11-24 — this audit's "Pass" on Section 4 is superseded.** A critical defect (DEF-035, `defect_register.md`) was found after this audit was signed off: `depmap_validation.py` mislabeled which gene's real CRISPR data was attached to which gene name. The Section 4 claims this audit passed (HES6's four passing clauses including DepMap, FOS/KLF6's single stress-gene failure, ASCL1's DepMap non-significance) were internally consistent with `reg004_reg005_candidate_evidence.json` *as it stood at the time* — this audit correctly verified traceability, but the source JSON itself was downstream of the bug. This is disclosed as a limit of claims-traceability auditing generally: checking that a report matches its cited artifact does not catch a defect inside the artifact's own generation. Section 4 has been re-audited against the corrected (2026-11-24) `reg004_reg005_candidate_evidence.json`, `reg007_composite_ranked_candidates.csv`, and `reg008_depmap_full30_table.csv`, and DOC-005/the results draft have been rewritten to match. The re-audited claims pass against the corrected sources.

## Method

Read `DOC-005_final_report.md` section by section; for each factual claim, located its supporting row in `phase_status_matrix.md` or `scientific_validity_matrix.md`, or its exact source number in `claim_to_evidence_ledger.md`/`statistics_appendix.md`. Flagged anything not traceable.

## Section-by-section sign-off

| Section | Finding | Sign-off |
|---|---|---|
| Abstract | See "The one documented exception," below | **Flagged, not blocked** |
| 1. Introduction | Research question quoted verbatim from `README.md`; SCLC survival/relapse claims — survival confirmed (ACS/SEER ~9%), relapse timeframe unconfirmed (see `claim_to_evidence_ledger.md` CLM-20b); Rudin 2019 citation confirmed via PubMed | **Pass, with CLM-20b's open item carried forward** |
| 2. Data and Methods | Dataset/cell/gene counts, GRN method, pruning — all match `scientific_validity_matrix.md` Goal A/B rows and `phase_status_matrix.md` Phase 5 rows exactly | **Pass** |
| 3. Cellular-State Findings | VIM-removal rank figures, SCLC-Y ribosomal/ubiquitin finding, priority_ranking contradiction — all match `phase_status_matrix.md` Phase 3 rows (updated today) and `statistics_appendix.md` §1.1 | **Pass** |
| 4. GRN and Candidate Prioritization | 0/30 result, HES6's single failing clause, FOS/KLF6's single failing clause, 22/30 composition-sensitive — all match `reg004_reg005_candidate_evidence.json` and `scientific_validity_matrix.md`'s Goal B rows exactly; never uses "master regulator" or "validated" language | **Pass** |
| 5. Robustness and Confounders | GRN-007/008/011 effect sizes match `statistics_appendix.md` §2-4 exactly | **Pass** |
| 6. DepMap Representativeness | χ²/p-values match REG-003's report and `scientific_validity_matrix.md` exactly | **Pass** |
| 7. Phase 6 Gate | NO-GO, both failing conditions — matches `phase_status_matrix.md` Phase 6 row and `phase6_gate_assessment.md` exactly | **Pass** |
| 8. Limitations | Cross-referenced against `scientific_risk_register.md`'s still-open rows this session (R8/R9/R11/R13/R14/R15/R16/R17/R21/R22/R23/R24); R4/R5/R6/R12/R15/R25 correctly excluded as closed | **Pass** |
| 9. Conclusion | Matches `final_report_results_draft.md`'s own "strongest defensible contribution" framing; no novelty claim made | **Pass** |
| References | Rudin 2019 and the ACS/SEER survival figure independently verified via PubMed/web search this session; van den Brink 2017 and Huynh-Thu 2010 carried from existing code citations, not independently re-verified this session (disclosed as such in the reference list itself) | **Pass, with disclosed verification-depth difference** |

## The one documented exception: the abstract

The student's finalized abstract (used verbatim, per their explicit instruction) contains language that exceeds what `scientific_validity_matrix.md`'s claim ceiling supports when read in isolation from the rest of the report:

- "HES6 emerged as **a leading candidate** ... and **consistent rankings across the analyses**" — `scientific_validity_matrix.md` and `reg004_reg005_candidate_evidence.json` show HES6 is one of three candidates tied for "closest" (passes 4/5 criteria, same as FOS and KLF6), and is specifically **not** consistent across all analyses — it fails the composition-sensitivity test.
- "Together, these findings show HES6 as **a promising candidate** and demonstrate **strong consistency across reliability tests**" — directly in tension with the immediately following sentence about the 12th→18th shift.

This was flagged explicitly, twice, in this conversation, with a word-for-word corrected alternative offered each time. The student responded: *"I'm going to use this version no matter what."* That is their informed decision to make about their own competition submission, not something this audit overrides. **This claims audit's sign-off is: the abstract's wording is a known, flagged, author-authorized exception to the report's own claim ceiling — not an oversight, not silently passed, and not matched by the same imprecision anywhere else in the document.** Sections 1-9 of `DOC-005_final_report.md` consistently use the precise framing (0/30, HES6's one failing criterion stated plainly) specifically so that a judge reading past the abstract encounters the accurate picture.

## Overall sign-off

**PKG-002 complete.** No claim in `DOC-005_final_report.md`'s body (Sections 1-9) exceeds what `phase_status_matrix.md`/`scientific_validity_matrix.md` support. The abstract is a disclosed, author-authorized exception, documented here rather than silently accepted or silently fixed. One open item remains (CLM-20b, the "relapse within 2 years" citation) and is carried forward, not resolved by this audit.
