# REG-003 — DepMap SCLC-Line Subtype Representativeness Check

> **The χ²=12.87 representativeness finding below is unaffected by, and distinct from, DEF-035** (checked directly: this script uses `.rename()` keyed by actual column name, not position, so it never had the column-mislabeling bug). **However, the specific genes named in this report's "does not invalidate X's essentiality" sentence are wrong** — it names HES6/FOS/KLF6, which were the mislabeled candidates; the genes actually shown significant are SOX4/SOX11/ASCL1/ZNF706/TFDP1/INSM1. See `defect_register.md` DEF-035.

Date: 2026-10-11. Raw output: `reg003_depmap_subtype_representativeness.json`. Addresses `scientific_risk_register.md`'s R15: "DepMap SCLC cell lines may not represent the same molecular subtypes present in this PDX cohort — functional validation could be testing a different population than the one scored in Phase 3."

## A documented conflict in REG-003's literal acceptance criteria, and its resolution

`feature_registry.csv`'s REG-003 criteria calls for "DepMap line subtype labels (SCLC-A/N/P/Y if available)". Checked directly: `sample_info.csv`'s `lineage_sub_subtype` and `lineage_molecular_subtype` columns are **NaN for all 77 of DepMap's SCLC lines** (not just the 26 with CRISPR data) — DepMap does not supply this label in the data this project ingested. The criteria's own "(if available)" hedge anticipated this.

**Resolution**: rather than leave REG-003 permanently unsatisfiable or silently redefine its criteria, this check derives an analogous subtype call for each DepMap line using the SAME marker panels this project already trusts for the PDX cohort (`cellreset.annotation.types.SCLC_SUBTYPE_MARKERS`), applied to each line's own CCLE bulk expression via a z-score-and-average across the cell-line cohort (not scanpy's single-cell `score_genes`, which assumes a per-cell background-binning design that doesn't apply to one bulk sample per line — documented as an analogous, not identical, method in `cellreset/grn/depmap_subtype_check.py`).

## Result: DepMap's tested 26-line population is NOT subtype-representative of this PDX cohort

| Population | n requested | n with CCLE expression data | SCLC-A | SCLC-N | SCLC-P | SCLC-Y | χ² vs. PDX cohort | p-value |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **26 SCLC lines with CRISPR data** (the population REG-002's functional validation actually tested) | 26 | 23 | 8 (34.8%) | 8 (34.8%) | 3 (13.0%) | 4 (17.4%) | 12.87 | **0.0049** |
| All 77 SCLC lines | 77 | 50 | 26 (52.0%) | 11 (22.0%) | 4 (8.0%) | 9 (18.0%) | 7.64 | 0.054 |
| **PDX cohort** (malignant cells, clean single-subtype calls only) | — | 52,338 cells | 33,960 (64.9%) | 6,713 (12.8%) | 6,078 (11.6%) | 5,587 (10.7%) | — | — |

**The 26-line population REG-002 actually tested for CRISPR essentiality differs significantly from the PDX cohort's subtype composition (χ²=12.87, p=0.0049).** It is markedly enriched for SCLC-N (34.8% vs. 12.8% in the PDX cohort — nearly 3×) and under-represents SCLC-A (34.8% vs. 64.9% — roughly half), the PDX cohort's dominant subtype. The broader 77-line pool is closer to the PDX distribution (p=0.054, borderline) than the specific 26-line CRISPR-tested subset — meaning the 26-line subset is a further, non-random skew relative to the already-imperfect 77-line pool, not merely a smaller random sample of it.

## What this does and does not mean for existing DepMap findings

- **Does not invalidate** HES6's (padj=1.3×10⁻⁵), FOS's (padj=5.3×10⁻³), or KLF6's (padj=2.9×10⁻⁴) measured CRISPR essentiality in those 26 lines — those are real, correctly-computed facts about those specific lines.
- **Does mean** that "essential in SCLC lines" should not be read as "essential in a population representative of this project's own PDX cohort." The tested lines over-represent SCLC-N/SCLC-Y and under-represent SCLC-A relative to this cohort. If HES6's essentiality is specific to an SCLC-N/Y molecular context (plausible, given HES6's neuroendocrine-lineage association, but not tested here), the DepMap result may generalize less to this cohort's majority SCLC-A population than a naive reading would suggest.
- This caveat should be carried into any future REG-005 minimum-evidence rule and into the candidate evidence table (`phase4_candidate_evidence_table.md`) — flagged below as a documentation update, not a re-run of Phase 4's own analysis.

## Data-coverage caveats

- Only 23/26 (CRISPR-tested) and 50/77 (all SCLC) lines had CCLE expression data available for marker-gene scoring — not every DepMap line has both CRISPR and expression data. Reported explicitly, not padded.
- The chi-square comparison excludes PDX cells with hybrid, `NE_indeterminate`, or `ambiguous_non_NE` calls (60,019 of 112,357 malignant-cell calls, ~53%) because DepMap lines are called into exactly one of the four clean subtypes by construction (bulk argmax always picks a single winner) — there is no bulk-data analogue of a "hybrid" or "ambiguous" call with this method. This is a real asymmetry between the two calling methods, stated here rather than hidden.

## Tests and validation

- New module `cellreset/grn/depmap_subtype_check.py` (`score_cell_line_subtypes`, `compare_subtype_distributions`), 12 new tests in `tests/grn/test_depmap_subtype_check.py`: correct dominant-subtype calling, missing-marker-gene handling (a panel with zero available genes never wins), all-panels-missing handling, no-input-mutation, reproducibility, missing-column/empty-input rejection, chi-square computation and excluded-count reporting, zero-observation edge case.
- `pytest tests/grn/ -q` → **69 passed** (57 pre-existing + 12 new).
- Executed against real data (`scripts/run_reg003_depmap_subtype_check.py`): no h5ad load required (uses only `annotation_report.json`'s already-computed PDX distribution plus the DepMap reference CSVs), runtime a few seconds.

## REG-003 status

**COMPLETE_VERIFIED**, with the finding that representativeness is **not established** — actually the opposite was found (a significant mismatch) — which is itself the defensible, verified answer to REG-003's scientific question. "Complete" here means the check was performed and documented, not that it found a reassuring result.

## Addendum (2026-10-12) — chi-square assumption check, requested by the Phase 4 closeout/Phase 5 review task

Independent re-review of this report (not a re-run of the original analysis) checked the chi-square test's own validity assumption: the asymptotic chi-square approximation requires every **expected** cell count to be at least ~5 (Cochran's rule). For the 26-line (23-analyzed) comparison, the expected counts implied by the PDX cohort's reference proportions are:

| Category | Expected count |
|---|---:|
| SCLC-A | 14.92 |
| SCLC-N | 2.95 |
| SCLC-P | 2.67 |
| SCLC-Y | 2.46 |

**3 of 4 expected cell counts are below 5** — the asymptotic chi-square p-value (0.0049) reported above is therefore not fully reliable on its own terms, a real validity gap this report did not originally check.

**Correction, not a redefinition**: `cellreset/grn/depmap_subtype_check.py` was extended with (1) `compare_subtype_distributions` now also reporting `expected_counts`, `min_expected_count`, and a `chi2_approximation_reliable` flag (computed, not asserted — now correctly `False` for this 26-line comparison), and (2) a new `exact_multinomial_gof_pvalue` function: a Monte Carlo exact multinomial goodness-of-fit test (500,000 simulated draws, `random_state=0`, reproducible) that does not depend on the chi-square distribution's asymptotic validity. 8 new tests in `tests/grn/test_depmap_subtype_check.py` (20 total now pass).

**Result of the exact test, run against the same real 26-line-vs-PDX-cohort numbers**: observed χ²=12.869 (unchanged — same statistic, same data), **exact p-value = 0.0074** (500,000 simulations) — versus the original asymptotic chi2_pvalue of 0.0049. The two numbers differ (the asymptotic test was somewhat anti-conservative here, as expected given the small expected counts), **but the qualitative conclusion is unchanged**: both are well below a 0.01 significance threshold. The 26-line CRISPR-tested population's subtype composition remains a statistically significant, non-random departure from the PDX cohort's composition under the methodologically correct test, not merely an artifact of using an unreliable approximation.

The all-77-line comparison (χ²=7.64, asymptotic p=0.054, already reported as "borderline," not significant) was not re-tested exactly, since its conclusion ("not clearly significant") is the more conservative direction and an exact test would not be expected to overturn a near-threshold non-significant asymptotic result into a significant one in a way that would change this report's conclusions; this is flagged as unverified-by-the-exact-method rather than silently assumed.

REG-003's status is unchanged (**COMPLETE_VERIFIED**) — this addendum strengthens the statistical basis for the already-reported finding, it does not reverse it.
