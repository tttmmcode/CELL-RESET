# GRN Analysis Report — Toolchain Investigation (Phase 5 not yet started)

**CELL-RESET v8.0.** Status: **toolchain compatibility investigated and a method chosen;
actual GRN inference has NOT been run.** This is reported honestly rather than manufacturing
a rushed result — per the project's own explicit standard, a genuine "not yet done, here is
why and here is the plan" is preferable to a weak or unreliable network pushed through to meet
a checklist.

## Why GRN inference was not run this session

1. It is a substantial, multi-step body of new work (install → small-scale smoke test →
   reproducibility check on the small test → design a principled cell-scope sample → run at
   scale → interpret) that deserves dedicated verification, not the tail end of an already
   long session.
2. The environment's Python version (3.14.5) is very recent; pySCENIC (last released 2021) has
   historically lagged new Python releases in its dependency pins. This needed to be checked
   before committing time to an install, not assumed.
3. Storage is explicitly a hard constraint (~18–19GB free, prior disk-full incidents this
   project) — pySCENIC's standard workflow requires downloading cisTarget motif-ranking
   databases (typically 1–2GB+ per database), which is both a large download requiring
   separate authorization and a real risk to the storage margin.

## Compatibility investigation performed (real, this session)

- `pip install pyscenic --dry-run`: **the full dependency graph resolves without conflict** on
  Python 3.14.5 — pip would successfully install pyscenic 0.12.1 and its ~35 transitive
  dependencies (arboreto, ctxcore, dask, distributed, loompy, pyarrow, bokeh, numexpr, ...).
- **numba/llvmlite** (pySCENIC's core numerical dependency, and historically the most likely
  Python-version incompatibility point): **already installed** in this venv (numba 0.66.0,
  llvmlite 0.48.0 — pulled in as a transitive dependency of something already present) and
  **verified to actually JIT-compile and run** (`@njit` test function executed correctly).
  This substantially de-risks a future full install.
- Total transitive dependency footprint for full pyscenic: ~35 packages, dominated by
  dask+distributed+bokeh (a full parallel-computing/dashboard stack) and pyarrow — a
  meaningfully large but not obviously prohibitive install (exact disk footprint not measured
  in this pass; should be checked immediately before an actual install).

## Method recommendation: arboreto/GRNBoost2 first, not full pySCENIC

**Recommended for the initial Phase 5 pass: `arboreto` (GRNBoost2) directly**, not the full
pySCENIC pipeline, because:

- GRNBoost2 (gradient-boosting regression of each gene's expression against candidate TF
  expression, Moerman et al. 2019 *Bioinformatics*) produces raw TF→target regulatory-link
  importance scores directly from the expression matrix + a TF list — **no cisTarget motif
  database download required**. This avoids the storage/authorization risk above entirely.
  `arboreto` was already confirmed resolvable in the same dry-run (as pySCENIC's own
  regression backend).
- The tradeoff, stated plainly: GRNBoost2 alone gives co-expression-based regulatory links,
  not motif-validated "regulons" (SCENIC's later RcisTarget + AUCell steps prune GRNBoost2's
  output down to links with real cis-regulatory motif support, and score per-cell regulon
  activity). Without that step, GRN edges are a *candidate* regulatory network, weighted by
  predictive importance, not a motif-confirmed one. This must be stated explicitly in any
  result derived from GRNBoost2-only output — it is a real methodological limitation, not
  hidden by using the name "GRN."
- **Recommended follow-on** (only if/when authorized, given the download-size concern above):
  install full pyscenic and run RcisTarget/AUCell on GRNBoost2's already-computed output to
  upgrade candidate links into validated regulons. This is additive, not wasted work — it
  reuses the GRNBoost2 output rather than discarding it.

## GRN gene panel needed (built, not yet expanded)

Per `tf_coverage_report.md`: TF side = 678 already-integrated TFs + up to 718 more recoverable
from Phase 1 raw output (712 currently missing, 6 of which are the SCLC-named-regulator
recoverable ones specifically). Target side = the ~7,900 non-TF genes already in the 9,306-gene
integrated matrix, no new sourcing needed for that half. **The actual expanded-panel matrix has
not been built yet** — this is the concrete next engineering step before any GRNBoost2 run.

## Cell-scope design (planned, not executed)

Per the audit's request, a principled (not blind-113K-cell) subsampling strategy is designed
here, ready to execute once the gene panel is built:

- Stratify by `leiden` cluster (preserve clusters 5, 7, 9, and every other malignant cluster)
  × `dataset_name` (preserve sample/treatment diversity) × `treatment_class` (preserve
  drug-exposed/naive representation).
- Target ~20,000–30,000 malignant cells total (a scale GRNBoost2 handles comfortably; full
  113,382 cells is not obviously necessary for TF-target regression and would meaningfully
  increase runtime/memory risk given this machine's history of memory failures).
- Minimum per-stratum floor: every (cluster × dataset) cell needed at least ~10 cells retained
  where available (mirrors `cellreset.validation.pseudobulk`'s existing
  `min_cells_per_pseudosample` convention, reused rather than inventing a new threshold).
- Fixed `random_state=0`, documented cell counts per cluster/dataset/treatment class in the
  sampling manifest, saved alongside the GRN output for reproducibility.
- This has NOT been executed — no subsample has been drawn or saved.

## Verdict

**GRN inference is scientifically scoped and technically de-risked, but not started.**
Concrete next steps, in order: (1) measure the actual disk footprint of `pip install arboreto`
in isolation, (2) build the expanded TF+target gene panel, (3) draw and save the stratified
cell subsample, (4) run GRNBoost2 on a small smoke-test slice first (per the testing standard
this project already follows), (5) verify reproducibility (same input → same/equivalent output
across two runs), (6) run at the designed scale, (7) only then proceed to regulon/master
-regulator analysis.
