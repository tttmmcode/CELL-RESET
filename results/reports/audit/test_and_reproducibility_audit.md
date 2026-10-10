# Test & Reproducibility Audit — CELL-RESET v8.0

Audit date: 2026-10-10.

## Test execution (actually run this session, not read from a report)

```
Command: python -m pytest tests/ -q --no-header
Result:  217 passed, 0 failed, 0 skipped, 0 errored, 13 warnings
Runtime: 333.93s (0:05:33)
Exit code: 0
```

Warnings (all benign, inspected individually):
- Sparse-matrix densification warnings in `test_dimensionality.py`/`test_normalization.py`/`test_pipeline_integration.py` (scanpy zero-centering a sparse array — expected scanpy behavior on small synthetic fixtures, not a bug).
- `RuntimeWarning: invalid value encountered in divide` / `Mean of empty slice` in `test_qc.py::test_generate_qc_summary_zero_cells_does_not_crash` — this test *deliberately* exercises the zero-cells edge case; the warnings are the expected byproduct of that edge case, not evidence of a silent failure elsewhere.
- `ImplicitModificationWarning` in `test_cluster_comparison.py::test_leave_one_sample_out_flags_single_sample_driven_signal` — anndata type-coercion notice, cosmetic.

No test was skipped, xfailed, or marked slow/integration-only. `pyproject.toml`'s `[tool.pytest.ini_options]` sets only `testpaths` and `addopts = "-ra"` — no marker infrastructure exists to selectively skip categories of tests, so "217 passed" means every test in the repository actually ran.

## What the test suite establishes — and what it doesn't

Tests were individually reviewed (not just counted) across all 5 test packages. Classification:

| Test file | Tests scientific logic (planted signal recovery) | Tests shape/no-crash only |
|---|---|---|
| `tests/annotation/test_discovery.py` | **Yes** — `test_mean_resistance_score_excludes_non_malignant_cells` plants an 80%-non-malignant/20%-malignant cluster with divergent scores and asserts the headline statistic reflects only the malignant 20% | |
| `tests/grn/test_depmap_validation.py` | **Yes** — plants a clearly-more-essential SCLC gene vs. a neutral gene and asserts the statistical pipeline detects the real one and rejects the other; the single strongest test in the suite | |
| `tests/grn/test_cell_scope.py` | **Yes** — `test_build_grn_cell_scope_preserves_rare_stratum` plants a 3-cell rare stratum and asserts it survives subsampling intact | |
| `tests/grn/test_gene_panel.py` | **Yes** — plants genes present/absent from integrated vs. raw sources, asserts correct provenance tagging | |
| `tests/grn/test_network.py` | | **Shape/determinism only** — `run_smoke_test` checks output shape, column names, and run-to-run correlation >0.9, but does not plant a known ground-truth TF→target relationship and verify ExtraTrees recovers it |
| `tests/trajectory/test_trajectory_pipeline.py` | | **Shape/structure only** — checks pseudotime is finite/non-negative, PAGA edges exist and are symmetric, no synthetic ground-truth ordering is constructed or checked |
| `tests/validation/test_sensitivity.py`, `test_circularity.py` | Partial — correctness of the sensitivity/circularity *arithmetic* is tested on toy data, but (per DEF-001) the production code these tests exercise still contains the unfixed all-cells-mean bug in its focal-cluster-selection step; the tests as currently written do not catch this because their toy fixtures don't include a non-malignant-cell-dominated cluster that would make the two definitions diverge | |
| `tests/grn/test_candidate_scoring.py`, `test_network_qc.py` | Partial — correct arithmetic on toy numeric networks (summed importance, overlap counts), not full ground-truth recovery | |
| `tests/ingestion/*`, `tests/preprocessing/*` | Mixed — `conftest.py` fixtures build small synthetic AnnData/10x-format data with explicit seeds; pipeline-integration tests (`test_pipeline_integration.py`) verify dataset isolation on simulated failures (corrupted dataset, failed filtering) — genuine behavioral tests, not pure shape checks | |

**Conclusion**: the test suite is substantially more rigorous than "does it crash" — several tests genuinely verify scientific-logic correctness via planted synthetic signals. The weakest point is that **no test currently would have caught DEF-001** (the circularity.py/sensitivity.py/validation-pipeline.py focal-cluster bug), because the synthetic fixtures used don't happen to create a case where the all-cells mean and the malignant-only mean disagree on which cluster is the argmax. This is a real coverage gap, not a design flaw in the tests that do exist.

## High-value missing tests (identified this audit, not yet written)

1. A fixture where a non-malignant-dominated cluster has an inflated all-cells resistance mean that would change the `idxmax()` result if the malignant filter were dropped — this is the test that would have caught DEF-001, and should be added to `circularity.py`, `sensitivity.py`, and `validation/pipeline.py`'s test modules as part of fixing those three sites.
2. GRN network-pruning tests: tied edge weights, TFs absent from a given target's top-K, and a check that the pruned network's out-degree distribution is non-uniform (currently has no test because pruning doesn't exist yet — add alongside GRN-004).
3. A ground-truth-recovery test for `network.py`'s core ExtraTrees inference (plant a synthetic TF→target relationship with known signal and verify it's recovered with higher importance than noise pairs) — currently absent; the existing smoke test checks determinism/shape only.
4. Reproducibility-of-generated-reports test: a test that regenerates `candidate_analysis.json` from `grn_network_edges.csv` twice and asserts byte-for-byte (or value-for-value) identical output — currently no such check exists for any of the manually-or-script-assembled final reports.
5. End-to-end output-provenance test: given `annotated.h5ad` + current code, regenerate one specific headline number (e.g., cluster 7's malignant-only resistance score) and assert it matches the value in `cluster5_vs_cluster7.json` — this is PKG-001's acceptance criterion and currently has no automated test backing it.
6. Sample-metadata-mapping test: given the raw dataset-name strings, assert the derived `treatment_class` values match an explicit, checked-in mapping table (depends on DATA-004 existing first).
7. Gene/cell identifier alignment test: assert that gene symbols used across `cellreset/grn/`, `cellreset/annotation/`, and the DepMap CSVs are on a consistent identifier system (HGNC symbol) with no silent mismatches — not currently tested explicitly, though no mismatch was found this audit.
8. Phase 6 behavior: not applicable — no implementation exists yet to test (correctly, since the module is a deliberate stub).

## Reproducibility infrastructure findings

- **Dependency manifests**: `pyproject.toml`, `requirements.txt`, `environment.yml` agree on declared, pinned packages (e.g. `harmonypy>=0.0.9,<0.1.0` identical across all three with the same rationale comment). They do **not** declare `dask`, `distributed`, `bokeh`, `pyarrow`, all of which are installed in the live venv (DEF-010) — meaning `pip install -r requirements.txt` into a fresh environment would not reproduce the exact current environment.
- **Python/OS**: Python 3.14.5, confirmed this session. Key packages: scanpy 1.12.3, anndata 0.13.2, numpy 2.4.6, pandas 3.0.5, scikit-learn 1.9.0, pydeseq2 0.5.4, statsmodels 0.14.6, leidenalg 0.12.0, igraph/python-igraph 1.0.0, arboreto 0.1.6 (installed, unused), pyscenic — **not installed** (confirmed via `pip show`).
- **Seeds**: `random_state=0` used consistently in effect (annotation YAML, GRN/trajectory dataclass defaults) but declared via 3 different mechanisms across modules (DEF-015) — low risk today, fragile going forward.
- **Report generation provenance**: most reports have a traceable generating script (`scripts/run_grn_candidate_analysis.py` → `candidate_analysis.json`; `scripts/run_cluster_5_vs_7_comparison.py` → `cluster5_vs_cluster7.json`; `scripts/assemble_final_reports.py` → `current_project_status.json`). **Exception**: `phase4_final_report.{md,json}` have no generating script anywhere in the repo (DEF-022) — confirmed by repo-wide grep, not just absence of a reference.
- **Critical gap**: `results/` (containing every report cited above) is entirely excluded from git (DEF-014). This is the single largest reproducibility risk in the project — not because the pipeline itself is non-deterministic, but because the evidence of its outputs is not preserved in version control at all.
- **Root-level entry points** (`main.py`, `preprocess.py`, `annotate.py`): confirmed to be thin wrappers importing directly from `cellreset.*`, not reimplemented/duplicated logic — low drift risk.
- **Notebooks**: 8 of 9 pipeline-stage notebooks are literally empty (DEF-020) — the README's claim that each stage is independently runnable via notebook is not currently true for 8/9 stages; this doesn't affect the production pipeline (which runs via `cellreset/` + `scripts/`), but it is a documentation-accuracy gap.

## Commands that would need to be run, and have NOT been run this audit, to fully close remaining reproducibility questions

- A fresh `data/raw/` → `integrated.h5ad` end-to-end rerun (not attempted — disk margin too thin to risk safely without authorization; PREP-005).
- A second full-scale GRN Gate D rerun with the same seed (not attempted — ~51 minutes of compute, deferred to GRN-005 pending the pruning fix landing first, to avoid running it twice unnecessarily).
- Installing in a clean virtual environment from `requirements.txt` alone to confirm it actually reproduces the current package set (not attempted — would require creating a new environment, out of this audit's "do not install dependencies" boundary).
