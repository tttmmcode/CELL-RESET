# Resource & Storage Audit — CELL-RESET v8.0

Audit date: 2026-10-10. All figures below were measured directly this session (`df -h`, PowerShell `Get-ChildItem -Recurse` size rollups, direct file listings) — not carried over from a prior report. **Updated same day** after the REPRO-001/REPRO-009 fix commit (`a13cc95`) with a post-commit re-measurement.

## Disk space

```
Pre-fix-commit:   C: 237G total, 227G used, 10G free, 96% used
Post-fix-commit:  C: 237G total, 227G used, 11G free, 96% used
```

**10-11GB free, 96% used.** The prior audit (≈2 months earlier, per the project's own `storage_audit.md`) measured ~18-19GB free. This project's own on-disk footprint has not grown correspondingly (see below) — the decline is attributable to something else on the machine, not to CELL-RESET's own operations, but it must still be treated as a hard operating constraint for this project's remaining schedule. The 10→11GB shift between the two measurements this session is within normal system noise (the fix commit itself added only ~8MB of new report content to `.git`, which cannot explain a 1GB *increase* in free space — some other process on the machine freed space independently; this reinforces that the trend is not under this project's control and should be monitored, not trusted at any single snapshot).

## `.git` repository size — newly measured this session

```
.git directory: 1.8GB
```

This is **separate from and in addition to** the working-tree `data/` (21.1GB) measured below — `.git` stores git's own object database, which on this repository includes ~850MB of DepMap CSV blobs committed back in `b9a8d04` (see `defect_register.md` DEF-033) that were never previously flagged in a storage audit. This was not part of the original project footprint measurement in the prior audit cycle, and is a newly-discovered contributor to overall disk usage. It is a **sunk cost** — already present before this session's fix commit, confirmed unchanged in size by that commit (the case-only renames and the 38 new report files added negligible new blob content; see DEF-033 for the exact verification). Removing it would require a history rewrite, which is out of scope for this session (requires separate authorization — see REPRO-010).

## Project footprint breakdown

| Directory | Size |
|---|---:|
| `data/` | 21,099 MB |
| `venv/` | 887 MB |
| `results/` | 14.3 MB |
| `cellreset/` | 1 MB |
| everything else (tests, scripts, config, notebooks, docs, figures, caches) | <1 MB combined |
| **Project total** | **~22.0 GB** |

### `data/` subdirectory breakdown

| Subdirectory | Size |
|---|---:|
| `data/processed/` | 14,210.5 MB |
| `data/interim/` | 3,708.9 MB |
| `data/raw/` | 3,179.8 MB |
| `data/external/` | 0 MB (empty) |

### `data/processed/` breakdown

| Subdirectory | Size |
|---|---:|
| `preprocessed/` | 6,429.2 MB |
| `annotated/` | 4,100.8 MB |
| `single_cell/` | 2,664.0 MB |
| `reference/` | 809.4 MB |

## Largest individual files

| Size | Path |
|---:|---|
| 4,100.8 MB | `data/processed/annotated/annotated.h5ad` — **canonical, irreplaceable without a full Phase 3 rerun** |
| 4,031.9 MB | `data/processed/preprocessed/integrated/integrated.h5ad` — **canonical, irreplaceable without a full Phase 2 rerun** |
| 1,533.0 MB | `data/raw/GSE281740_sclc_cellranger.csv/GSE281740_sclc_cellranger.csv` — raw, re-downloadable from GEO if lost (not canonical in the sense of being unique project output, but re-acquisition would consume download bandwidth/authorization) |
| 420.2 MB | `data/raw/CRISPRGeneEffect.csv` — raw DepMap, re-downloadable |
| 408.8 MB | `data/raw/CCLE_expression.csv` — raw DepMap, re-downloadable |
| 408.6 MB | `data/processed/reference/CCLE_expression.csv` — **duplicate of the above (DEF-029)** |
| 400.4 MB | `data/processed/reference/CRISPRGeneEffect.csv` — **duplicate of the above (DEF-029)** |
| 293.1 MB | `data/interim/GSM4104163_SC55.LB19001.matrix/matrix.mtx` | 
| 268.5 MB | `data/interim/GSM4104165_SC68_veh.LB19002.matrix/matrix.mtx` |
| 267.5 MB | `data/processed/single_cell/GSE281740_sclc_cellranger.h5ad` |
| (+ several more `data/interim/*.matrix/matrix.mtx` files in the 230-290MB range — raw per-sample intermediate matrices, regenerable from `data/raw/GSE138267_RAW/*.tar.gz` via the ingestion pipeline) |
| 217.2 MB | `data/processed/Raw.h5ad` — **superseded, unrelated object (DEF-030), not part of the canonical lineage** |

## Canonical vs. regenerable classification

| Artifact class | Example | Regenerable? | Risk if lost |
|---|---|---|---|
| Raw GEO/DepMap downloads | `data/raw/GSE138267_RAW/*.tar.gz`, `CCLE_expression.csv` | Yes, by re-downloading (requires network access + authorization) | Low (external source still exists) but costs download time/bandwidth and requires re-authorization under this audit's boundaries |
| Per-sample interim matrices | `data/interim/*.matrix/` | Yes, by re-extracting from `data/raw/` archives | Low |
| Per-dataset processed h5ad | `data/processed/single_cell/*.h5ad` | Yes, by re-running ingestion (DEF-011's log gap means the exact prior run can't be traced, but the pipeline is deterministic given the same raw inputs) | Low-Medium |
| **Integrated/annotated h5ad** | `integrated.h5ad`, `annotated.h5ad` | Yes in principle (deterministic pipeline, seed=0), but **not independently re-verified this audit** (PREP-005 not run) and would cost real compute time | **Medium — treat as canonical until a fresh rerun is actually confirmed to reproduce them** |
| GRN network edges | `grn_network_edges.csv` | Yes (deterministic, seed=0, ~51 min), but the one existing run has not itself been reproduced a second time yet (DEF-007) | Medium |
| All `results/reports/*` | every JSON/MD report cited throughout this audit | **No — not derivable from code+data alone without re-running every pipeline stage, and currently not even in git (DEF-014)** | **Critical — this is the actual irreplaceable layer today, not the raw/processed data** |

## Why this flips the usual intuition

In most projects, raw/processed *data* is the irreplaceable layer and reports are "just" regenerable summaries. Here, the opposite is closer to true for the scientific record: the h5ad files are regenerable (with effort) from raw data + deterministic code, but the **reports are the only record of exactly what each analysis concluded**, and they are the one thing not currently protected by version control. This is why `DEF-014`/`REPRO-001` is this audit's top-priority action rather than, e.g., backing up the h5ad files.

## Cleanup candidates (flagged for human review — **nothing has been deleted**)

| Candidate | Size | Reason | Status |
|---|---:|---|---|
| `data/processed/Raw.h5ad` | 217 MB | Superseded, unrelated 1,406×19,221 object (DEF-030) | Flagged, awaiting authorization (DATA-006) |
| `data/raw/{CCLE_expression,CRISPRGeneEffect}.csv` duplicated in `data/processed/reference/` | ~800 MB combined | Near-identical duplicate copies (DEF-029) | Flagged, awaiting authorization (DATA-007) |
| `arboreto`/`dask`/`distributed`/`bokeh`/`pyarrow` in `venv/` | ~150-300 MB (not independently remeasured this audit) | Superseded by native ExtraTrees implementation (DEF-010) | Flagged, requires a decision (keep declared vs. uninstall) |
| `notebooks/data/` (empty) and `notebooks/results/` (6KB stale v5.1-era logs) | negligible size, but confusing | Orphaned duplicate directories from an abandoned early layout (DEF-021) | Flagged, awaiting authorization (REPRO-006) |
| 4 zero-byte legacy shadow modules | 0 bytes | Dead code (DEF-017) | Flagged, low priority |

Total flagged-for-review reclaimable space: roughly **1-1.3 GB** — not enough to meaningfully change the 10GB-free constraint on its own, but worth doing regardless for cleanliness, and every bit matters given the current margin.

## Compute forecast for remaining work

| Operation | Estimated runtime | Estimated peak memory | Estimated temp disk | Feasible at current 10GB free? |
|---|---|---|---|---|
| GRN network pruning (GRN-004) — pure post-processing of existing `grn_network_edges.csv`, no new cell/gene sampling | Minutes (pandas groupby/sort on 221,831 rows) | <1 GB | Negligible (new file, tens of MB) | **Yes** |
| GRN Gate D rerun at the **same pilot scale** (2,141 cells, 1,512 genes) for reproducibility confirmation (GRN-005) | ~51 minutes (measured previously: 650.9s actual fitting + I/O overhead) | Not formally profiled previously; no OOM occurred after the cell-scope-first restructuring fix | Output is tens of MB (edge list), not GB | **Yes**, but re-check free space immediately before running, per the storage-conservation requirement |
| Confounder/stability testing (GRN-007/008) — reduced bootstrap (5-10 resamples) of the same pilot-scale pipeline | ~5-10× the single-run time if done sequentially (~4-8 hours), or parallelizable if resources allow | Same per-run profile × concurrency | Same × number of concurrent runs | **Yes if run sequentially**; verify available RAM before attempting parallel resamples |
| A **full-scale** GRN run at the originally-designed ~25,000-cell × ~9,700-gene scope | Unmeasured; naive extrapolation from the pilot (2,141 cells, 1,512 genes, 51 min) suggests at least an order of magnitude longer, with unknown memory scaling for `ExtraTreesRegressor` at that feature count | Unknown — the pilot run already required restructuring to avoid an `ArrayMemoryError` at only 2,141 cells; the full scale is a materially higher risk | Unknown | **Not recommended within current constraints** — treat as out of scope for this deadline (see `deadline_execution_plan.md`) |
| Any new external dataset download (Phase 6 stretch path) | N/A | N/A | Depends entirely on dataset size, unknown until a specific dataset is named | **Not recommended** at 10GB free without a specific, pre-approved, size-bounded dataset |
| Fresh end-to-end reproduction from `data/raw/` (PREP-005) | Likely 30-90 minutes based on existing per-stage logs | Moderate (full 121,227×9,306 matrix operations) | Would write a second copy of `integrated.h5ad`/`annotated.h5ad` (~8GB combined) unless written to overwrite the existing ones | **Risky at 10GB free** — do not attempt without first confirming free space will not be exhausted mid-write; consider writing to a temporary path and comparing rather than overwriting in place |

## Safe stopping conditions for any future compute-heavy run

1. Re-check `df -h` immediately before starting any operation estimated to write >500MB.
2. If free space drops below 5GB during a run, stop the run (do not let it continue to a disk-full crash, which risks leaving a corrupted/partial output file in place of a good one).
3. For the GRN reruns specifically: write new outputs to a distinctly-named path (e.g., `grn_network_edges_rerun2.csv`) rather than overwriting the existing verified one, until the comparison confirms the rerun is valid.
4. For PREP-005 (full reproduction): do not overwrite `integrated.h5ad`/`annotated.h5ad` in place; write to a temporary location, compare shapes/key-statistics, and only then decide whether to keep or discard.

## Fix-session addendum (2026-10-10, post-commit `a13cc95`)

- **REPRO-001/REPRO-009 completed**: `.gitignore` narrowed to track `results/reports/` (40 files, ~7.9MB) while `results/figures/` (6.8MB, 46 PNGs) and `results/logs/` (119K) remain ignored for now (a deliberate, documented scope decision, not an oversight — see `next_session_handoff.md`). The 5 capitalized top-level directories (`Data/`, `Results/`, `Figures/`, `Notebooks/`, `Scripts/`) were renamed to lowercase via case-only `git mv`, verified to add zero new blob storage.
- **Storage impact of this fix**: negligible (~8MB added to `.git` for the new report files; renames are free in git's object model). Confirmed via direct blob-hash comparison before/after for the two largest renamed files (`CCLE_expression.csv`, `CRISPRGeneEffect.csv` — hashes identical).
- **New finding**: `.git` itself is 1.8GB, dominated by ~850MB of DepMap CSVs committed in `b9a8d04` and never since removed from history (DEF-033). This was not part of the prior audit cycle's storage picture and should be factored into any future "is there enough disk" calculation — the 10-11GB *free* figure already accounts for `.git`'s current size, but a decision to rewrite history (REPRO-010) and reclaim ~850MB would materially improve the margin if ever needed.

## Phase 3 addendum (2026-10-11)

GRN pruning (GRN-004) ran as forecast: pure pandas post-processing, negligible disk/memory impact confirmed directly (`results/reports/grn/` grew from 7.3MB to 7.5MB; `df -h` still reports 10-11GB free, within normal noise of the prior measurement). The one compute-heavier operation this phase (a second full Gate A-D GRN refit at the same pilot scale with a different random seed, for model-fit stability evidence) was launched as a background job per the same ~51-minute/tens-of-MB-output forecast already on record for GRN-005-type reruns; see `next_session_handoff.md` for its outcome.

## Phase 4 addendum (2026-10-11)

Free system memory measured at the start of Phase 4: **525MB** — worse than either of Phase 3's two failed-refit measurements (1.2GB, 3.1GB). Re-checked mid-phase: 1.78GB, still below Phase 3's failure points. Free disk space: 14GB/237GB (within the recently-observed fluctuation range). Given this, GRN-008's model-fit stability check was not attempted this phase (see `defect_register.md`'s DEF-028 addendum and `results/reports/phase4_grn_robustness_2026-10-11/phase4_grn_stability_report.md`). Phase 4A's confounder analysis (GRN-007) was deliberately scoped to pure pandas post-processing of the already-saved `grn_network_edges.csv` (221,831 rows, 7.3MB) specifically because it requires no h5ad load and no model fit — confirmed to run in well under a minute with negligible memory impact, consistent with the "pure post-processing" forecast already established for GRN-004 in Phase 3. This is now the second consecutive session in which free system memory, not disk, was the binding resource constraint — a pattern worth escalating to the project owner as its own investigation item, parallel to the existing disk-decline question.

## Phase 5/GRN-011 addendum (2026-10-12)

Free system memory this session was **more volatile on a much shorter timescale than previously documented**: readings taken roughly 15-60 seconds apart swung between 423MB and 2.56GB (423MB → 2.23GB → 2.12GB → 838MB → 2.47GB → 2.56GB → 674MB → 1.26-1.31GB, stabilizing there over 3 readings ~15s apart). Prior sessions documented volatility on a tens-of-minutes timescale (359MB-3.5GB across a session); this is the first evidence the swings can also happen within under a minute, which is new information for planning any future refit's launch timing — a single reading, even a "recent" one, can be stale by the time a job actually starts. Despite this, a genuine GRN refit (1,519 cells, `n_jobs=1`, excluding one dataset from the 2,141-cell pilot) launched at a sustained ~1.3GB reading completed successfully in 1,319.3s (22.0 min) with no resource failure — smaller and faster than GRN-008's 2,141-cell refit (1,901.7s) but under comparable or worse memory conditions at launch, consistent with the hypothesis that fewer cells (not just `n_jobs=1`) also reduces peak memory need. Disk: still 14GB/237GB free, no material change (`results/reports/phase5_grn011_2026-10-12/` added 7.2MB).

## What was not measured this audit

- Peak memory usage during any specific pipeline stage was not formally profiled (no memory-profiler instrumentation exists in the codebase; this matches the project's own prior disclosure that memory was never formally profiled for the GRN run either).
- The exact cause of the 18GB→10GB system-wide disk decline could not be attributed to any specific non-project process — this would require inspecting the whole machine, outside this project's scope.
