# Storage Audit

**CELL-RESET v8.0.** Fresh check this session (`shutil.disk_usage` + `du`), compared against
the prior session's audit.

## Current state

| Metric | Value |
|---|---|
| Disk total | 237 GB |
| Disk used | 219 GB |
| **Disk free** | **~18–19 GB** |
| `data/processed/` | ~14 GB (measured fresh this session) |
| Project total (prior session's measurement, no major new data written since) | ~21.8 GB |

**Free space dropped from ~20GB to ~18GB over the course of this session's work** (observed at
multiple checkpoints: 20→21→20→18GB). No single CELL-RESET operation this session wrote
anything close to that scale (new code + JSON reports total well under 50MB); this is most
likely other activity on the machine outside this project, but it is flagged explicitly rather
than assumed benign, since the project's own history includes real disk-full incidents. If free
space continues trending down outside of CELL-RESET's own writes, that should be investigated
independently before any large Phase 5 GRN operation is attempted.

## Actions taken this session

- Deleted `__pycache__` (all, project-wide, excluding `venv/`), `.pytest_cache/`,
  `cellreset.egg-info/` — pure regenerable build/test caches, ~1MB total reclaimed. Negligible
  at this scale, done because it was zero-risk and explicitly whitelisted, not because it
  meaningfully helped the free-space margin.
- Installed `pydeseq2` + 6 small transitive dependencies (~1MB total) — required for the
  pseudobulk rigor fix; footprint checked via `pip install --dry-run` before installing.
- No h5ad files, embeddings, or large matrices were duplicated. The Phase 4 trajectory
  malignant-cell subset (113,382 cells) was deliberately **not** persisted to disk — it is
  rebuilt from `annotated.h5ad` + the already-tested `build_malignant_subset` function each
  time it's needed (~1–2 min), trading a little recompute time for avoiding a second large
  h5ad-scale file on disk. This is a documented tradeoff, not an oversight.

## Still flagged, not touched (require your explicit authorization)

- `data/processed/Raw.h5ad` (208MB) + `data/processed/dataset_save_metadata.json` — unchanged
  since first flagged, still assessed as safe to delete (orphaned pre-pipeline artifact, does
  not match any real Phase 1 dataset shape), **not deleted**.
- `notebooks/results/` — unchanged, still assessed as safe to delete, **not deleted**.
- `results/reports/Notebook01_report.json` — unchanged, still assessed as safe to archive,
  **not deleted**.

## Before the next large operation (GRN inference)

Per the audit's storage-conservation requirement: before running GRNBoost2 at the designed
~20-30K-cell scale, re-check free disk space immediately beforehand, and estimate output size
first (a GRN adjacency-list output for that many TFs/targets is typically tens of MB as a
sparse edge list — not GB-scale — but this should be confirmed, not assumed, before the run).
