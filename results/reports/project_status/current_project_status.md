# Current Project Status

**CELL-RESET v8.0.** Verified against actual files/tests/git this session, not carried
forward from prior claims without re-checking. Machine-readable version:
`current_project_status.json` (same directory).

| Phase | Status | Evidence |
|---|---|---|
| 1 — Ingestion | COMPLETE WITH CAVEATS | 27 single-cell + 3 reference datasets on disk; 74 original tests; one historical log incomplete (data independently verified fine) |
| 2 — Preprocessing | COMPLETE | 121,227 cells × 9,306 genes × 2,000 HVGs; 24/27 integrated, 3 excluded (documented); reproducible |
| 3 — Annotation | COMPLETE WITH SCIENTIFIC CAVEATS | 10 Leiden clusters; a real bug (all-cells vs malignant-only resistance averaging) found and fixed this cycle |
| 3-rigor layer | IMPLEMENTED AND RUN | Pseudobulk DE, circularity check (survives), threshold sensitivity (survives), TF coverage, DepMap interface — all executed on real data |
| 4 — Trajectory | IMPLEMENTED, RUN, CONDITIONAL | PAGA + DPT on 113,382 malignant cells; root-sensitivity poor (ρ=−0.26) but cluster 7's distal position is robust; PAGA does not strongly support the hypothesized root→resistant-cluster transition (genuine negative result) |
| Cluster 5 vs 7 | RESOLVED (with a clear verdict) | Distinct populations (0 marker overlap); cluster 5 substantially confounded by a dissociation-stress technical artifact; cluster 7 remains the better-supported resistance-associated candidate |
| 5 — GRN | NOT STARTED | Toolchain investigated (arboreto/GRNBoost2 recommended over full pySCENIC — see `grn_analysis_report.md`); TF panel + coverage report built; actual inference not run |
| 6 — Reprogramming | NOT STARTED | Blocked by Phase 5 |

## Tests

202/202 passing, 0 failed, 0 skipped (~4 min runtime, fresh run this session).

## Git

Branch `main`. 6 commits, all clean (no data/venv/results accidentally tracked). Working tree
had uncommitted new work at the start of this cycle's audit step; committed by the end (see
`git log`).

## Dependencies

Core stack (scanpy 1.12.3, anndata 0.13.2, numpy 2.4.6, scipy 1.18.0, pandas 3.0.5,
scikit-learn 1.9.0, harmonypy 0.0.10, igraph 1.0.0, leidenalg 0.12.0) unchanged.
**pydeseq2 0.5.4** added this cycle (Phase 3 rigor layer). GRN tools (arboreto, pyscenic,
scvelo, cellrank) confirmed NOT installed — pyscenic's install was investigated (dry-run
resolves cleanly, numba/llvmlite already present and functional) but not executed.

## Storage

~18–19GB free (down from ~20GB at the start of this session — see `storage_audit.md` for the
full breakdown and the note that this drop is likely not attributable to CELL-RESET's own
writes). `data/processed/Raw.h5ad` (208MB) remains flagged, unchanged, not deleted — still
awaiting your explicit go-ahead.

## Known scientific caveats carried forward

- Cluster 5's "top discovery-priority" ranking (from the corrected `priority_score`) is now
  understood to be substantially confounded by a dissociation-stress technical artifact — the
  scoring formula itself has not yet been revised to account for this (documented as an open
  item, not silently fixed).
- Phase 4's root-sensitivity result (ρ=−0.26) means most pseudotime-based ordering claims
  beyond "cluster 7 is distal" are not currently defensible.
- No independent/external validation cohort has been used yet.
- GRN/master-regulator work has not started; no regulatory network exists yet to validate
  against DepMap.
