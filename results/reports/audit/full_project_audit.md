# CELL-RESET v8.0 — Full Project Audit

Audit date: **2026-10-10**. Deadline: **2026-12-31, 23:59 America/Chicago** (82 days remaining). This document synthesizes six independent evidence-gathering passes (direct inspection by the orchestrating session plus five background research agents covering Phases 1-6 and the software/technical layer — see `audit_evidence_index.md` for exact commands and files). The board/poster is explicitly excluded from scope per the audit instructions.

## 1. Executive summary

CELL-RESET v8.0 is a real, substantially-implemented, and unusually honestly self-reported computational pipeline, not a dressed-up shell. Phases 1-5 contain genuine, verifiable, executed analysis: a 121,227-cell × 9,306-gene integrated single-cell atlas (independently confirmed via direct h5py inspection, not just report text), a 10-cluster annotation with a real and verified Cluster 7 vs. Cluster 5 comparison, a real pseudotime/PAGA analysis that correctly reports a negative result rather than forcing a narrative, and a real (if methodologically incomplete) gene regulatory network with 221,831 inferred edges and one statistically defensible candidate regulator (HES6) validated against independent DepMap functional data. Phase 6 — DepMap-validated regulator reprogramming and any LINCS/perturbation work — **does not exist as code**: the relevant modules are literally 0-byte stub files, and 8 of the project's 9 pipeline notebooks are empty.

This audit also found things the project's own prior reports did not fully disclose: a resistance-score averaging-bug fix that was applied in one module but not in two others that compute the same statistic; a "robust to VIM removal" claim that holds for resistance-score ranking but not for the companion subtype-identity ranking; a cluster-7 "SCLC-Y" label that rests on a separate scoring pass rather than the cluster's own top differential genes; and a critical infrastructure problem — the entire `results/reports/` directory, which is where every number in this project lives, is excluded by `.gitignore` and untracked in git.

**December 31 completion is feasible, but only for a deliberately narrowed scope**: Goals A (characterize states) and B (infer/prioritize regulators) are well-supported today and can be brought to a defensible, final state. Goal C (nominate interventions toward a sensitive state / "reprogramming") has zero implementation and should be treated as the project's primary cuttable scope, not a guaranteed deliverable.

## 2. Actual project status

| Phase | This audit's determination |
|---|---|
| 1. Data ingestion | COMPLETE WITH CAVEATS — real data, verified dimensions, but a traceability gap (stale/wrong-version ingestion logs) and an implicit (not explicit) treatment-exposure encoding |
| 2. Preprocessing/integration | COMPLETE — the best-supported phase; logs, reports, and raw HDF5 structure independently agree |
| 3. Annotation/cluster 5v7 | COMPLETE WITH SCIENTIFIC CAVEATS — core findings verified, but several robustness claims are narrower than previously stated (see §5) |
| 4. Trajectory | CONDITIONAL — mechanically sound, honestly reports a negative PAGA result; based on only 2 roots |
| 5. GRN inference | CONDITIONAL — real, executed, heavily cross-checked; core limitation (unpruned network) is disclosed but unresolved |
| 6. Reprogramming/validation | NOT STARTED — CTP/perturbation modules are empty stub files; no LINCS data; no reversal/signature-distance code anywhere |

Full detail, evidence, and acceptance criteria for every item: `phase_status_matrix.md`.

## 3. Verified findings and unresolved discrepancies

**Confirmed exactly as previously reported** (independently re-verified against code/data/logs, not merely re-read from the same markdown): the 121,227×9,306×2,000-HVG integration; the Cluster 7 (n=1,801, 34% malignant, resistance 0.315 SD, drug-exposure 27.3%) and Cluster 5 (n=10,322, 94% malignant, resistance 0.056 SD, dissociation-stress markers, 8.9% drug-exposure) statistics; the 0-shared-marker / weak-PAGA-connectivity relationship between clusters 5 and 7; the Spearman ρ=-0.259 root-sensitivity result and the negative PAGA root→resistant-cluster finding; the GRN's 221,831 edges, 161/161 dense out-degree, and HES6/KLF6 DepMap significance with ASCL1's honest negative result; 217/217 tests passing (re-run fresh this session).

**Discrepancies found that prior reports did not surface**:
- The malignant-fraction averaging-bug fix was applied to `cellreset/annotation/discovery.py` but **not** to `cellreset/validation/circularity.py` or `sensitivity.py`, both of which still compute focal-cluster resistance as an all-cells mean for the same robustness tests cited as evidence of Cluster 7's strength.
- "Robust to VIM removal" is true for Cluster 7's resistance-score rank but **not** for its SCLC-Y subtype-identity rank, which collapses from 1st to 10th when VIM is removed from the subtype panel — a material qualifier omitted from the headline framing.
- Cluster 5's leave-one-sample-out relative swing (47.8% of its own baseline) is actually **larger** than Cluster 7's (38.5%); calling Cluster 5 "extremely stable" and Cluster 7 "robust" side by side applies an inconsistent standard, even though both statements are individually defensible in their own framing.
- The pipeline's own automated priority-ranking output names Cluster 5 — the artifact-flagged cluster — as the #1 priority cluster, not Cluster 7. This is self-acknowledged in a prior validation report but never resolved in code.
- `results/reports/` (every piece of evidence this project and this audit rely on) is entirely untracked in git.
- Free disk space has continued declining since the last check (~18GB → 10GB, now 96% full), a trend the project's own prior report already flagged as concerning and unexplained by this project's own operations.

None of these discrepancies invalidate the project's real findings; they narrow the confidence with which several secondary claims can currently be stated.

## 4. Scientific validity assessment

Using the audit's required classification:

- **Directly supported by the data**: the integrated atlas's dimensions and QC; Cluster 7's elevated malignant-only resistance score and drug-exposure enrichment relative to cohort baseline; Cluster 5's dissociation-stress marker dominance; the negative PAGA root→resistant-cluster result; HES6's DepMap-selective CRISPR essentiality (FDR-corrected); ASCL1's lack of selective essentiality in this same DepMap cohort.
- **Supported but with important caveats**: Cluster 7's "SCLC-Y" subtype identity (caveat: driven by a separate scoring pass, VIM-dependent, not reflected in the cluster's own top markers); the GRN's regulator ranking generally (caveat: unpruned network, 27% of top-centrality hits are a shared technical artifact); the root-sensitivity conclusion (caveat: n=2 roots only).
- **Exploratory hypothesis**: HES6 as a biologically meaningful SCLC regulator (literature-plausible, one non-circular functional-data hit, no network-topology confirmation yet, no stability testing yet).
- **Unsupported**: any framing of this project as having identified a validated "master regulator" or demonstrated "reprogramming" — no code or data in the repository supports either claim.
- **Contradicted by current evidence**: none of the project's core empirical claims are contradicted; ASCL1's lack of selective essentiality is a genuine negative result relative to the field's prior literature emphasis, not a contradiction of this project's own prior claims (it was never claimed as validated here).

Drug exposure is consistently treated as an inferred/observed metadata label, not conflated with "resistance" in the code's own tagging scheme (OBSERVED/COMPUTED/INFERRED/HYPOTHESIZED, used in `cluster_comparison.py`) — this is a genuine strength relative to the governing principles' concerns about overclaiming. The main overclaiming risk is not in the code but in the **README's pitch language** ("Core Transition Program," routine-sounding LINCS/pySCENIC integration), which is materially ahead of what Phases 4-6 actually built.

Full risk ranking, probabilities, and mitigations: `scientific_risk_register.md`.

## 5. Technical and resource assessment

- **Tests**: 217/217 passing, independently re-executed this session (333.9s). Test design is mixed — several modules (GRN's `depmap_validation`, annotation's `discovery`, GRN's `cell_scope`) test genuine planted-signal recovery; a few (GRN's `network.py` smoke test, most trajectory tests) verify shape/determinism rather than ground-truth recovery.
- **Dependencies**: `pyproject.toml`/`requirements.txt`/`environment.yml` are internally consistent on declared packages, but `arboreto`/`dask`/`distributed`/`bokeh`/`pyarrow` are installed in the live environment without being fully reconcilable against the manifests — meaning the environment is not currently 100% reproducible from the manifest files alone.
- **Dead/stale artifacts**: `project_structure.txt` predates the Phase 3/4 subpackage refactor and is actively misleading if consulted; four 0-byte legacy root-level modules shadow real subpackages (harmless, but clutter); 8 of 9 pipeline-stage notebooks are empty, contradicting the README's claim that each stage is independently runnable via notebook.
- **Reproducibility infrastructure**: seeds are used consistently in effect (random_state=0 throughout) but inconsistently declared (YAML in one config, Python dataclass defaults in two other modules, absent entirely from preprocessing's config surface).
- **Critical infrastructure gap**: `results/` is entirely `.gitignore`d. Every cited report, including this audit, is unrecoverable from a fresh clone.
- **Storage**: 10GB free of 237GB (96% used) — this is a genuine, currently-live constraint, not a historical note. Project footprint itself (~22GB) has not grown since the prior check; the decline is from elsewhere on the machine and is outside this project's control but must still be treated as a hard operating constraint for any further work.

## 6. Critical path and deadline feasibility

**Feasible by December 31, for Goals A and B.** Goal C (computational reprogramming / intervention nomination) has no existing implementation and should be treated as optional scope, cut first under any schedule pressure — this is consistent with the audit's governing principle to prefer a smaller, rigorous contribution over an impressive-looking but unsupported one.

Critical path: disk triage → GRN network pruning + reproducibility re-run (Gate E) → confounder/stability testing → Phase 6 scope decision (build minimal version or formally cut) → figures/writeup → freeze (Dec 10) → final assembly and claims audit → submission.

Full calendar-dated plan, work packages, decision gates, and contingencies: `deadline_execution_plan.md`.

## 7. Highest-priority actions (in order)

1. Fix `.gitignore` and commit `results/reports/` — the precondition for any of this project's evidence being reproducible or archival-safe (see `next_session_handoff.md`).
2. Propagate the malignant-only averaging fix from `discovery.py` to `circularity.py` and `sensitivity.py`, and re-run the affected robustness analyses.
3. Implement top-K-per-target pruning on the GRN network and re-run it twice (same pilot scale) to confirm reproducibility — this is Phase 5's single biggest disclosed, unresolved limitation.
4. Investigate the disk-space trend (10GB free, 96% used) before attempting any further compute-heavy rerun or considering any new data download.
5. Make an explicit, dated decision about Phase 6/Goal C's scope (minimal signature-distance exercise vs. formal cut) no later than the date specified in the execution plan — do not let it default into existing by accident or be silently dropped without documentation.

## 8. What must be cut if the schedule slips

In order: Phase 6/Goal C entirely → the external-validation stretch path (fall back to DepMap-only) → confounder testing beyond dissociation-stress → the second GRN reproducibility rerun (keep one run, document the gap as a limitation). Never cut: the git-tracking fix, the test suite, or the final pre-submission claims audit.

## 9. Deliverables produced by this audit

- `full_project_audit.md` (this document)
- `phase_status_matrix.md`
- `scientific_risk_register.md`
- `deadline_execution_plan.md`
- `next_session_handoff.md`
- `audit_evidence_index.md`

All six are located at `results/reports/audit/`, following the project's existing `results/reports/<category>/` convention. **Note**: because `results/` is currently `.gitignore`d (see §5 and risk R17), these audit files themselves are not yet tracked in git either — fixing that is this audit's own top recommended next action.
