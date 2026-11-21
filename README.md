# 🧬 CELL-RESET v8.0

## Core Regulatory Programs Governing Neuroendocrine-to-Resistant State Transitions in Small-Cell Lung Cancer

---

## 🔬 Project Overview

CELL-RESET v8.0 is a fully computational systems biology framework that identifies and screens **candidate** regulatory factors associated with cell states in Small-Cell Lung Cancer (SCLC), using a pre-committed, falsifiable evidence rule rather than a single "best guess."

The project integrates:
- Single-cell RNA sequencing (scRNA-seq)
- Gene regulatory network (GRN) inference
- Trajectory and pseudotime analysis
- Functional dependency data (DepMap)

Perturbation signatures (LINCS) were part of the original project design but were **never acquired** (no LINCS/L1000/CMap data exists in this repository) — see **Current Project Status** below.

The goal is to determine whether SCLC therapy resistance is associated with a small set of consistently-identified transcriptional regulators, under an evidence standard strict enough to say "no" if the data doesn't support it — which, as of this writing, it does not for any single candidate (see Current Project Status).

---

## 📍 Current Project Status (as of 2026-11-21)

| Phase | Status |
|---|---|
| 1. Data ingestion | Complete |
| 2. Preprocessing/integration | Complete |
| 3. Cell-state annotation | Complete, with disclosed caveats (see Limitations) |
| 4. Trajectory analysis | Complete, with disclosed caveats |
| 5. GRN inference + candidate evidence screening | Complete — **0 of the top 30 candidate regulators met every criterion of the pre-committed decision rule** (see `results/reports/phase5_grn011_2026-10-12/reg004_reg005_candidate_report.md`) |
| 6. Perturbation/reprogramming (the "CTP/CTPS" and LINCS-based components described below) | **Formal NO-GO decision** — not started, by a documented decision, not by omission (see `results/reports/phase5_grn011_2026-10-12/phase6_gate_assessment.md`) |

**The sections below describing Core Transition Program (CTP) discovery, CTPS scoring, and LINCS-based drug perturbation describe the project's original design/aspiration, not work that has been completed.** They are kept in this README for context on project intent, clearly labeled, rather than silently deleted.

---

## ❓ Research Question

Do therapy-resistant cell states in SCLC arise from a conserved Core Transition Program (CTP), and can these regulatory drivers be systematically identified using integrated single-cell transcriptomics, gene regulatory networks, and functional genomics data?

---

## 🧠 Hypothesis

Therapy-resistant SCLC states are driven by a reproducible Core Transition Program consisting of a small set of transcriptional regulators that can be consistently identified across independent single-cell datasets.

---

## ⚙️ Pipeline Overview

CELL-RESET follows a modular, reproducible computational workflow. Steps actually completed are marked ✅; steps that were part of the original design but not built are marked ⛔ (NOT built, Phase 6 NO-GO):

Raw Data
↓
Quality Control ✅
↓
Normalization & Integration ✅
↓
Cell-State Identification ✅
↓
Trajectory Inference ✅
↓
Gene Regulatory Network Inference ✅
↓
Candidate-Evidence Screening (5-criterion decision rule; 0/30 candidates passed) ✅
↓
Core Transition Program Discovery (CTP) ⛔ not built — see Current Project Status
↓
CTPS Scoring System ⛔ not built
↓
Functional Validation (DepMap) ✅ (used directly in the candidate-evidence screening step above, not as a separate later stage)
↓
Drug Perturbation Analysis (LINCS) ⛔ no LINCS data acquired; Phase 6 NO-GO
↓
Biological Interpretation ✅ (this README + the final report)


---

## 🧬 Key Components

### 🧫 Cell-State Atlas
Identification of major SCLC transcriptional states. This four-subtype naming convention (standard field terminology, not a CELL-RESET-original classification) follows Rudin CM, et al. "Molecular subtypes of small cell lung cancer: a synthesis of human and mouse model data." *Nat Rev Cancer*. 2019;19(5):289-297. doi:10.1038/s41568-019-0133-9 — this cohort's own clusters do not cleanly separate into these four subtypes (see Limitations):
- ASCL1-high neuroendocrine states  
- NEUROD1-driven states  
- POU2F3-like variant states  
- YAP1-associated non-neuroendocrine states  

---

### ⏳ Trajectory Analysis
Reconstruction of cellular transitions using:
- Pseudotime analysis  
- Diffusion maps  
- RNA velocity (conceptual integration)  
- CellRank transition modeling  

---

### 🧠 Gene Regulatory Networks (GRNs)
**Actual method used**: a native scikit-learn `ExtraTreesRegressor` ensemble (a GENIE3-equivalent, Huynh-Thu et al. 2010) — not GRNBoost2/arboreto or SCENIC/pySCENIC, both of which were investigated and found incompatible with this project's Python/dask environment (two diagnosed, documented bugs; see `cellreset/grn/network.py`'s module docstring). This is a scientifically-motivated substitution within the same GENIE3/GRNBoost2 method family, not an independently peer-reviewed equivalence claim. Top-20-per-target pruning is applied before any ranking is interpreted.

---

### 🎯 Core Transition Program (CTP) — ⛔ not built
Originally envisioned as a cross-dataset conserved set of transcriptional regulators. **Not implemented** (`cellreset/ctp/*.py` remain empty stubs) — superseded in practice by the candidate-evidence screening described under Current Project Status, which found no candidate meeting its discovery-stage evidence bar.

---

### 📊 CTPS (Core Transition Program Score) — ⛔ not built
Originally envisioned as a multi-factor composite score (trajectory influence, regulon activity, network centrality, state specificity, cross-dataset reproducibility, DepMap dependency). **Not implemented.** The project instead uses REG-004/REG-005's explicit, literal five-criterion decision rule (never a single blended score) — a deliberate design choice, not a fallback: a blended composite score could not distinguish "measured and failed" from "never measured" the way the literal rule does (see `results/reports/phase5_grn011_2026-10-12/reg005_decision_rule_definition.md`).

---

## 🧪 Datasets Used

### Single-cell RNA-seq (GEO)
- GSE281740  
- GSE138267  
- GSE164404  

### Functional Genomics
- DepMap (CCLE + CRISPR screens)

### Perturbation Signatures — ⛔ not acquired
- LINCS L1000 database was part of the original design; **no LINCS/L1000/CMap data was ever downloaded or used** (confirmed absent from `data/`; Phase 6 NO-GO).

---

## 💻 Technology Stack

### Programming
- Python 3.10+

### Libraries
- Scanpy  
- NumPy  
- Pandas  
- SciPy  
- Matplotlib  
- Seaborn  

### Development Tools
- Jupyter Notebook  
- VS Code  
- Git / GitHub  

---

## 📁 Project Structure
CELL-RESET/
│
├── cellreset/ # Core computational engine
├── notebooks/ # Step-by-step analysis pipeline
├── data/ # Raw and processed datasets
├── analysis/ # Intermediate outputs
├── results/ # Final tables and scores
├── figures/ # Publication-ready figures
├── docs/ # Research documentation
├── scripts/ # Pipeline execution scripts
├── config/ # Configuration files
├── poster/ # Science fair presentation


---

## 📊 Outputs

This project produces:

- SCLC cell-state atlas
- Trajectory maps (pseudotime; explicitly not a claim of biological/temporal direction — see Limitations)
- A pruned gene regulatory network (221,831 candidate edges, 1,378 transcription factors)
- A 30-candidate evidence table with a five-criterion decision-rule outcome for each (0/30 met every criterion; see Current Project Status) — **not** a ranked "master regulator" list
- DepMap functional-validation results, including a disclosed cohort-representativeness caveat
- Figures (not yet regenerated from the final, frozen code/data as of this writing — see DOC-003)

Drug perturbation predictions (LINCS-based) were never produced — see Current Project Status.

---

## 🧠 Scientific Contribution

No claim of methodological novelty relative to the broader computational-regulatory-genomics literature is made here — that comparison has not been researched. What this project does contribute, concretely: a computational framework connecting cell-state structure, pseudotime ordering, GRN inference, and DepMap functional dependency into one pipeline, together with an actively-tested, falsification-oriented evidence screen (dissociation-stress confounding, seed-refit stability, a newly-characterized sample-composition sensitivity, and DepMap cohort-representativeness) that is capable of rejecting a candidate, not just ranking one. The most defensible result of this project to date is that rejection itself — a pre-committed rule finding 0 of 30 candidates sufficiently supported — not the identification of any "driver of cancer cell-state plasticity."

---

## ⚠️ Limitations

This section is intentionally brief — the full, itemized limitations list (19 items, grouped into cohort/data-scope, GRN/candidate-evidence, technical/reproducibility, and explicitly-out-of-scope) lives in `results/reports/phase5_final_audit_2026-10-12/final_report_results_draft.md` Section 8 (DOC-004) and is kept there, not duplicated here, to avoid the two documents drifting apart. Headlines:

- Single PDX cohort; no IC50/viability or other measured drug-response phenotype exists anywhere in the data.
- GRN inference is correlation-based (tree-ensemble feature importance), not direct causation; no edge has ChIP-seq, motif, or perturbation confirmation.
- DepMap's tested cell-line population does not represent this cohort's own subtype composition (checked directly, not assumed — see REG-003).
- Candidate rankings are sensitive to dataset composition, not just to model-fitting noise — a newly-characterized, previously-undetected limitation (GRN-011).
- Cell-line dependency data (DepMap) may not fully represent patient tumors.
- Phase 6 (perturbation/reprogramming) is a documented NO-GO, not an in-progress item.

---

## 🛡️ Reproducibility

All analyses are fully modular and reproducible.

To run the pipeline:

```bash
python main.py
```

`main.py` runs Phase 1 (data ingestion) end-to-end; it is currently the
only single-command entry point. Phases 2 onward (preprocessing,
annotation, trajectory, GRN, and all later analyses) are each run via
their own script under `scripts/` or the corresponding notebook under
`notebooks/` — there is not yet one script that runs every phase
back-to-back. Each stage can also be executed independently via
notebooks.

👤 Author

Taheem Mustaneer
Westwood High School
Round Rock, Texas, USA

📌 Ethics & Data Use

This project uses only publicly available, de-identified datasets.
No human subjects, animal experiments, or wet-lab procedures are involved.

🚀 Status

Phases 1–5 complete (candidate GRN inference and evidence screening finished, 0/30 candidates met the discovery-stage bar). Phase 6 is a formal NO-GO, not in progress. Final report assembly in progress, targeting 2026-11-28.

