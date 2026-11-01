# 🧬 CELL-RESET v8.0

## Core Regulatory Programs Governing Neuroendocrine-to-Resistant State Transitions in Small-Cell Lung Cancer

---

## 🔬 Project Overview

CELL-RESET v8.0 is a fully computational systems biology framework designed to identify and prioritize master regulatory factors that drive cell-state transitions in Small-Cell Lung Cancer (SCLC).

The project integrates:
- Single-cell RNA sequencing (scRNA-seq)
- Gene regulatory network (GRN) inference
- Trajectory and pseudotime analysis
- Functional dependency data (DepMap)
- Perturbation signatures (LINCS)

The goal is to determine whether SCLC therapy resistance arises from a conserved regulatory program or multiple independent transcriptional trajectories.

---

## ❓ Research Question

Do therapy-resistant cell states in SCLC arise from a conserved Core Transition Program (CTP), and can these regulatory drivers be systematically identified using integrated single-cell transcriptomics, gene regulatory networks, and functional genomics data?

---

## 🧠 Hypothesis

Therapy-resistant SCLC states are driven by a reproducible Core Transition Program consisting of a small set of transcriptional regulators that can be consistently identified across independent single-cell datasets.

---

## ⚙️ Pipeline Overview

CELL-RESET follows a modular, reproducible computational workflow:

Raw Data
↓
Quality Control
↓
Normalization & Integration
↓
Cell-State Identification
↓
Trajectory Inference
↓
Gene Regulatory Network Inference
↓
Core Transition Program Discovery (CTP)
↓
CTPS Scoring System
↓
Functional Validation (DepMap)
↓
Drug Perturbation Analysis (LINCS)
↓
Biological Interpretation


---

## 🧬 Key Components

### 🧫 Cell-State Atlas
Identification of major SCLC transcriptional states:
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
Inference of transcriptional control architecture using:
- SCENIC / pySCENIC  
- GRNBoost2  
- regulon-based TF activity modeling  

---

### 🎯 Core Transition Program (CTP)
A cross-dataset conserved set of transcriptional regulators associated with progression toward therapy-resistant states.

---

### 📊 CTPS (Core Transition Program Score)
A multi-factor scoring system integrating:

- Trajectory influence  
- Regulon activity  
- Network centrality  
- State specificity  
- Cross-dataset reproducibility  
- Functional dependency (DepMap)  

---

## 🧪 Datasets Used

### Single-cell RNA-seq (GEO)
- GSE281740  
- GSE138267  
- GSE164404  

### Functional Genomics
- DepMap (CCLE + CRISPR screens)

### Perturbation Signatures
- LINCS L1000 database  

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
- Trajectory maps of tumor evolution  
- Gene regulatory networks  
- Ranked master regulator list (CTPS)  
- Functional validation results (DepMap)  
- Drug perturbation predictions (LINCS)  
- Publication-quality figures  

---

## 🧠 Scientific Contribution

CELL-RESET v8.0 introduces a unified computational framework that connects:

- Cell-state structure  
- Temporal transitions  
- Regulatory network logic  
- Functional gene dependency  

Unlike existing methods that analyze these independently, CELL-RESET integrates all layers into a single interpretable system for identifying **drivers of cancer cell-state plasticity**.

---

## ⚠️ Limitations

- Computational predictions require experimental validation  
- scRNA-seq data may contain batch effects  
- GRN inference is correlation-based, not direct causation  
- Cell-line dependency data may not fully represent patient tumors  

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

Active development — CELL-RESET v8.0 (Computational Framework Phase)

