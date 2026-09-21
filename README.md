# Species-Aware Antimicrobial Peptide Modelling

## Overview

This project develops quantitative machine-learning models for antimicrobial peptide (AMP) activity with a focus on pathogen-specific MIC prediction, structural modelling, mechanistic interpretability, and computational peptide design.

The central research question is:

> How much of antimicrobial peptide activity can be explained by peptide sequence alone, how much additional information is provided by broad bacterial context such as Gram classification, and how much requires species-specific modelling?

The project combines complementary sequence- and structure-based modelling approaches. Three-dimensional peptide structures are predicted with AlphaFold 3 and then used in two downstream branches:

1. **Structure-based graph modelling**
   - conversion of predicted peptide structures into molecular graphs
   - geometric or equivariant graph neural networks
   - integration of structural and physicochemical information

2. **Quantum-chemical modelling**
   - xTB-based calculations on predicted peptide geometries
   - electronic and electrostatic descriptors
   - integration of quantum-chemical information with structural representations

In parallel, sequence-based models provide a strong benchmark using classical descriptors, k-mer representations, protein language models, fine-tuned ESM-2 representations, and ensemble learning.

The long-term objective is a multimodal model combining peptide sequence, pathogen context, three-dimensional structure, and electronic information for quantitative AMP activity prediction and analysis.

---

## Project Concept

```text
                                     AMP / MIC database
                                            │
                       ┌────────────────────┴────────────────────┐
                       │                                         │
                       ▼                                         ▼
              Sequence modelling                      Structure prediction
                                                        AlphaFold 3
                       │                                         │
      descriptors / k-mers / ESM-2                              │
      RF / XGBoost / MLP / ensembles                  predicted 3D peptide
                       │                                         │
                       │                         ┌───────────────┴───────────────┐
                       │                         │                               │
                       │                         ▼                               ▼
                       │                  Structure GNN                  Quantum chemistry
                       │             geometric / equivariant               xTB
                       │                    modelling                 charges / dipoles /
                       │                                               electronic features
                       │                         │                               │
                       └─────────────────────────┴───────────────┬───────────────┘
                                                                 ▼
                                                   Final multimodal model
                                                                 │
                                      species-aware quantitative MIC prediction
                                                                 │
                                                    Intepretation, redesign, MD analysis
```

The GNN and quantum-chemistry branches both depend on the predicted three-dimensional peptide structure. They therefore share AlphaFold 3 structure prediction as a common upstream step rather than representing completely independent branches.

---

## Dataset

The primary experimental AMP database used in this project is **DBAASP**.

The data-processing pipeline extracts quantitative MIC measurements and links them to peptide sequence, experimental metadata, bacterial taxonomy, Gram classification, and peptide chemistry.

After filtering, standardisation, sequence quality control, and canonicalisation, the current modelling dataset contains:

- **43,504 peptide-species MIC observations**
- **10,354 unique canonical peptide sequences**
- **350 bacterial species**
- quantitative regression target: `log10_mic_ug_ml`

The fixed exact-sequence split contains:

| Split | Unique peptide sequences |
|---|---:|
| Train | 8,283 |
| Validation | 1,035 |
| Test | 1,036 |
| **Total** | **10,354** |

No exact peptide sequence occurs in more than one split.

The held-out test split is not used for the current model or ensemble selection.

---

## Data Processing

The data pipeline is organised sequentially under `src/data/`:

```text
src/data/
├── 01_ingestion/
├── 02_mic_parsing/
├── 03_taxonomy/
├── 04_gram/
├── 05_mic_standardization/
├── 06_species_pairs/
├── 07_sequence_qc/
├── 08_model_dataset/
└── 99_legacy/
```

The main processing workflow is:

```text
DBAASP
   ↓
MIC extraction
   ↓
species normalisation
   ↓
NCBI taxonomy mapping
   ↓
Gram annotation
   ↓
unit standardisation
   ↓
peptide-species aggregation
   ↓
sequence and chemistry QC
   ↓
canonical model dataset
   ↓
grouped train / validation / test split
```

---

## Sequence-Based Benchmark

The sequence benchmark evaluates increasingly expressive peptide representations while explicitly testing the contribution of biological context.

Three context settings are used:

- `none` — peptide information only
- `gram` — peptide + Gram classification
- `species` — peptide + target species

### Classical baselines

Implemented baseline models include:

- mean predictor
- Ridge regression
- Random Forest
- XGBoost
- k-mer TF-IDF + Ridge

### Protein language models

Implemented PLM-based approaches include:

- frozen ESM-2 embeddings + Ridge
- frozen ESM-2 embeddings + MLP
- fine-tuned ESM-2 end-to-end
- fine-tuned ESM representations + MLP
- fine-tuned ESM representations + XGBoost

### Hybrid representations

Implemented hybrid approaches include:

- ESM + k-mer + Ridge
- ESM + k-mer + Random Forest
- ESM + k-mer + XGBoost
- ESM + k-mer + MLP
- fine-tuned ESM + k-mer + MLP
- fine-tuned ESM + k-mer + XGBoost

Peptide modification and chemistry descriptors are retained where applicable.

---

## Evaluation

The primary regression metrics are:

- MAE
- RMSE
- R²
- Spearman correlation

The prediction target is:

`log10(MIC in µg/mL)`

Model development and model selection are performed on the train and validation splits.

The current exact-sequence benchmark was frozen before final held-out test evaluation.

---

## Ensemble Models

Two ensemble strategies are retained.

### Primary equal-weight ensemble

A predefined validation sweep evaluated fixed combinations of six species-aware base models.

The selected primary equal-weight ensemble is **E043**.

It contains four equally weighted models:

- Random Forest species
- frozen ESM MLP species
- frozen ESM + k-mer MLP species
- fine-tuned ESM + k-mer MLP species

Validation performance:

| Metric | Value |
|---|---:|
| MAE | 0.3799 |
| RMSE | 0.5032 |
| R² | 0.4676 |
| Spearman | 0.6571 |

### Ridge stacking

A second ensemble combines predictions from six fixed species-aware models using Ridge regression.

The stacking model was evaluated using grouped cross-validation on the validation meta-features.

Nested grouped validation performance:

| Metric | Value |
|---|---:|
| MAE | 0.3772 |
| RMSE | 0.5015 |
| R² | 0.4713 |
| Spearman | 0.6584 |

Frozen model-selection definitions are stored under:

`configs/model_selection/`

---

## Structural Modelling

AlphaFold 3 is used to generate structural representations for the unique peptide sequences.

The structure manifest currently separates peptides into:

| Structural group | Sequences | AF3 strategy |
|---|---:|---|
| Simple backbone, unmodified | 3,692 | MSA-free |
| Simple backbone, terminally modified | 4,931 | MSA-free backbone approximation |
| Disulfide-containing | 1,482 | Full MSA |
| Other structural complexity | 249 | Special review |

Total: **10,354 unique sequences**

Terminal modifications remain explicitly represented in the tabular dataset even when the AlphaFold structure corresponds only to the canonical peptide backbone.

Disulfide-containing peptides are processed separately using the normal AlphaFold 3 data pipeline with sequence, MSA, and template information.

Structure-processing utilities are located under:

```text
src/structure/
├── compare_af3_samples.py
├── prepare_af3_msa_free_batches.py
└── prepare_af3_full_msa_batches.py
```

---

## Planned Structure-GNN Branch

Predicted peptide structures will be converted into graph representations.

Potential node information includes:

- amino-acid identity
- residue or atomic coordinates
- local geometric information
- physicochemical descriptors
- potentially quantum-chemical descriptors

Potential edge information includes:

- covalent connectivity
- spatial neighbours
- inter-residue distances
- contact information
- disulfide connectivity

The structure-aware model will be benchmarked against the existing sequence-based models.

Candidate geometric or equivariant architectures include:

- EGNN
- PaiNN
- GVP-style networks
- related SE(3)-aware message-passing architectures

Development will be located under:

`src/gnn/`

---

## Planned Quantum-Chemistry Branch

The quantum-chemistry branch uses predicted three-dimensional peptide structures as molecular geometries for electronic-structure calculations.

Semi-empirical calculations such as **xTB** are planned.

Candidate quantities include:

- atomic partial charges
- molecular dipole moments
- orbital-related descriptors
- electrostatic properties
- global electronic descriptors
- local residue- or atom-level electronic information

Quantum-chemical information can later be incorporated either as:

- global peptide-level features,
- node and edge attributes for structure-aware models, or
- a separate learned representation fused with sequence and GNN outputs.

Development will be located under:

`src/qm/`

---

## Planned Multimodal Model

The final model is intended to integrate complementary information from sequence, structure, and quantum chemistry:

```text
AMP / MIC data
   │
   ├── sequence models ──────────────────────────────────┐
   │                                                     │
   └── AlphaFold 3 structure                             │
           │                                             │
           ├── structure GNN ────────────────────────────┤
           │                                             ├──→ multimodal fusion
           └── xTB / electronic descriptors ─────────────┘
                                                                 │
                                                                 ▼
                                                        MIC prediction
                                                             +
                                                         analysis
                                                             +
                                                   AMP prioritisation
```

The purpose is not only to improve predictive performance, but also to compare what different molecular representations capture about antimicrobial activity.

---

## Repository Structure

```text
Research-Project/
├── configs/
│   └── model_selection/
│
├── data/
│   ├── raw/
│   ├── interim/
│   └── processed/
│
├── src/
│   ├── data/
│   ├── evaluation/
│   ├── features/
│   ├── models/
│   ├── structure/
│   ├── gnn/
│   └── qm/
│
├── artifacts/
│   ├── alphafold3/
│   ├── baseline_*/
│   ├── embeddings/
│   ├── esm_*/
│   └── hybrid_*/
│
├── slurm/
├── logs/
├── notebooks/
├── results/
│
├── README.md
├── SETUP.md
├── pyproject.toml
└── uv.lock
```

`artifacts/` contains trained models, validation predictions, preprocessing objects, embeddings, model-selection outputs, and structure-processing metadata.

Large raw datasets and large computational outputs are not intended to be stored directly in Git.

---

## Setup

Clone the repository:

```bash
git clone https://github.com/DarioWalker9493/Research-Project.git

cd Research-Project

uv sync
```

### UBELIX

```bash
module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate /storage/homefs/dw18d007/conda-envs/research-project
```

Run scripts using:

```bash
uv run --frozen python <script.py>
```

### IBU cluster

```bash
conda activate /data/users/dwalker/conda-envs/research-project
```

Run scripts using:

```bash
uv run --frozen python <script.py>
```

---

## Reproducibility

The project uses several safeguards to maintain reproducibility:

- fixed exact-sequence train / validation / test split
- validation-only model selection
- frozen ensemble definitions
- versioned model-selection configurations
- saved model checkpoints
- saved preprocessing objects
- saved validation predictions
- explicit Slurm scripts for cluster jobs
- final test evaluation separated from model development

Future structure-GNN and quantum-chemistry experiments will follow the same split and evaluation principles.

Additional evaluation using sequence-similarity or homology-aware splits is planned to assess out-of-distribution generalisation.

---

## Current Status

| Component | Status |
|---|---|
| DBAASP data preparation | Complete |
| MIC standardisation | Complete |
| Species / Gram annotation | Complete |
| Exact-sequence split | Complete |
| Classical baselines | Complete |
| Frozen ESM benchmark | Complete |
| Fine-tuned ESM benchmark | Complete |
| Hybrid ESM / k-mer models | Complete |
| Validation ensemble selection | Frozen |
| Exact-sequence final evaluation | In progress |
| AlphaFold 3 structure generation | In progress |
| Structure-GNN | Planned |
| Quantum-chemistry branch | Planned |
| Multimodal fusion | Planned |
| AMP redesign | Planned |
| Molecular dynamics | Planned |
| Pareto optimazion | Planned |