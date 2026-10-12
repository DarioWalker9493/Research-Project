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
                                                    Interpretation, redesign, MD analysis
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

AlphaFold 3 structure generation and initial structural
quality control have been completed for 10,105 peptides.

### Initial structural dataset

The initial structure manifest contained 10,354 unique
canonical peptide sequences.

| Structural group | Peptides | AF3 strategy |
|---|---:|---|
| Unmodified backbone | 3,692 | MSA-free |
| Terminally modified backbone | 4,931 | MSA-free approximation |
| Disulfide-containing | 1,482 | Full MSA |
| Other structural complexity | 249 | Special review |
| **Total** | **10,354** | |

The 249 special-review peptides were not included in
the main AlphaFold 3 inference workflow.

### Additional chemical exclusions

Inspection of the original DBAASP intrachain-bond
annotations identified 76 disulfide-containing peptides
with additional non-disulfide covalent linkages.

These additional linkages included N-to-C-terminal
cyclization, lactam, lanthionine and methyl-lanthionine
connections.

The 76 peptides were excluded from the primary
chemically restricted structure-modelling cohort.

Consequently:

| Selection stage | Peptides |
|---|---:|
| Initial structure manifest | 10,354 |
| AlphaFold 3 predictions completed | 10,105 |
| After additional chemical exclusions | 10,029 |

The excluded peptides remain available in the original
dataset and structure-prediction outputs.

### AlphaFold 3 quality control

Structure quality control comprised three components:

1. Output completeness and confidence assessment.
2. Sequence consistency and backbone geometry.
3. Disulfide topology assessment using DBAASP annotations.

All 10,105 predicted peptides passed the implemented
confidence-file quality-control procedure.

The geometry screening included backbone completeness,
consecutive CA distances, peptide C-N distances and
cysteine SG-SG distances.

For disulfide-containing peptides, annotated cysteine
bond partners were additionally compared with predicted
SG-SG distances.

The final structure-screening classification was:

| Status | Peptides |
|---|---:|
| SCREEN_PASS | 9,576 |
| REVIEW | 453 |
| OUT_OF_SCOPE | 325 |
| **Total** | **10,354** |

### Final AF3-GNN screening cohort

The 9,576 SCREEN_PASS peptides comprise:

| Structural group | Peptides |
|---|---:|
| Unmodified backbone | 3,600 |
| Terminally modified backbone | 4,803 |
| Disulfide-containing | 1,173 |
| **Total** | **9,576** |

SCREEN_PASS indicates that a structure satisfied the
implemented computational geometry and topology
screening criteria.

It does not establish experimental structural accuracy.

For terminally modified peptides, the AlphaFold 3
structures approximate the amino-acid backbone.
The terminal chemical groups are not explicitly
represented at the atomic level.

These modifications will initially be supplied
as additional features to the AF3-GNN.

### Structure-processing scripts

The corresponding workflow is implemented under:

`src/structure/`

Principal quality-control scripts:

- `check_af3_outputs.py`
- `check_af3_quality.py`
- `check_af3_geometry.py`
- `check_af3_disulfides.py`
- `build_af3_final_qc_manifest.py`

The final screening manifest is:

`artifacts/alphafold3/af3_final_qc_manifest.csv`

The corresponding summary is:

`artifacts/alphafold3/af3_final_qc_summary.txt`

The structural screening dataset will subsequently be
joined with the experimental peptide-species MIC data.

Structure-specific exclusions do not automatically
remove experimental observations from sequence models.

---

## Structure-GNN Branch

The project will investigate graph neural networks
using complementary molecular representations.

Rather than immediately combining all available
structural and quantum-chemical features, individual
representations will first be evaluated separately.

This allows assessment of the predictive contribution
of each information source.

### Stage 1: AlphaFold 3 GNN

The initial model will use residue-level
three-dimensional graphs derived from AlphaFold 3.

Candidate graph features include:

- Amino-acid identities.
- Residue coordinates.
- Sequence connectivity.
- Spatial neighbours.
- Continuous inter-residue distances.
- Disulfide connectivity.
- Terminal modification annotations.
- Species-specific target context.

The initial target is quantitative MIC regression
using the existing log10(MIC in micrograms/mL)
response variable.

Terminal modifications will initially be represented
through additional model features rather than
chemically explicit atomic coordinates.

### Stage 2: Chemically explicit atomic GNN

RDKit-based molecular graph construction will be
investigated to represent complete molecular
connectivity.

This includes terminal modifications, chemical
bond types, atomic features and stereochemical
information where available.

### Stage 3: xTB-GNN

xTB-derived molecular geometries will be used
to construct a separate structure-based GNN.

The AF3-GNN and xTB-GNN will first be compared
as independent modelling approaches.

### Stage 4: Orbital GNN

Electronic structure information from available
quantum-chemical calculations will be investigated.

Candidate features include molecular orbital
energies and spatially resolved orbital descriptors.

### Stage 5: Vibrational GNN

A separate graph representation will investigate
vibrational information, including normal-mode
frequencies and atomic displacement features.

### Stage 6: Multimodal modelling

Subsequent models will investigate combining:

- Sequence and ESM-2 representations.
- AlphaFold 3 structural embeddings.
- Chemically explicit atomic representations.
- xTB-derived geometries.
- Electronic and orbital information.
- Vibrational information.
- Bacterial species context.

### Evaluation strategy

Initial GNN development will use controlled
training and validation assignments.

A final homology-aware evaluation protocol will
be established for comparative assessment.

All model classes will ultimately be retrained
and evaluated under a shared protocol.

When computational coverage differs, matched
peptide and peptide-species subsets will be
used for direct model comparisons.

Development is located under:

`src/gnn/`

---

## Quantum-Chemistry Branch

Quantum-chemical structure preparation and calculations
are in progress using the available HPC infrastructure.

The overall workflow includes molecular preparation,
semi-empirical geometry optimization and higher-level
electronic-structure calculations.

### Molecular preparation

Molecular structures are prepared from peptide
sequence and chemical annotation information.

Chemically explicit preparation is particularly
important for terminally modified peptides because
the original AlphaFold 3 backbone predictions do
not explicitly contain the terminal modifications.

Bond connectivity, protonation and molecular
charge must be checked when constructing
quantum-chemical input structures.

### xTB calculations

xTB is used to investigate optimized molecular
geometries and available electronic descriptors.

Candidate outputs include:

- Optimized atomic coordinates.
- Atomic partial charges.
- Molecular dipole moments.
- Bond-order descriptors.
- Orbital-related quantities.
- Other available electronic properties.

Calculation success and structural validity
will be assessed separately.

A successful Slurm termination is not sufficient
evidence that the molecular calculation produced
a chemically valid result.

### DFT calculations

Higher-level electronic-structure calculations
are being developed and executed in stages.

Their eventual use in machine learning will
depend on computational completion, quality
control and feature availability.

### Orbital and vibrational information

Electronic orbital information and vibrational
descriptors will be investigated as separate
molecular representations.

The corresponding models will be compared against
the AF3 and xTB geometry-based GNNs.

### Computational workflows

Relevant scripts and configurations are located in:

`src/qm/`

`slurm/`

Calculation-specific parameters, successful
calculations and resulting model coverage will
be documented in the supplementary methods.

No final xTB or DFT dataset size is reported
until the associated quality-control procedures
have been completed.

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
| Classical ML baselines | Complete |
| Frozen ESM-2 benchmark | Complete |
| Fine-tuned ESM-2 benchmark | Complete |
| Hybrid ESM / k-mer models | Complete |
| Validation ensemble selection | Frozen |
| Exact-sequence benchmark | Existing results available |
| AlphaFold 3 structure generation | Complete |
| AlphaFold 3 confidence QC | Complete |
| AlphaFold 3 geometry QC | Complete |
| Disulfide topology QC | Complete |
| AF3 final screening manifest | Complete |
| Basic AF3-GNN | Next development stage |
| RDKit atomic GNN | Planned |
| xTB calculations | In progress |
| DFT workflow | In progress |
| xTB-GNN | Planned |
| Orbital GNN | Planned |
| Vibrational GNN | Planned |
| Multimodal fusion | Planned |
| Final homology-aware evaluation | Planned |
| AMP redesign and prioritisation | Planned |
| Molecular dynamics | Planned |
| Multi-objective Pareto optimization | Planned |

---

---

## Supplementary Materials and Methods

Detailed documentation of data acquisition, MIC processing,
chemical annotation, AlphaFold 3 inference, structural
quality control and subsequent modelling procedures
is maintained in:

[Supplementary Materials and Methods](docs/MATERIALS_AND_METHODS.md)

The document is intended to provide reproducible
methodological details and serve as the foundation
for future supplementary material accompanying
a scientific publication.

Methods are added as the corresponding computational
procedures are implemented and validated.
