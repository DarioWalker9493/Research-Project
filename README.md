# Species-Aware Antimicrobial Peptide Modelling

## Overview

This project develops quantitative machine-learning models
for antimicrobial peptide (AMP) activity with a focus on
species-specific MIC prediction, structural modelling,
quantum-chemical calculations, and computational peptide design.

The central research question is:

> How much of antimicrobial peptide activity can be explained
> by peptide sequence alone, how much additional information
> is provided by broad bacterial context such as Gram
> classification, and how much requires species-specific
> modelling?

The project investigates complementary molecular
representations:

1. **Sequence-based modelling**
   - Classical machine-learning models.
   - Amino-acid and physicochemical descriptors.
   - k-mer representations.
   - Pretrained ESM-2 embeddings.
   - Hybrid sequence representations and ensemble learning.

2. **Structure-based modelling**
   - AlphaFold 3 structure prediction.
   - Residue-level and atom-level molecular graphs.
   - Graph neural networks and equivariant graph neural networks.

3. **Quantum-chemical modelling**
   - Chemically explicit molecular preparation.
   - GFN2-xTB geometry optimization.
   - Density-functional theory single-point calculations.
   - Electronic and orbital-based molecular representations.
   - Integration of quantum-chemical information with
     structural representations.

The long-term objective is a multimodal model combining
peptide sequence, pathogen context, three-dimensional
structure and quantum-chemical information for quantitative
AMP activity prediction and computational peptide design.

---

## Project Concept

~~~text
                    Experimental AMP / MIC dataset
                                  |
                +-----------------+------------------+
                |                                    |
                v                                    v
        Sequence modelling                   AlphaFold 3
                |                                    |
        Classical ML / ESM-2                 Structural QC
        Hybrid representations                       |
                |                          +---------+---------+
                |                          |                   |
                |                          v                   v
                |                       AF3-GNN       Chemical preparation
                |                                              |
                v                                              v
        Sequence-edge GNN                              GFN2-xTB
                                                               |
                                                      +--------+--------+
                                                      |                 |
                                                      v                 v
                                                   xTB-GNN             DFT
                                                                        |
                                                                        v
                                                                   Orbital GNN

                                  |
                                  v
                        Multimodal modelling
                                  |
                                  v
                  Species-aware quantitative MIC prediction
                                  |
                                  v
                    AMP redesign and prioritisation
                                  |
                                  v
                         Molecular dynamics
~~~

The structural and quantum-chemical branches share
AlphaFold 3 structure prediction as a common upstream step.

Individual representations are evaluated separately before
multimodal integration to assess their predictive contribution.

Vibrational molecular representations are considered as
an additional planned investigation.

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

### Structural and quantum-chemical datasets

The experimental sequence dataset is retained separately
from the structural and quantum-chemical cohorts.

| Dataset | Unique peptides |
|---|---:|
| Experimental modelling dataset | 10,354 |
| Completed AlphaFold 3 predictions | 10,105 |
| AF3 SCREEN_PASS | 9,576 |
| Final xTB dataset v1 | 8,982 |
| DFT production input population | 8,982 |

The final xTB release contains one selected and
quality-controlled geometry per peptide.

The final DFT output population will be established
after production, recovery and electronic-feature QC.

Structure-specific exclusions do not automatically
remove observations from the experimental sequence
dataset.

Matched peptide and peptide-species subsets will be
used for controlled comparisons between molecular
representations.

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

The sequence benchmark evaluates increasingly expressive
peptide representations while explicitly testing the
contribution of biological context.

Three context settings are used:

- `none` — peptide information only
- `gram` — peptide and Gram classification
- `species` — peptide and target species

### Classical baselines

Implemented baseline approaches include:

- Mean predictor.
- Ridge regression.
- Random Forest.
- XGBoost.
- k-mer TF-IDF and Ridge regression.

### Protein language models

The protein language model branch uses pretrained
ESM-2 embeddings as fixed sequence representations.

Implemented approaches include:

- ESM-2 embeddings and Ridge regression.
- ESM-2 embeddings and a multilayer perceptron.

### Hybrid representations

Hybrid models combine pretrained ESM-2 embeddings
with complementary sequence and chemical descriptors.

Implemented approaches include:

- ESM-2 + k-mer + Ridge regression.
- ESM-2 + k-mer + Random Forest.
- ESM-2 + k-mer + XGBoost.
- ESM-2 + k-mer + multilayer perceptron.

Peptide modification and chemistry descriptors
are retained where applicable.

### Final benchmark generation

The existing sequence-model implementations and
benchmark results are retained as development records.

The selected sequence-model classes will be retrained
and evaluated using the final dataset definitions,
consistent preprocessing and a shared evaluation protocol.

Final model performance will be reported after this
benchmark has been completed.

---

## Evaluation

The primary regression metrics are:

- Mean absolute error (MAE).
- Root mean squared error (RMSE).
- Coefficient of determination (R²).
- Spearman rank correlation coefficient.

The quantitative prediction target is:

`log10(MIC in µg/mL)`

Model development and model selection are performed
using the training and validation datasets.

Held-out test data are reserved for final evaluation.

The existing exact-sequence benchmark is retained
as a development-stage evaluation.

The final comparative benchmark will additionally
investigate sequence-similarity or homology-aware
data splitting to assess generalisation to
structurally and sequentially distinct peptides.

Where computational coverage differs between
representations, model comparisons will use matched
peptide and peptide-species subsets.

---

## Ensemble Models

Ensemble learning is investigated to assess whether
different molecular representations provide
complementary predictive information.

Two ensemble strategies are considered:

### Equal-weight ensembles

Predictions from selected individual regression
models are combined using equal weights.

### Ridge stacking

Predictions from selected individual models are
combined using a Ridge regression meta-model.

Meta-model development and ensemble selection
must be separated from held-out test evaluation.

Existing ensemble definitions and development-stage
results are retained in:

`configs/model_selection/`

Final ensemble composition and performance will be
established after retraining and evaluation of the
selected sequence and structural models.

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

`src/af3/`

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

Graph neural networks are investigated using
complementary molecular representations.

Individual representations are evaluated separately
before their integration into multimodal models.

Both conventional graph neural networks (GNNs)
and equivariant graph neural networks (EGNNs)
are considered.

### Sequence-edge GNN

Sequence-based molecular graphs provide a reference
representation without requiring predicted
three-dimensional coordinates.

Amino acids are represented as graph nodes,
with edges defined by peptide sequence connectivity.

This representation allows assessment of the
additional predictive contribution of spatial
and quantum-chemical information.

### Stage 1: AlphaFold 3 GNN

AlphaFold 3 structures provide residue-level
three-dimensional molecular representations.

Candidate graph features include:

- Amino-acid identities.
- Residue coordinates.
- Sequence connectivity.
- Spatial neighbours.
- Continuous inter-residue distances.
- Disulfide connectivity.
- Terminal modification annotations.
- Species-specific target context.

Existing implementations include:

| Representation | Architectures |
|---|---|
| C-alpha-based graphs | GNN, EGNN |
| Backbone-based graphs | GNN, EGNN |

The existing implementations will be retained
and evaluated again using the final dataset
and evaluation protocol.

### Stage 2: xTB-GNN

Chemically explicit molecular geometries obtained
from GFN2-xTB calculations are used to investigate
higher-resolution structural representations.

Potential graph information includes:

- Atomic identities and physicochemical properties.
- Explicit molecular connectivity.
- Terminal chemical modifications.
- Disulfide connectivity.
- Atomic coordinates and interatomic distances.
- Stereochemical information.
- Validated xTB-derived electronic descriptors.

Chemical graph construction may use RDKit
and validated molecular topology records.

No separate RDKit-only predictive model is
required for the current modelling strategy.

The final xTB structural population contains
8,982 quality-controlled peptide geometries.

Residue-level and atom-level representations
will be considered during graph construction.

### Stage 3: Orbital GNN

Electronic structure information obtained
from DFT single-point calculations will be
investigated as an additional molecular
representation.

Candidate information includes:

- Molecular orbital energies.
- Frontier molecular orbital properties.
- HOMO-LUMO energy gaps.
- Atomic electronic descriptors.
- Spatially resolved orbital information.
- Molecular electrostatic properties.

The exact orbital representation and feature
extraction procedure must be validated before
model training.

### Stage 4: Vibrational GNN

Vibrational molecular representations are
considered as a separate planned investigation.

Potential information includes:

- Normal-mode frequencies.
- Atomic displacement vectors.
- Local vibrational descriptors.

A production vibrational dataset has not
yet been established.

### Stage 5: Multimodal modelling

Subsequent models will investigate combining:

- Sequence and pretrained ESM-2 representations.
- AlphaFold 3 structural embeddings.
- xTB-derived molecular representations.
- DFT-derived electronic and orbital information.
- Vibrational information where available.
- Bacterial species context.

### Evaluation strategy

All selected model classes will ultimately
be retrained and evaluated under a shared
evaluation protocol.

Matched dataset subsets will be used to
quantify the contribution of each representation
independently of differences in data coverage.

Graph construction, model implementations,
training workflows and evaluation scripts
are located under:

`src/structure/`

---

## Quantum-Chemistry Branch

The quantum-chemical workflow combines chemically
explicit molecular preparation, semiempirical
geometry optimization and density-functional
theory single-point calculations.

Calculations are executed using the available
high-performance computing infrastructure.

### Molecular preparation

Molecular structures are prepared from AlphaFold 3
predictions, peptide sequences and DBAASP chemical
annotations.

Chemically explicit preparation includes:

- Hydrogen completion and protonation.
- Molecular charge assignment.
- Terminal modification reconstruction.
- Covalent bond connectivity.
- Disulfide topology.
- Stereochemical integrity.
- Initial geometry quality control.

Where necessary, dedicated conformational recovery
and restrained molecular-mechanics minimization
were performed before quantum-chemical optimization.

Original structures and recovery provenance are
retained.

### xTB geometry optimization

The semiempirical production workflow uses
GFN2-xTB geometry optimization.

Both standalone xTB and ORCA-native GFN2-xTB
implementations were used within the production
and recovery workflows.

The recovery strategies included:

- Restarting interrupted geometry optimizations.
- Targeted SCF and geometry recovery.
- Alternative conformer preparation.
- Disulfide-aware torsional recovery.
- Restrained OpenMM minimization.
- Lower-cost quantum-chemical or force-field
  preoptimization where required.

Recovery intermediates are distinguished from
the accepted final GFN2-xTB geometries.

### Global chemistry quality control

Successful computational termination alone
was not considered sufficient for final
structure acceptance.

The final chemistry-QC workflow assessed:

- Documented geometry convergence.
- Atom identity and ordering.
- Molecular composition.
- Covalent bond integrity.
- Hydrogen connectivity.
- Terminal modification chemistry.
- Stereochemical preservation.
- Annotated disulfide connectivity.
- Nonbonded atomic clashes.
- Calculation and geometry provenance.

Peptides whose artificially closed AlphaFold 3
structures had been opened during recovery
were excluded from the final xTB population.

### Final xTB results

| Sequential selection stage | Peptides |
|---|---:|
| Original structural manifest | 10,354 |
| AF3 SCREEN_PASS | 9,576 |
| After opened-cycle exclusions | 9,470 |
| Documented production success | 9,319 |
| After geometry-convergence screening | 9,161 |
| After disulfide-topology screening | 9,147 |
| After remaining chemistry-QC exclusions | 8,983 |
| Final xTB dataset v1 | 8,982 |

One peptide was withheld from the final release
because the available annotation did not
unambiguously define its modification stereochemistry.

The global chemistry-QC workflow independently
considered 9,512 peptides and 9,533 candidate
geometries.

For peptides with multiple passing conformers,
one final geometry was selected using documented
conformer-selection decisions.

All 8,982 final geometries passed the
release provenance audit.

| Provenance category | Peptides |
|---|---:|
| Direct standalone xTB evidence | 7,174 |
| Direct ORCA evidence | 1,230 |
| Reconciled historical trajectory evidence | 578 |
| **Total** | **8,982** |

The final xTB release contains one selected
geometry per peptide, available reference
topology, relevant calculation outputs and
quality-control records.

The central dataset is stored under:

`dataset/xtb/`

Version-controlled release records:

`artifacts/qm_global/final_xtb_release_v1/`

### Density-functional theory

The final xTB geometries are used as fixed
molecular inputs for DFT single-point calculations.

The production method is:

| Parameter | Method |
|---|---|
| Software | ORCA 6.1.1 |
| Composite method | r²SCAN-3c |
| Orbital basis | Modified def2-mTZVPP |
| Dispersion correction | D4 |
| Basis-set correction | gCP |
| Solvation model | CPCM(Water) |
| SCF convergence | TightSCF |
| Calculation type | Single-point energy |
| Input geometries | Final GFN2-xTB structures |

The DFT production input keywords are:

`! r2SCAN-3c TightSCF CPCM(Water) SP`

No additional DFT geometry optimization
is performed in this production workflow.

The DFT calculations are intended to provide
higher-level electronic-structure information
for subsequent molecular descriptor extraction
and orbital-aware graph modelling.

### DFT production

The frozen DFT manifest contains all
8,982 peptides of the final xTB release.

Resource allocation is based on molecular size.

| Tier | Atoms | Peptides | MPI ranks | RAM (GiB) | Walltime |
|---|---:|---:|---:|---:|---:|
| S | <=250 | 2,675 | 8 | 32 | 2 h |
| M | 251–450 | 4,871 | 16 | 64 | 4 h |
| L | 451–650 | 1,072 | 16 | 96 | 8 h |
| XL | 651–1,000 | 334 | 16 | 128 | 12 h |
| XXL | >1,000 | 30 | 16 | 200 | 24 h |
| **Total** | | **8,982** | | | |

Initial production status on 8 December 2026:

| Tier | Completed | Failed | Status |
|---|---:|---:|---|
| S | 2,616 | 59 | Initial array finished |
| M | — | — | Planned |
| L | — | — | Planned |
| XL | — | — | Planned |
| XXL | — | — | Planned |

The S-tier initial execution success rate
was 97.79%.

Failed calculations require individual
failure classification and targeted recovery.

### DFT quality control

Automated DFT acceptance criteria include:

- Validated input manifest and geometry checksums.
- Correct molecular atom count and assigned charge.
- Explicit SCF convergence evidence.
- Normal ORCA termination.
- Finite final electronic energy.
- Nonempty GBW wavefunction file.
- Verified output-file integrity.

Calculation attempts are stored separately
to preserve production and recovery provenance.

Final electronic-feature validation is
performed separately from initial calculation
acceptance.

DFT production outputs are stored under:

`dataset/dft/outputs/`

### Electronic and orbital representations

The quantum-chemical calculations provide
the basis for investigating:

- Molecular electronic energies.
- Frontier molecular orbital energies.
- HOMO-LUMO gaps.
- Atomic partial charges.
- Molecular dipole moments.
- Bond-order descriptors.
- Spatial orbital representations.
- Additional validated electronic descriptors.

The availability, numerical validity,
units and consistency of the required
descriptors must be established before
their integration into predictive models.

### Computational workflows

Quantum-chemical workflows are organized by method:

- `src/gfn2_xtb/`: geometry optimization, single-point calculations and pilots.
- `src/dft/`: DFT single-point calculations and pilots.
- `src/quantum/`: planned quantum-chemical machine-learning models.

The original validated QM workflows are preserved byte-identically in
`archive/qm_workflows_v1/`, with `src/qm` retained as a compatibility
symbolic link.

The existing production SLURM scripts retain their validated historical
paths. The reorganized QM modules are working copies requiring
version-specific validation before new production runs.

Historical manifests and checksum inventories remain unchanged.

Frozen quantum-chemical audit records:

`artifacts/qm_global/`

Large molecular datasets and calculation
outputs are retained on HPC storage and
excluded from Git.

Detailed preparation and recovery procedures
are documented in the supplementary
materials and methods.

---

## Planned Multimodal Model

The final multimodal model is intended to
combine complementary molecular representations.

~~~text
Sequence descriptors / ESM-2 ----+
                                 |
Sequence-edge GNN ---------------+
                                 |
AlphaFold 3 GNN -----------------+
                                 |
xTB-GNN -------------------------+--> Multimodal fusion
                                 |           |
Orbital GNN ---------------------+           v
                                 |     MIC prediction
Vibrational GNN (planned) -------+           |
                                 |           v
Species context -----------------+     AMP prioritisation
~~~

Individual model representations will first
be evaluated independently.

Multimodal integration will subsequently
investigate whether combining molecular
representations improves quantitative
species-specific AMP activity prediction.

The long-term computational design workflow
includes peptide redesign, candidate
prioritisation and molecular dynamics
investigations.

---

## Repository Structure

```text
Research-Project/
├── archive/
│   ├── qm_workflows_v1/     # Frozen historical QM workflows
│   └── sequence_workflows_v1/  # Historical sequence workflows
├── configs/
├── data/                   # Source and intermediate data
├── dataset/                # Released datasets; HPC storage
│   ├── xtb/
│   └── dft/
├── src/
│   ├── af3/
│   ├── baseline/
│   ├── data/
│   ├── dft/
│   │   ├── pilot/
│   │   └── singlepoint/
│   ├── features/
│   ├── gfn2_xtb/
│   │   ├── optimization/
│   │   ├── pilot/
│   │   └── singlepoint/
│   ├── multimodal/
│   ├── qm -> ../archive/qm_workflows_v1
│   ├── quantum/
│   ├── sequence/
│   └── structure/
├── artifacts/
├── docs/
├── figures/
├── logs/
├── slurm/
│   ├── af3/
│   ├── data/
│   ├── dft/
│   ├── sequence/
│   ├── structure/
│   └── xtb/
├── README.md
├── SETUP.md
├── pyproject.toml
└── uv.lock
```

The historical exact-sequence evaluation, ESM-2 fine-tuning
and ensemble workflows are preserved in
`archive/sequence_workflows_v1/`. The active sequence modelling
workflows use the Homology60 benchmark without fine-tuning.

`artifacts/` contains trained models, validation predictions, preprocessing objects, embeddings, model-selection outputs, and structure-processing metadata.

The central `dataset/` directory contains released
molecular datasets and large computational outputs.

It is excluded from Git and retained on HPC storage.

The corresponding release manifests, quality-control
records, checksum inventories, calculation scripts and
scientific documentation are version-controlled.

---

### SLURM workflows

HPC submission scripts are organised by computational workflow:

| Directory | Purpose |
|---|---|
| `slurm/af3/` | AlphaFold 3 inference and structural QC |
| `slurm/xtb/` | Molecular preparation, xTB production, recovery and chemistry QC |
| `slurm/dft/` | Density-functional theory calculations |
| `slurm/sequence/` | Sequence-based modelling and evaluation |
| `slurm/structure/` | Graph construction, GNN training and evaluation |

Submission commands are executed from the repository root
unless explicitly specified otherwise.

Historical workflow paths are preserved in the Git tag
`pre-slurm-restructure-20261208`.

Historical calculation records, manifests and checksum
inventories retain their original contents.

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

The project uses several safeguards to maintain
computational and scientific reproducibility:

- Explicit data-processing pipelines.
- Fixed development-stage data splits.
- Training and validation-based model selection.
- Version-controlled model configurations.
- Saved model checkpoints and predictions.
- Frozen molecular calculation manifests.
- Explicit molecular preparation and QC procedures.
- SHA256-based geometry and output verification.
- Preserved calculation and recovery provenance.
- Reproducible SLURM workflows.
- Documented dataset exclusions and release decisions.
- Separation of model development and final evaluation.

The final model benchmark will use a shared
evaluation protocol across molecular representations.

Additional sequence-similarity or homology-aware
evaluation will investigate model generalisation.

Large molecular datasets are retained on HPC storage,
while their version-controlled manifests and checksum
inventories support traceability and integrity checks.

---

## Current Status

Last updated: 8 December 2026.

### Experimental data and sequence modelling

| Component | Status |
|---|---|
| DBAASP data acquisition and preparation | Finished |
| MIC standardisation | Finished |
| Species and Gram annotation | Finished |
| Initial exact-sequence split | Finished |
| Classical ML implementation | Finished |
| Pretrained ESM-2 benchmark implementation | Finished |
| Hybrid sequence-model implementation | Finished |
| Initial ensemble development | Finished |
| Final sequence benchmark retraining | Planned |
| Final ensemble selection | Planned |

### Structural and quantum-chemical datasets

| Component | Status |
|---|---|
| AlphaFold 3 structure prediction | Finished |
| AlphaFold 3 confidence QC | Finished |
| AlphaFold 3 geometry QC | Finished |
| Disulfide topology QC | Finished |
| AF3 screening manifest | Finished |
| Chemically explicit molecular preparation | Finished |
| xTB production and recovery | Finished |
| Global xTB chemistry QC | Finished |
| Final xTB conformer selection | Finished |
| Final xTB provenance audit | Finished |
| xTB dataset v1: 8,982 peptides | Finished |
| DFT production manifest | Finished |
| DFT S-tier initial production | Finished |
| DFT production and recovery | In progress |
| Electronic descriptor extraction and QC | Planned |
| Frontier orbital representations | Planned |
| Vibrational calculations | Planned |
| Final integrated molecular dataset | Planned |

### Structural and multimodal modelling

| Component | Status |
|---|---|
| Initial C-alpha GNN implementation | Finished |
| Initial C-alpha EGNN implementation | Finished |
| Initial backbone GNN implementation | Finished |
| Initial backbone EGNN implementation | Finished |
| Sequence-edge GNN benchmark | Planned |
| Final AF3-GNN retraining | Planned |
| xTB-GNN | Planned |
| Orbital GNN | Planned |
| Vibrational GNN | Planned |
| Multimodal fusion | Planned |
| Final homology-aware evaluation | Planned |
| AMP redesign and prioritisation | Planned |
| Molecular dynamics | Planned |
| Multi-objective Pareto optimization | Planned |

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
