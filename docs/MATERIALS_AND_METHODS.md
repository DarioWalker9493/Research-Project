# Supplementary Materials and Methods

**Project:** Species-Aware Antimicrobial Peptide Modelling  
**Document status:** Working methods manuscript  
**Last updated:** 12 October 2026

This document describes the computational procedures used for
antimicrobial peptide (AMP) activity modelling, peptide structure
prediction, chemical annotation, and structural quality assessment.

Completed procedures are distinguished from ongoing and planned
analyses. Reported sample counts refer to the indicated processing
stage and must not be interpreted as interchangeable dataset sizes.

---

## S1. Experimental data acquisition

### S1.1. Primary data source

The Database of Antimicrobial Activity and Structure of Peptides
(DBAASP) was used as the primary source of experimental antimicrobial
activity measurements and peptide-level chemical annotations.

The ingestion workflow is implemented in:

`src/data/01_ingestion/download_dbaasp.py`

Peptide records are retained locally under:

`data/raw/dbaasp/peptides/`

The records include peptide sequences, terminal modification
annotations, intrachain and interchain bonds, and experimental
activity measurements.

**Publication verification required:** Database access date,
download method, DBAASP release or API version, and the complete
number of raw peptide and activity records.

### S1.2. Activity data

Quantitative minimum inhibitory concentration (MIC) measurements
were extracted and linked to peptide sequences and bacterial
targets.

The downstream regression target of the existing sequence
benchmark is:

`log10_mic_ug_ml`

Thus, MIC is expressed on a base-10 logarithmic scale after
conversion to micrograms per millilitre.

The implementation is distributed across:

- `src/data/02_mic_parsing/`
- `src/data/03_taxonomy/`
- `src/data/04_gram/`
- `src/data/05_mic_standardization/`
- `src/data/06_species_pairs/`

**Publication verification required:** Exact handling of censored
measurements, value ranges, replicate aggregation, molecular-weight
conversion, excluded assay endpoints, and species normalization.

---

## S2. Canonical sequence modelling dataset

### S2.1. Dataset construction

The data-processing pipeline includes:

1. Extraction of experimental MIC measurements.
2. Normalization of bacterial target names.
3. Taxonomic annotation.
4. Gram classification.
5. Standardization of MIC units.
6. Construction of peptide-species observations.
7. Sequence and chemical annotation quality control.
8. Construction of the canonical modelling dataset.

The corresponding implementation is located under
`src/data/01_ingestion/` through `src/data/08_model_dataset/`.

The documented sequence modelling dataset comprises:

| Dataset characteristic | Count |
|---|---:|
| Peptide-species MIC observations | 43,504 |
| Unique canonical peptide sequences | 10,354 |
| Bacterial species | 350 |

These counts describe the sequence-modelling dataset, not the
number of independently validated three-dimensional structures.

### S2.2. Existing exact-sequence split

An existing peptide-disjoint split was used for sequence-model
development:

| Partition | Unique peptide sequences |
|---|---:|
| Training | 8,283 |
| Validation | 1,035 |
| Test | 1,036 |
| Total | 10,354 |

Split generation is implemented in:

`src/data/08_model_dataset/create_sequence_split.py`

Identical peptide sequences were assigned to the same partition.

This split does not necessarily prevent homology-related leakage
between distinct but highly similar peptide sequences.

A final homology-aware evaluation protocol will be established
separately. Existing development and test results must be
distinguished from evaluation on a new, independently locked
homology holdout.

---

## S3. Peptide chemical annotation

### S3.1. Terminal modifications

Chemical metadata were extracted from the original DBAASP
peptide records.

Relevant fields include:

- `nTerminus`
- `cTerminus`
- `intrachainBonds`
- `interchainBonds`
- `coordinationBonds`

The corresponding canonical-feature extraction is implemented in:

`src/data/08_model_dataset/build_canonical_feature_dataset.py`

Terminal modifications were classified using DBAASP annotation
codes. C-terminal amidation was specifically identified using
the annotation `AMD`.

The presence of an annotation must not be equated with an
explicitly atom-resolved structural representation.

### S3.2. Intramolecular covalent bonds

Disulfide bonds were identified using the DBAASP intrachain-bond
annotation:

`type.name == "DSB"`

The corresponding record includes residue endpoints
`position1` and `position2`, as well as a bond type,
cyclization type and optional annotation note.

Residue endpoints are 1-based in the inspected DBAASP examples.

Other intramolecular chemistries include N-to-C-terminal
cyclization, lactam bridges, lanthionine and methyl-lanthionine
linkages.

---

## S4. AlphaFold 3 structure-cohort definition

### S4.1. Initial structural manifest

The structural manifest contains 10,354 peptide entries.

A total of 249 peptides were initially assigned to a
special-review category because their chemical structures
required additional modelling considerations, including
complex cyclizations or coordination bonds.

The remaining 10,105 peptides were processed through the
AlphaFold 3 structure-prediction workflow.

| AlphaFold 3 group | Peptides |
|---|---:|
| Simple backbone, unmodified | 3,692 |
| Simple backbone, terminally modified | 4,931 |
| Disulfide-containing | 1,482 |
| Total processed | 10,105 |
| Special review, not included | 249 |

### S4.2. Treatment of terminal modifications

For the 4,931 peptides assigned to the terminally modified
backbone group, AlphaFold 3 predictions represented an
approximation of the amino-acid backbone.

Terminal chemical modifications were not explicitly represented
as the corresponding complete atomic groups in this branch.

These predictions can therefore provide structural information
about peptide conformation, but they are not chemically complete
representations of the experimentally tested molecules.

Terminal modification annotations will initially be provided
as additional model features in the AF3-based graph models.

Subsequent chemically explicit molecular graph construction
will be addressed separately.

### S4.3. Structure-prediction workflows

The 8,623 peptides in the unmodified and terminally modified
backbone groups were processed in the MSA-free workflow.

The 1,482 peptides in the disulfide-containing group were
processed through the full-MSA workflow and targeted recovery
procedures.

Prediction outputs from UBELIX and IBU were reconciled,
and peptide identifiers were checked for completeness and
duplication.

The full-MSA group included 349 structure predictions
transferred from IBU that were not already represented
among the UBELIX outputs.

Two targeted predictions were recovered using inputs with
template searching disabled after the original template-search
procedure failed.

No additional AlphaFold 3 inference was required following
the final inventory and recovery checks.

Relevant scripts are located under:

`src/structure/`

Relevant job configurations are located under:

`slurm/submit_alphafold3_*.sh`

**Publication verification required:** AlphaFold 3 software
revision, model parameters, inference seeds, selected sample,
template/database versions and exact MSA configuration.

---

## S5. AlphaFold 3 quality control

### S5.1. Output completeness and confidence

The predicted structure files and associated confidence
reports were assessed for completeness and consistency.

The confidence assessment is implemented in:

`src/structure/check_af3_quality.py`

All 10,105 processed peptide predictions passed the implemented
confidence-file quality-control procedure.

This result represents successful completion of the specified
technical screening procedure. It does not establish
experimental accuracy of the predicted structures.

The corresponding report is:

`artifacts/alphafold3/af3_quality_report.csv`

### S5.2. Sequence and geometric integrity

Coordinate-based validation was implemented in:

`src/structure/check_af3_geometry.py`

The following checks were performed:

- Consistency between expected and modelled sequences.
- Number of modelled polymer chains.
- Presence of backbone N, CA and C atoms.
- Distances between consecutive CA atoms.
- Distances between consecutive peptide-bond C and N atoms.
- Availability of cysteine SG atoms.
- Geometrically close cysteine SG pairs.

For consecutive residues, the screening intervals were:

| Measurement | Screening interval |
|---|---|
| CA-CA distance | 2.6–4.5 Å |
| Peptide C-N distance | 1.1–1.6 Å |
| Candidate S-S distance | 1.7–2.5 Å |

These are operational quality-control thresholds rather than
claims of precise equilibrium bond lengths.

The completed geometry assessment yielded:

| Status | Peptides |
|---|---:|
| PASS | 9,690 |
| REVIEW | 415 |
| Total | 10,105 |

The issue categories comprised:

| Issue | Peptides |
|---|---:|
| Unexpected close SG pair | 196 |
| Disulfide candidate-count mismatch | 195 |
| Peptide C-N distance outlier | 24 |
| Consecutive CA distance outlier | 21 |

These issue counts are not additive because different
screening flags may affect the same peptide.

Of the 24 C-N outlier peptides, 23 were dipeptides.
The remaining peptide had eight residues and a maximum
C-N distance of approximately 1.603 Å.

An isolated small threshold exceedance should not be
interpreted in the same way as a severely disrupted
peptide backbone.

---

## S6. Disulfide topology assessment

### S6.1. Reference annotations

Disulfide topology was assessed using the original DBAASP
intrachain bond entries.

For each `DSB` record, the annotated residue endpoints were
compared with the cysteine positions in the peptide sequence.

The corresponding script is:

`src/structure/check_af3_disulfides.py`

### S6.2. Structural comparison

Sulfur coordinates were extracted from the predicted
AlphaFold 3 mmCIF structures.

For annotated cysteine pairs, the SG-SG distance was
calculated and compared with the 1.7–2.5 Å screening interval.

Additional candidate disulfide contacts were identified
using a greedy non-overlapping matching procedure among
geometrically close SG pairs.

This matching method is a heuristic. It does not determine
experimental bond topology and should not be interpreted
as an independent chemical bond-order assignment.

### S6.3. Annotation uncertainty

Some original DBAASP records provide undefined or invalid
disulfide positions, including records with endpoints 0,0.

Across the 1,482 disulfide-containing peptides, a total of
47 annotated bond entries contained undefined or invalid
endpoints.

These comprised 36 undefined and 11 invalid entries in
the final bond-level assessment.

The missing endpoint information affected 21 peptides
at the peptide-level topology classification.

### S6.4. Topology results

| Topology status | Peptides |
|---|---:|
| DISTANCE_MATCH | 1,235 |
| REVIEW | 226 |
| UNRESOLVED_ANNOTATION | 21 |
| Total | 1,482 |

Across 2,429 annotated DSB bond records:

| Bond status | Records |
|---|---:|
| CLOSE | 2,125 |
| DISTANT | 257 |
| UNDEFINED | 36 |
| INVALID | 11 |

The `DISTANCE_MATCH` classification indicates agreement
between the available DBAASP annotations and the geometric
screening procedure, not experimental structure validation.

### S6.5. Additional covalent chemistry

Original DBAASP records identified 76 disulfide-containing
peptides with at least one additional non-disulfide
intramolecular covalent linkage.

The additional bond annotations included N-C-terminal
cyclization, lactam, lanthionine and methyl-lanthionine
linkages.

These 76 peptides were excluded from the primary
chemically restricted structure-modelling cohort,
because their additional covalent linkages were not
explicitly represented in the corresponding structure model.

They remain available in the source dataset and
structural quality-control reports.

Following this exclusion, 1,406 disulfide-containing
peptides remained within the chemical scope.

Their topology classifications were:

| Topology status | Peptides |
|---|---:|
| DISTANCE_MATCH | 1,173 |
| REVIEW | 212 |
| UNRESOLVED_ANNOTATION | 21 |

---

## S7. Final structure-screening dataset

### S7.1. Cohort selection

The structure-modelling cohort was defined in two stages:
chemical scope selection followed by structural quality
screening.

| Selection stage | Peptides remaining |
|---|---:|
| Original structure manifest | 10,354 |
| After excluding 249 special-review peptides | 10,105 |
| After excluding 76 additional mixed-chemistry peptides | 10,029 |
| After geometry and topology screening | 9,576 |

The 10,029-peptide chemical cohort comprises 3,692
unmodified-backbone peptides, 4,931 terminally modified
backbone approximations, and 1,406 disulfide peptides
without additional non-disulfide intrachain chemistry.

### S7.2. Final screening classifications

| Screening status | Peptides |
|---|---:|
| SCREEN_PASS | 9,576 |
| REVIEW | 453 |
| OUT_OF_SCOPE | 325 |
| Total | 10,354 |

The SCREEN_PASS cohort comprises:

| AlphaFold 3 group | Peptides |
|---|---:|
| Simple backbone, unmodified | 3,600 |
| Simple backbone, terminally modified | 4,803 |
| Disulfide-containing | 1,173 |
| Total | 9,576 |

The 453 REVIEW entries represent peptides within the
chemical scope that did not meet all structural
screening requirements.

For disulfide-containing peptides, both geometry and
annotated topology screening were required.

SCREEN_PASS is therefore a preliminary computational
quality indicator, not proof that the biological
conformation is experimentally correct.

### S7.3. Dataset preservation

Peptides excluded from the structure-specific screening
dataset were not automatically removed from the
experimental MIC dataset.

The chemical-scope and structure-screening filters are
specific to the structure-based modelling workflow.

The definitive number of usable peptide-species MIC
observations for the GNN will be determined after
joining the screened structural manifest to the
experimental modelling dataset.

The principal output is:

`artifacts/alphafold3/af3_final_qc_manifest.csv`

The summary is:

`artifacts/alphafold3/af3_final_qc_summary.txt`

---

## S8. Existing sequence-based prediction benchmark

Sequence-based regression models include classical
descriptors, k-mer representations, Random Forest,
XGBoost, Ridge regression, frozen and fine-tuned
ESM-2 representations, MLPs and hybrid ensembles.

Three target-context configurations have been considered:

- Peptide-only.
- Peptide and Gram classification.
- Peptide and bacterial species.

The primary evaluation measures include MAE, RMSE,
R-squared and Spearman correlation.

The established prediction target is
log10(MIC in micrograms per millilitre).

Implementation details are maintained under:

`src/models/`

Evaluation workflows are maintained under:

`src/evaluation/`

**Publication verification required:** Training seeds,
feature transformations, tuning schedules, selected
model configurations and final benchmark metrics.

---

## S9. Planned graph and quantum-chemical modelling

The following procedures are planned or in progress
and should not yet be described as completed analyses.

### S9.1. AlphaFold 3 graph neural networks

Initial development will use residue-level graphs with
amino-acid features, three-dimensional coordinates,
spatial distance information and available peptide
modification metadata.

Target-species context will be represented separately.

### S9.2. Chemically explicit molecular graphs

RDKit-based preparation will be investigated to encode
atom-level connectivity, terminal modifications and
appropriate chemical properties.

A chemically explicit representation requires validation
of bond orders, protonation, covalent topology and
stereochemistry.

### S9.3. xTB-based models

xTB-optimized geometries and available electronic
descriptors will be evaluated separately from
AlphaFold 3-derived structural representations.

Successful computational termination alone will not
be treated as sufficient chemical quality validation.

### S9.4. DFT and orbital representations

Planned analyses include electronic structure features
and orbital-derived representations, subject to
calculation success and appropriate feature extraction.

### S9.5. Vibrational representations

Planned vibrational features include normal-mode
frequencies and, where available, mode-resolved
atomic displacement information.

### S9.6. Comparative evaluation

All model classes will ultimately be compared under
a common, homology-aware evaluation protocol.

Where computational coverage differs between models,
paired comparisons will use the same peptide and
peptide-species observation subsets.

The final homology-aware test partition will be fixed
before the definitive comparative evaluation.

---

## S10. Reproducibility and provenance

### S10.1. Source code

The version-controlled repository contains the data
processing, sequence modelling, AlphaFold 3 preparation,
structural quality-control and quantum-chemical
workflow scripts.

### S10.2. Computational resources

Structure prediction and downstream calculations
have been carried out on university HPC facilities,
including UBELIX and IBU.

Specific CPU/GPU allocations, walltimes, software
versions and job configurations must be extracted
from the corresponding SLURM scripts and run logs
before publication.

### S10.3. Environment

The project specifies Python >=3.11.9,<3.12.
Dependency definitions and resolved packages are
maintained in `pyproject.toml` and `uv.lock`.

### S10.4. Data availability

Large raw datasets, molecular structure files,
trained model weights and generated artefacts are
stored outside Git tracking.

Before publication, the reproducibility package
will require documented data provenance, stable
access or archival locations, and appropriate
checksums for released datasets.

---

## Outstanding methodological verification

The following items require verification against
the original executable scripts and experimental logs:

- DBAASP retrieval date and complete raw record counts.
- Exact MIC parsing, censoring and replicate handling.
- Molecular-weight conversion and target normalization.
- Sequence splitting parameters and grouping logic.
- AlphaFold 3 software, database and inference settings.
- Structural prediction sample-selection procedure.
- QC code version and relevant run identifiers.
- xTB/DFT preparation chemistry and computational settings.
- GNN architecture, graph features and training details.
- Final homology-clustering method and evaluation results.

No unverified settings should be presented as completed
experimental procedures in the final manuscript.
