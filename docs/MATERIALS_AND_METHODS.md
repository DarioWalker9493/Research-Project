# Supplementary Materials and Methods
## Species-Aware Antimicrobial Peptide Modelling

**Document version:** 0.2 — 12 October 2026  
**Scope:** Retrospective record of implemented methods and results, with ongoing work clearly marked.  
**Primary analysis:** Species-aware regression of antimicrobial minimum inhibitory concentrations (MICs).  
**Status labels:** **Completed** = processing or analysis finished; **In progress** = jobs or method development underway; **Planned** = not yet implemented/validated; **Verification pending** = a specific value requires confirmation from executable code, raw output or Slurm accounting.

> **Reporting principle.** Cohort sizes refer to different levels (peptide records, unique sequences, peptide–species measurements and predicted structures) and are never interchangeable. Technical screening is not experimental structure validation. Calculations that exited successfully are not automatically considered chemically successful. Items labelled *verification pending* must be resolved before journal submission.

---

# S1. Computational materials and research infrastructure

## S1.1. Computing facilities

Calculations were distributed across two university high-performance computing (HPC) environments, **UBELIX (University of Bern, Switzerland)** and the **IBU computing cluster**. Workloads were orchestrated with the Slurm scheduler. They encompassed DBAASP data processing, classical machine learning, ESM-2 inference/fine-tuning, AlphaFold 3 (AF3) structure prediction and recovery, structural quality control, and quantum-chemical preparation and calculations.

The project's source code resides in a Git repository. Representative cluster working directories were `/storage/homefs/dw18d007/Research-Project` (UBELIX) and `/data/users/dwalker/Research-Project` (IBU). These are operational paths, not required locations for reproduction.

| Facility | Hardware and software evidence | Confirmed application |
|---|---|---|
| **UBELIX** | An allocated GPU compute node `gnode25` was inspected using `nvidia-smi` and reported **NVIDIA H100 NVL**, **95,830 MiB** device memory, driver **590.48.01**, and reported maximum supported CUDA version **13.1**. | GPU environment available to the AF3/structural pipeline; AF3 production and targeted recovery on UBELIX. The observed device is documented; exact GPU allocations **for every individual AF3 job** still require Slurm-log verification. |
| **IBU** | The original `SETUP.md` documents a tested **NVIDIA GeForce RTX 2080 Ti**, approximately **10.75 GiB** available GPU memory, **PyTorch 2.6.0+cu124**, and **CUDA runtime 12.4** for the earlier ML environment. | Sequence modelling / ESM-2 experiments, an additional AF3 full-MSA production branch, and CPU-based quantum-chemical workloads. The actual GPU model allocated to each IBU AF3 job is **not established** by the available hardware record and must not be inferred solely from the setup file. |

The CUDA version shown by `nvidia-smi` is a driver-supported compatibility version and should **not** be reported as the installed CUDA toolkit, JAX or PyTorch runtime version without independent verification.

The documented Slurm environment on UBELIX included the `job_gratis` QoS, CPU partition `epyc2`, and GPU-capable compute nodes. The final geometry and disulfide QC jobs used **one CPU and 4 GiB requested memory** per job on `epyc2`. The geometry QC completed approximately **63 seconds** of processing, and the disulfide topology QC approximately **20 seconds**, for their respective 10,105- and 1,482-peptide datasets. Walltimes are workflow observations rather than universal performance benchmarks.

The IBU quantum-chemical production array `19516671` was submitted on the **`pibu_el8`** partition under the `xtb_orca` job name, with **eight allocated CPUs per array task**. At the last recorded snapshot, work was ongoing; several array elements had completed, some had timed out and one had been terminated due to an out-of-memory condition. No aggregate xTB/ORCA success rate has yet been certified using chemical output-level QC. The array's concurrency was controlled by a Slurm task limit.

**Verification pending for the journal record:** CPU processor models and memory per relevant node; operating system distribution; hardware allocations of the production AF3 and ESM training jobs; exact accelerator counts, GPU interconnect and walltime per production stage; complete software module and compiler environment.

## S1.2. Python and project environment

The project declares **Python `>=3.11.9,<3.12`** in `pyproject.toml`; the original IBU `SETUP.md` reports **Python 3.11.9** in the tested environment. Dependencies are managed through **uv** (`pyproject.toml` and the resolved `uv.lock`), together with separately activated Conda environments on the two HPC systems.

The available `pyproject.toml` specification is:

| Dependency | Declared version constraint |
|---|---|
| Python | `>=3.11.9,<3.12` |
| `torch` | `==2.6.0` |
| `pandas` | `>=3.0.5` |
| `scikit-learn` | `>=1.9.1` |
| `scipy` | `>=1.17.1` |
| `xgboost` | `>=3.2.0` |
| `transformers` | `>=5.17.0` |
| `joblib` | `>=1.6.0` |
| `requests` | `>=2.34.2` |

For Linux, the project specifies a PyTorch wheel index at `https://download.pytorch.org/whl/cu124`. **Lower-bound version specifications are not evidence of the exact versions actually used**; reproducible version reporting requires the resolved lockfile and the environment of each executed job. The historical IBU setup separately recorded PyTorch `2.6.0+cu124`.

The AF3 structural QC scripts import `Bio.PDB.MMCIF2Dict` from **Biopython**. The provided project dependency list does not explicitly include Biopython; therefore its exact installed version and explicit dependency registration must be checked. Likewise, AF3/JAX, RDKit, xTB, ORCA, and any later graph-learning packages must be listed with the versions used in their respective environments, not assumed to be included in the core Python environment.

The project documents `uv sync` and `uv run --frozen python <script.py>` as supported reproducible execution routes. Certain Slurm scripts instead invoke the dedicated Conda Python executable directly. The paper's reproducibility record will identify the **actual** execution route for each analysis.

## S1.3. Provenance and storage

Git tracks source code, Slurm submission scripts, configuration, README/SETUP documentation and dependency lockfiles. Raw DBAASP files, processed training data, AF3 structures, electronic-structure outputs, embeddings, checkpoints, and most generated reports are intentionally excluded by `.gitignore`. These items are retained on research storage; they are **not reproduced merely by cloning the repository**. The project will archive a release-specific processing manifest, data checksums, software snapshots and applicable run identifiers when a dataset and manuscript version are frozen.

---

# S2. Experimental AMP data collection and data processing

## S2.1. Primary source and scope

**DBAASP (Database of Antimicrobial Activity and Structure of Peptides)** is the principal experimental source. Original peptide JSON records are stored at `data/raw/dbaasp/peptides/`, preserving fields such as `sequence`, `nTerminus`, `cTerminus`, `intrachainBonds`, `interchainBonds` and `coordinationBonds`. The acquisition code is `src/data/01_ingestion/download_dbaasp.py`.

Records describing antibacterial activity were processed to extract **minimum inhibitory concentration (MIC)** measurements and associated bacterial targets. Each measurement was linked, where possible, to peptide identity, sequence, species/taxonomy, Gram classification, physicochemical/chemical annotations, and experimental metadata.

**Verification pending:** DBAASP access dates, retrieval method/API version, raw record and activity counts, assay types and exact eligibility rules. These must be transcribed from the ingestion and parsing scripts or acquisition logs—not inferred from the number of unique modelled peptides.

## S2.2. Ordered processing pipeline

The executable data-processing stages are organized as follows.

| Stage | Code | Function |
|---|---|---|
| 01 | `src/data/01_ingestion/` | Retrieve and inspect DBAASP records. |
| 02 | `src/data/02_mic_parsing/` | Identify MIC endpoints and parse measurements and bacterial target names. |
| 03 | `src/data/03_taxonomy/` | Resolve bacterial taxonomy and mapping. |
| 04 | `src/data/04_gram/` | Assign Gram annotations, with separate inspections of edge cases. |
| 05 | `src/data/05_mic_standardization/` | Standardize MIC units and inspect conversions, anomalies and replicates. |
| 06 | `src/data/06_species_pairs/` | Construct peptide–species observations. |
| 07 | `src/data/07_sequence_qc/` | Assess encoding, sequence duplicates and chemical modification annotations. |
| 08 | `src/data/08_model_dataset/` | Construct canonical features, peptide grouping identifiers and sequence split assignments. |

The current existing sequence-modelling benchmark contains **43,504 peptide–species MIC observations**, **10,354 unique canonical peptide sequences**, and **350 bacterial species**. These are post-processing dataset counts.

The prediction target used in the benchmark is **`log10_mic_ug_ml`**, defined as

\[
y = \log_{10}\left(\frac{\mathrm{MIC}}{1\ \mu\mathrm{g}\,\mathrm{mL}^{-1}}\right).
\]

An error of 1.0 on this scale corresponds to a tenfold MIC ratio. The use of logarithmic units should be retained consistently when comparing sequence, structure and quantum-chemical models.

**Verification pending:** Exact inclusion and treatment of censored values (`>`, `<`), measurement ranges, mean±uncertainty entries, missing values, replicate aggregation and units; the molecular-mass convention for conversion from µM to µg/mL; handling of noncanonical amino acids; species names/strain-to-species aggregation; and duplicate/conflicting labels. The current draft does **not** assert a particular rule until confirmed in source code.

## S2.3. Sequence-based modelling split

The established development benchmark uses a fixed, **exact-sequence-disjoint** split, created by `src/data/08_model_dataset/create_sequence_split.py`:

| Partition | Unique sequences |
|---|---:|
| Training | 8,283 |
| Validation | 1,035 |
| Held-out test | 1,036 |
| **Total** | **10,354** |

The same canonical sequence is not intended to appear in multiple partitions, even when measured against multiple species. Exact identity separation alone does **not** guarantee independence between homologous or highly similar peptide families.

Existing ensemble selection was performed on validation data. The exact-sequence benchmark and its historical test analysis are considered **existing evaluations**, not the final new homology-aware generalization assessment. Hyperparameters, preprocessing fits and choice of ensemble are to be separated from the final locked holdout in future experiments.

**Verification pending:** Split random seed, grouping key(s), allocation algorithm and exact stored CSV column names.

---

# S3. Peptide chemical annotation and structural scope

## S3.1. Chemical features

Chemical annotations were obtained directly from the peptide JSON records using `src/data/08_model_dataset/build_canonical_feature_dataset.py`.

An N-terminal or C-terminal modification was recorded when `nTerminus` or `cTerminus`, respectively, carried a DBAASP annotation. **C-terminal amidation** was recognized by `cTerminus.name == "AMD"`. Intrachain bonds were counted by `type.name`; **`DSB`** was used to identify annotated disulfide bridges. Non-DSB links were retained as separate chemical complexity indicators.

The source records for DSB entries may contain 1-based endpoints `position1` and `position2`, an annotated `cycleType` and an optional `note` indicating how the connectivity was assigned. Some entries are marked as inferred *by similarity*, and some lack valid residue endpoints. Such annotations cannot be treated as uniformly experimentally resolved connectivity.

## S3.2. Initial structural manifest and chemical exclusions

The structural manifest `data/processed/af3_structure_manifest.csv` contains **10,354** canonical peptide entries. Four groups were identified:

| Initial structural classification | Peptides | AF3 strategy |
|---|---:|---|
| Simple, unmodified backbone | 3,692 | MSA-free |
| Simple, terminally modified backbone | 4,931 | MSA-free backbone approximation |
| Disulfide-containing | 1,482 | Full-MSA |
| Special-review chemistry | 249 | Excluded from initial main AF3 inference |

The **249 special-review peptides** involve chemical complexities not handled by the simple-backbone/disulfide workflow, including certain cyclic, nonstandard covalent, and coordination-bond cases. They remain in source datasets.

Inspection of original DBAASP intrachain annotations subsequently identified **76 of the 1,482 full-MSA/disulfide peptides** with **additional non-DSB intramolecular linkages**. Across those 76 peptides, the audit found 54 N–C cyclization (`AMD`/`NCB`) entries, 7 lactam (`AMD`/`LAC`) entries, 2 lanthionine (`TIE`/`LAN`) entries and 29 methyl-lanthionine (`TIE`/`MeLAN`) entries. **These counts are of link records**, not disjoint peptide counts.

Those 76 mixed-chemistry peptides were excluded from the chemically restricted **main structure-modelling cohort**, since their additional covalent links were not represented explicitly in the AF3 backbone model. The resulting main chemical cohort contains **10,029** entries (3,692 unmodified, 4,931 terminally modified, 1,406 disulfide-only). These exclusions are specific to the structural modelling branch, **not automatic removal of experimentally measured MICs** from sequence-only models.

## S3.3. Interpretation of terminally modified peptides

The 4,931 terminally modified sequences were modelled using their canonical amino-acid backbones for AF3. In this cohort, experimentally present terminal groups were **not represented atom-for-atom** in the resulting structures; consequently, any atomic charge, mass or chemical-bond inference from those AF3-only coordinates must be treated as an approximation.

The first residue-level AF3-GNN will encode terminal annotations as supplementary attributes. A later chemically explicit RDKit-based atomic graph will be developed to represent available terminal groups with correct covalent connectivity, protonation and stereochemistry. xTB geometry optimization does not itself create missing chemical groups from an incomplete input.

---

# S4. AlphaFold 3 structure generation

## S4.1. Inference strategy

AF3 structures were generated separately for the **8,623 simple-backbone peptides** and the **1,482 disulfide-containing peptides**. The simple-backbone branch used **MSA-free** input preparation. The disulfide-containing branch used the **full-MSA workflow**, including the standard sequence, alignment and template-related procedures when available.

Batch input preparation is implemented in:

- `src/structure/prepare_af3_msa_free_batches.py`
- `src/structure/prepare_af3_full_msa_batches.py`

The associated Slurm scripts, including initial jobs, reverse IBU batches and targeted retries, are stored under `slurm/submit_alphafold3_*.sh`. Outputs were retained as AF3 mmCIF structures and associated confidence/summary JSON files.

**Verification pending:** AF3 version/source revision, model parameters version, inference seed(s), number of model samples, selected sample/ranking strategy, input-template/database releases, MSA-generation software/configuration and whether all batches used identical precision/attention settings. The available implementation history includes an AF3 inference invocation with `--norun_data_pipeline --run_inference` for inputs prepared ahead of inference; the exact batch-by-batch command must be checked in the actual Slurm files.

## S4.2. Cluster reconciliation and recovery

The final structure-output inventory was reconciled across the two computing systems.

| Output category | Complete unique prediction entries |
|---|---:|
| MSA-free backbone predictions | 8,623 |
| Full-MSA standard UBELIX outputs | 1,096 |
| Full-MSA targeted UBELIX retries | 35 |
| UBELIX no-template recovery | 2 |
| Additional non-overlapping IBU full-MSA predictions | 349 |
| **Total unique entries** | **10,105** |

The IBU full-MSA production branch produced **359** complete predictions, **10** of which overlapped with the **1,133** unique full-MSA predictions already available on UBELIX. The remaining **349** non-overlapping outputs were reconciled and transferred, yielding exactly **1,482** unique full-MSA peptide identifiers matching the 1,482 manifest entries. No additional inference was needed following final ID and structure/summary-file completeness validation.

Two previously failed full-MSA cases, `DBAASPS_16889` and `DBAASPS_22130`, encountered a template-search `StopIteration` condition and were recovered through targeted inputs with explicit `templates: []`, while MSA processing remained available. Their completed structures and confidence metadata were included in the final structural inventory.

---

# S5. Structural quality control

## S5.1. Completeness and confidence reports

`src/structure/check_af3_outputs.py` constructed a structural inventory. The confidence QC script `src/structure/check_af3_quality.py` examined the presence and consistency of prediction files and confidence metadata. Quantities available for peptide-level inspection included atom-weighted pLDDT summaries, predicted aligned error, pTM, ranking scores, and related AF3 confidence indicators.

**All 10,105 AF3 predictions passed the implemented confidence-output technical screen.** This does not mean every local conformation is highly confident or experimentally accurate. In particular, global structure confidence metrics such as pTM require caution for very short peptides, and low/rounded ranking scores were not treated as evidence of failed coordinates without corroboration.

The report is `artifacts/alphafold3/af3_quality_report.csv`.

## S5.2. Backbone and sequence integrity

The full structural geometry QC was performed by `src/structure/check_af3_geometry.py`, using coordinate extraction from mmCIF with Biopython. It assessed residue sequence correspondence, chain count, completeness of N/CA/C atoms, adjacent Cα distances, adjacent peptide C–N distances, and cysteine SG availability/contacts.

Operational screening thresholds were:

| Geometry item | Pass-range heuristic |
|---|---|
| Consecutive Cα–Cα | 2.6–4.5 Å |
| Consecutive backbone C–N | 1.1–1.6 Å |
| Candidate cysteine SG–SG | 1.7–2.5 Å |

These are deliberately tolerant quality-control intervals, **not fitted equilibrium bond parameters**. A peptide with any flagged criterion was designated `REVIEW` rather than automatically discarded from its experimental activity dataset.

Final geometry results for all **10,105** AF3 predictions:

| Geometry QC status | Peptides |
|---|---:|
| PASS | 9,690 |
| REVIEW | 415 |
| ERROR | 0 |

Issue categories (overlapping):

| Flag | Affected peptides |
|---|---:|
| `unexpected_close_sg_pair` | 196 |
| `ss_candidate_count_mismatch` | 195 |
| `cn_link_outlier` | 24 |
| `ca_link_outlier` | 21 |

All 24 flagged C–N cases belonged to the terminally modified backbone category. **Twenty-three were dipeptides** and one was an eight-residue peptide with an observed maximum peptide C–N separation of **1.603 Å**, marginally above the operational upper threshold. The dipeptide findings included very large separations and were retained as explicit structural quality flags. A marginal threshold exceedance was not interpreted equivalently to a severely disrupted peptide chain.

The report is `artifacts/alphafold3/af3_geometry_report.csv`.

## S5.3. Annotated disulfide topology

`src/structure/check_af3_disulfides.py` compared each original DBAASP `DSB` pair with its modelled sulfur positions. Annotated bond endpoints were parsed as 1-based sequence positions, checked against the peptide sequence for cysteine identity and, when valid, matched to SG atom coordinates in the first structural model.

A pair was `CLOSE` for an SG–SG distance of **1.7–2.5 Å**, otherwise `DISTANT` when both atoms were present. Invalid or missing annotated positions were separately reported as `INVALID` or `UNDEFINED`. Additional close sulfur pairs were assigned using a **greedy, non-overlapping geometric matching heuristic**. A peptide was labelled `DISTANCE_MATCH` when the usable annotated pairs matched that geometric screening, `REVIEW` when discrepancies were detected, or `UNRESOLVED_ANNOTATION` when necessary residue endpoints could not be resolved.

Importantly, a short SG–SG distance **does not independently prove an S–S covalent bond**, and a geometry match to a *by similarity* annotation is not experimental verification. The greedy matching heuristic may not uniquely determine connectivity in densely packed multi-cysteine structures.

Across **1,482** disulfide-containing peptide structures:

| Topology category | Peptides |
|---|---:|
| `DISTANCE_MATCH` | 1,235 |
| `REVIEW` | 226 |
| `UNRESOLVED_ANNOTATION` | 21 |

Across **2,429** annotated DSB records:

| Bond-level category | Bonds |
|---|---:|
| `CLOSE` | 2,125 |
| `DISTANT` | 257 |
| `UNDEFINED` | 36 |
| `INVALID` | 11 |

The total of **47 undefined/invalid bond endpoints** is a bond-record count; the unresolved annotation affected **21 peptides**.

Excluding the 76 mixed-chemistry peptides leaves **1,406 disulfide-only** peptides, including **1,173 `DISTANCE_MATCH`**, **212 `REVIEW`**, and **21 `UNRESOLVED_ANNOTATION`** classifications.

Per-peptide and per-bond reports are located at `artifacts/alphafold3/af3_disulfide_topology_report.csv` and `artifacts/alphafold3/af3_disulfide_bonds.csv`.

---

# S6. Final AF3-based modelling cohort

`src/structure/build_af3_final_qc_manifest.py` integrates the structural manifest with AF3 confidence, geometry and disulfide topology reports. It preserves all **10,354** original structural-manifest records, adding scope and screening fields rather than deleting peptide measurements.

| Selection or classification | Unique peptides |
|---|---:|
| Initial structural manifest | 10,354 |
| Special-review chemistry, outside original AF3 scope | 249 |
| AF3 structures completed | 10,105 |
| Additional mixed-intrachain chemistry excluded from main structural scope | 76 |
| **Chemically restricted main structural cohort** | **10,029** |
| Geometry `PASS` within main cohort | 9,626 |
| **Combined `SCREEN_PASS`** | **9,576** |
| `REVIEW` within main scope | 453 |
| `OUT_OF_SCOPE` (249 + 76) | 325 |

The final `SCREEN_PASS` subset was partitioned by structure class as:

| Modelling representation | `SCREEN_PASS` peptides |
|---|---:|
| Unmodified backbone | 3,600 |
| Terminally modified backbone approximation | 4,803 |
| Disulfide-only | 1,173 |
| **Total** | **9,576** |

For disulfide-only peptides, the combined criterion required passing both structural geometry and the reported disulfide topology distance match. For the other two classes, the geometry and technical confidence criteria applied. Terminally modified members remain backbone approximations and should be evaluated separately or flagged explicitly in feature engineering.

This **9,576 count is a structural screening count**, not a number of available peptide–species MIC observations and not an assertion that 9,576 graph samples already passed a graph-construction QC. The eventual training dataset requires an explicit join to label data and downstream graph validation.

Final reports: `artifacts/alphafold3/af3_final_qc_manifest.csv` and `artifacts/alphafold3/af3_final_qc_summary.txt`.

---

# S7. Implemented sequence benchmarks and evaluation

The pre-existing sequence benchmark includes a mean predictor, linear Ridge regression, Random Forest, XGBoost, k-mer TF–IDF/Ridge models, frozen and end-to-end fine-tuned ESM-2 representations, and hybrid ESM/k-mer variants trained using Ridge, Random Forest, XGBoost and MLP architectures.

Models evaluated three levels of biological context: **peptide-only (`none`)**, **peptide + Gram category (`gram`)**, and **peptide + bacterial species (`species`)**. Peptide chemistry and modification-derived features were retained where supported by the corresponding model.

Evaluation metrics include **MAE**, **RMSE**, **R²** and **Spearman rank correlation**, reported against `log10_mic_ug_ml` unless explicitly stated otherwise. Ensemble selection relied on validation predictions, with model-selection configurations stored under `configs/model_selection/`.

The established equal-weight species-aware ensemble `E043` combines four models: Random Forest, frozen ESM MLP, frozen ESM + k-mer MLP, and fine-tuned ESM + k-mer MLP. The existing README reports **validation MAE 0.3799, RMSE 0.5032, R² 0.4676 and Spearman 0.6571**. A Ridge-stacking comparison using grouped validation meta-features reports **MAE 0.3772, RMSE 0.5015, R² 0.4713 and Spearman 0.6584**. These are historical validation results—not yet metrics on a finalized homology-separated test set.

**Verification pending for full journal methods:** Descriptor definitions, model-specific hyperparameters, ESM-2 checkpoint IDs and versions, pooling/normalization, optimizer/scheduler configurations, training epochs and early stopping, random seeds, confidence intervals and the precise stacking cross-validation protocol. These must be reproduced from the relevant `src/models/`, `src/features/`, `src/evaluation/` and `configs/` files.

---

# S8. Quantum-chemical molecular preparation and calculations

## S8.1. Code organization and computational status

The quantum chemistry workflow has both benchmarking and production code:

- `src/qm/xTB_DFT_test/` — initial feasibility tests, example peptides and diagnostic scripts.
- `src/qm/xTB_DFT_production/scripts/` — manifest construction, chemically explicit preparation and result extraction.
- `src/qm/xTB_DFT_production/manifests/` — exact-backbone and terminal-modification cohort inventories and DFT tier assignments.
- `slurm/qm_*` and `slurm/xtb_*` — submission, array and recovery scripts.

Production preparation scripts include `prepare_one_peptide.py`, `prepare_one_terminal_amd.py`, `prepare_one_terminal_act_amd.py` and `prepare_one_terminal_n_acyl.py`. Distinct peptide categories were created to reflect different terminal modification patterns rather than assuming a single universal terminus representation.

The active IBU `xtb_orca` array demonstrates that quantum-chemical calculations are **in progress**. Task-level Slurm completion alone is insufficient to establish valid convergence, correct protonation, bond connectivity, absence of structural fragmentation or availability of post-processing descriptors. Timeout and out-of-memory cases will require a targeted failure classification and recovery procedure.

## S8.2. xTB and ORCA-derived quantities

A planned/ongoing semiempirical workflow optimizes starting structures and supports extraction of quantities such as atomic coordinates, partial charges, bond-order descriptors, molecular dipoles and, where available, other electronic properties.

**The exact Hamiltonian (e.g. whether GFN2-xTB was used), solvent model, charge, spin multiplicity, optimization criteria, starting geometry generation, temperature settings, convergence thresholds and software versions are not certified from the available provenance.** They must be established from the actual ORCA/xTB inputs and outputs before a definitive scientific methods claim.

`src/qm/xTB_DFT_production/scripts/collect_xtb_results.py` and `extract_xtb_atomic_features.py` provide collection and feature-extraction utilities. The validity of an atomic GNN requires the chemically correct atom/bond graph in addition to any optimized XYZ coordinates; an XYZ file alone does not unambiguously specify molecular connectivity and bond order.

## S8.3. Density-functional theory and vibrations

The project contains a DFT array script named `slurm/qm_dft_r2scan3c_opt_array.sh` and a tier-assignment script (`build_dft_tiers.py`). These indicate an **r²SCAN-3c geometry-optimization workflow configuration**, but do not by themselves establish how many DFT jobs have completed successfully or certify their exact input parameters.

The eventual orbital and vibrational representations will be developed from **validated** electronic-structure outputs. HOMO/LUMO energies, atom-resolved orbital features and vibrational normal modes have distinct information content, units and failure modes; features will be documented separately and assessed for leakage or nonphysical missingness.

**Verification pending:** ORCA and xTB versions; DFT functional/basis and correction settings in executed `.inp` files; charge/multiplicity and solvent; convergence tolerances; use of frequency calculations; imaginary-frequency checks; extraction script output schema; and successful DFT coverage.

---

# S9. Planned graph neural networks and comparison design

The next modelling step is a **basic AF3-derived residue-level three-dimensional GNN**, rather than an immediately fused quantum/structural architecture. Its initial graph will represent amino-acid identity, local sequence connectivity and continuous three-dimensional spatial information (e.g. Cα-based neighbour distances). A target-species representation and peptide terminal-modification features will be added where supported.

The subsequent comparisons are staged:

1. **AF3 residue-level GNN:** baseline with AF3-derived geometry and terminal-chemistry flags.
2. **RDKit chemically explicit atomic GNN:** explicit atoms, bonds, chemically supported terminal groups and stereochemistry.
3. **xTB geometry-based GNN:** an independent model using validated xTB-derived conformers and suitably defined atomic/residue features.
4. **Orbital/electronic GNN:** adds validated quantum-electronic information.
5. **Vibrational GNN:** uses validated vibrational frequencies and appropriate local mode representations.
6. **Multimodal fusion:** compares complementary sequence/ESM-2, structural, chemical, orbital and vibrational embeddings.

These are planned methods and **must not yet be described as trained, evaluated or superior models**.

Initial experiments will employ controlled development splits, retaining peptide-level disjointness. The **final homology-aware split** will be frozen for definitive re-training/comparison once model development and calculation availability are defined. A held-out homology test subset must not be repeatedly consulted to optimize architecture choices. Where xTB/DFT coverage is incomplete, **paired model comparisons will use matched peptide and peptide–species MIC observations**, with coverage and exclusion counts reported separately.

Protein structural snapshots are not explicit dynamical ensembles or membrane-bound experimental conformations. Additional effects of membrane conditions, solvent, protonation, chemical modifications and conformational heterogeneity remain important limitations.

---

# S10. Statistical reporting and reproducibility requirements

For each final model, report the number of unique peptides, the number of peptide–species labels, species distribution, the exact dataset manifest checksum, train/validation/test disjointness, repeated runs or random seeds, confidence intervals, missingness/exclusion analysis, the primary and secondary regression metrics, and the full training/selection protocol.

For structural comparisons, separately report **chemical-scope loss**, **AF3 technical and geometry failures**, **disulfide topology uncertainty**, **graph-generation failures**, **xTB and DFT calculation success**, and **label-join losses**. These are non-equivalent reasons for missing data and should not be collapsed into one unexplained final sample count.

The reproducibility package should include:

- a Git commit or tagged release and the resolved Python environment;
- versions of AlphaFold 3/JAX, Biopython, PyTorch, relevant ML packages, RDKit, xTB and ORCA;
- machine/accelerator identification from **the specific compute jobs**;
- key Slurm resource allocations and logs;
- raw-to-final dataset transformation scripts, QC criteria and fixed split manifests;
- checksum-identified generated files and reproducible commands.

## S10.1. Provenance ledger — items to confirm before submission

| Evidence item | Required source |
|---|---|
| Raw DBAASP version/download date and activity-level exclusions | Acquisition log, raw JSON inventory, ingestion scripts |
| MIC censoring, replicate aggregation and molecular mass conventions | Executable stage-02, stage-05 and stage-06 scripts |
| Exact split seed/algorithm, group assignment | `create_sequence_split.py` and saved split CSV |
| Exact runtime Python/package versions for UBELIX and IBU | `python --version`, environment inventories and `uv.lock` |
| AF3 version, settings, selected prediction sample and model parameters | AF3 input JSON, run scripts, AF3 stdout/metadata |
| Actual GPU model **per AF3/ESM job** | Slurm job logs or compute-node `nvidia-smi`, not a generic hardware listing |
| Biopython/mmCIF parsing version | Production Python environment used for QC |
| xTB/ORCA charge, multiplicity, solvent, Hamiltonian and convergence | Executed inputs, outputs and error logs |
| DFT/frequency settings, converged results and model coverage | Original ORCA inputs and validated outputs |
| Final homology clusters and holdout assignment | Clustered sequence FASTA, clustering command and split artifact |

## S10.2. Relevant project records

| Purpose | Primary record |
|---|---|
| Sequence modelling observations | `data/processed/mic_gram_canonical_features.csv` and associated split data |
| Initial structure scope | `data/processed/af3_structure_manifest.csv` |
| AF3 input/output completeness | `artifacts/alphafold3/af3_output_inventory.csv` |
| AF3 confidence | `artifacts/alphafold3/af3_quality_report.csv` |
| Backbone and SG screening | `artifacts/alphafold3/af3_geometry_report.csv` |
| Disulfide topology per peptide | `artifacts/alphafold3/af3_disulfide_topology_report.csv` |
| Disulfide distance per annotated bond | `artifacts/alphafold3/af3_disulfide_bonds.csv` |
| Final AF3 screening | `artifacts/alphafold3/af3_final_qc_manifest.csv` |
| AF3 selection summary | `artifacts/alphafold3/af3_final_qc_summary.txt` |
| Historical sequence modelling and ensembles | `artifacts/` and `configs/model_selection/` |
| Quantum-chemical inputs and inventory | `src/qm/xTB_DFT_production/` and `data/qm/` (the latter not Git-tracked) |

---

**Manuscript readiness note (12 October 2026).** The final AF3 production inventory, confidence screen, backbone geometry screen, DSB topology screen and associated cohort counts are complete and documented. The structure-modelling training label join, AF3-GNN training, full quantum-chemical success audit and final homology-aware evaluation are not yet complete. The provenance ledger identifies the outstanding **exact computational parameters** needed to upgrade this working document to a final publication-ready Supplementary Methods section.
