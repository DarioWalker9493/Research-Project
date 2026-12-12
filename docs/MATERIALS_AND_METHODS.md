# Supplementary Materials and Methods
## Species-Aware Antimicrobial Peptide Modelling

**Document version:** 0.4 — 31 October 2026
**Scope:** Retrospective record of implemented methods and results, with ongoing work clearly marked.  
**Evidence chronology:** The QM recovery audit in Sections S8.4.1–S8.4.7 reflects 31 October 2026. Sections explicitly dated 12 October retain their historical snapshot status.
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

## S1.3. Molecular visualization software

**UCSF ChimeraX** and **Avogadro** were used for molecular visualization/inspection. Their scientific role and the uncertainty about any manual structure modifications are recorded in Section S8.2. Exact versions and figure-processing provenance remain to be obtained from the applications' version information.

## S1.4. Provenance and storage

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


## S2.4. QC-approved benchmark population and descriptive characterization

**Status:** Completed on 11 December 2026 for the
final xTB QC-approved population. Final DFT calculation
and electronic-feature QC remain pending.

### S2.4.1. Definition of the shared benchmark population

To enable controlled comparisons between molecular
representations, a shared benchmark population was
constructed from the final xTB dataset release v1.

The population was defined by the 8,982 peptides with
selected, chemistry-QC-approved and provenance-verified
GFN2-xTB geometries.

The operational xTB dataset manifest was compared
against the version-controlled release manifest.
Both manifests contained identical peptide populations
and geometry checksums.

All 8,982 peptides were independently confirmed to
belong to the AlphaFold 3 SCREEN_PASS cohort.

Peptide identifiers, amino-acid sequences, sequence
lengths and peptide-group assignments were checked
for consistency against the original experimental
modelling dataset.

All associated peptide-species MIC observations were
retained without additional activity-based filtering.

| Dataset characteristic | Count |
|---|---:|
| Original canonical peptide population | 10,354 |
| AlphaFold 3 SCREEN_PASS population | 9,576 |
| Final xTB-approved benchmark population | 8,982 |
| Unique amino-acid sequences | 8,982 |
| Unique peptide groups | 8,982 |
| Direct xTB QC_PASS entries | 8,948 |
| Inherited xTB QC_PASS entries | 34 |
| Original MIC observations | 43,504 |
| Retained MIC observations | 34,746 |
| Excluded MIC observations | 8,758 |
| Original bacterial species | 350 |
| Retained bacterial species | 301 |

The shared benchmark retained 79.87% of the original
experimental MIC observations.

All subsequent sequence-based, structure-based,
quantum-chemical and multimodal benchmark models
are intended to use this identical peptide population,
experimental observation set and homology-aware
train/validation/test assignment.

If permanently unsuccessful DFT calculations or
required feature-validation failures are identified,
the corresponding peptides and observations must be
excluded consistently across all final comparative models.
The partition assignments of the remaining peptides
will be preserved.

The previous exact-sequence benchmark is retained as
a historical development-stage evaluation.

### S2.4.2. Peptide sequence-length distribution

Sequence lengths were calculated from the canonical
amino-acid sequences and independently verified
against the master population manifest.

Descriptive statistics were calculated at the peptide
level to avoid weighting peptides according to their
number of experimental observations.

| Statistic | Sequence length (amino acids) |
|---|---:|
| Mean | 18.93 |
| Standard deviation | 9.71 |
| Minimum | 1 |
| First quartile | 13 |
| Median | 17 |
| Third quartile | 23 |
| Maximum | 140 |

For descriptive visualization, peptides were grouped
into five consecutive ten-residue intervals and one
open-ended upper interval.

| Size class | Sequence length | Peptides | Percentage |
|---|---:|---:|---:|
| S | 1–10 | 1,133 | 12.61% |
| M | 11–20 | 4,975 | 55.39% |
| L | 21–30 | 1,935 | 21.54% |
| XL | 31–40 | 640 | 7.13% |
| XXL | 41–50 | 215 | 2.39% |
| >XXL | >50 | 84 | 0.94% |
| **Total** | | **8,982** | **100%** |

These intervals are descriptive categories rather
than established biological AMP classes. They are
independent of the atom-count-based DFT computational
resource categories.

The complete sequence-length distribution was also
retained at single-residue resolution.

### S2.4.3. Structural and chemical composition

Structural classes were assigned using the original
AlphaFold 3 structural cohort annotations.

| Structural class | Peptides | Percentage |
|---|---:|---:|
| Unmodified backbone | 3,427 | 38.15% |
| Terminally modified backbone | 4,567 | 50.85% |
| Disulfide-containing | 988 | 11.00% |

Terminal modification frequencies were independently
calculated using the chemical annotations in the
experimental modelling dataset.

| Terminal modification | Peptides | Percentage |
|---|---:|---:|
| None | 4,285 | 47.71% |
| N-terminal only | 43 | 0.48% |
| C-terminal only | 4,348 | 48.41% |
| Both termini | 306 | 3.41% |

Overall, 4,697 peptides contained at least one terminal
modification. N-terminal modifications were present
in 349 peptides and C-terminal modifications in 4,654
peptides.

Terminal modification categories and structural cohort
categories are distinct classifications. In particular,
disulfide-containing peptides may additionally carry
terminal modifications.

### S2.4.4. Disulfide connectivity

Disulfide bond counts were obtained from the original
DBAASP-derived peptide chemistry annotations.

A total of 988 peptides contained annotated disulfide
bonds, corresponding to 11.00% of the benchmark
population.

The total number of annotated disulfide bonds was 1,490.

| Disulfide bonds per peptide | Peptide count |
|---:|---:|
| 0 | 7,994 |
| 1 | 682 |
| 2 | 135 |
| 3 | 152 |
| 4 | 16 |
| 5 | 1 |
| 6 | 1 |
| 7 | 1 |

These counts describe annotated molecular connectivity
rather than independently experimentally validated
three-dimensional conformations.

### S2.4.5. Experimental MIC and bacterial coverage

The benchmark comprised 34,746 peptide-species MIC
observations distributed across 301 bacterial species.

| Statistic | MIC observations per peptide |
|---|---:|
| Mean | 3.8684 |
| Standard deviation | 2.6697 |
| Minimum | 1 |
| First quartile | 2 |
| Median | 3 |
| Third quartile | 5 |
| Maximum | 24 |

The regression target was defined as the base-10
logarithm of MIC expressed in micrograms per millilitre,
consistent with the target definition in Section S2.2.

| Statistic | Log10 MIC target |
|---|---:|
| Mean | 1.2612 |
| Standard deviation | 0.6993 |
| Minimum | -4.6576 |
| First quartile | 0.8129 |
| Median | 1.2041 |
| Third quartile | 1.7192 |
| Maximum | 4.5581 |

The MIC target distribution was visualized using
fixed-width histogram intervals of 0.25 logarithmic
units.

All experimental observations were assigned a
Gram-positive or Gram-negative classification.

| Gram classification | MIC observations | Percentage |
|---|---:|---:|
| Gram-negative | 19,063 | 54.86% |
| Gram-positive | 15,683 | 45.14% |

The three most frequently represented bacterial
species were Escherichia coli (6,751 observations),
Staphylococcus aureus (5,904 observations) and
Pseudomonas aeruginosa (4,270 observations).

Together, these species accounted for approximately
48.71% of the experimental observations.

The complete species-frequency distribution was
retained to support subsequent analysis of species
imbalance and species-aware model performance.

### S2.4.6. Statistical analysis and visualization software

Descriptive statistical analyses and publication
figures were generated on the IBU computing cluster
using R version 4.3.2 (2023-10-31).

The following software modules were loaded:

- R/4.3.2-foss-2021a
- R-bundle-IBU/2023121400-foss-2021a-R-4.3.2
- R-bundle-CRAN/2023.11-foss-2021a

Data visualization was performed using ggplot2.
Multi-panel figures were assembled using patchwork.
JSON-based statistical and provenance records were
processed using jsonlite, and SVG graphics were
exported using svglite.

Cairo graphics support was confirmed.
The ragg package was also available in the environment.

Exact package versions and runtime environment
information were retained through R sessionInfo()
records for both statistical analysis and plotting.

Descriptive statistics included arithmetic means,
sample standard deviations, medians, quartiles,
minima, maxima and categorical frequencies.

Quantiles were calculated using the default R
quantile algorithm (type 7).

Sequence length, structural class, terminal
modification and disulfide statistics were calculated
at the peptide level.

MIC distributions, bacterial species frequencies
and Gram classification frequencies were calculated
at the experimental observation level.

No inferential statistical tests were applied during
this descriptive characterization.

### S2.4.7. Publication figures and reproducibility

Two multi-panel figures and nine standalone figures
were generated.

The main dataset overview contains:

- Panel A: sequential dataset curation.
- Panel B: peptide sequence-length classes.
- Panel C: structural cohort composition.
- Panel D: experimental MIC coverage per peptide.

The supplementary dataset overview contains:

- Panel A: complete sequence-length distribution.
- Panel B: terminal modification categories.
- Panel C: annotated disulfide bond counts.
- Panel D: logarithmic MIC target distribution.
- Panel E: the 15 most frequently represented species.
- Panel F: Gram classification frequencies.

All 11 figures were exported in PDF, SVG and PNG
formats, resulting in 33 graphics files. PNG images
were exported at 600 dpi.

Before statistical analysis, SHA256 checksums of the
master population, experimental observations and
AF3 quality-control manifest were verified against
the frozen population records.

The plotting workflow independently verified the
checksums of the generated statistical tables.

SHA256 checksums were also generated for all
exported graphics.

The following project records support reproducibility:

| Purpose | Project path |
|---|---|
| Master population builder | `src/data/09_homology_split/01_build_master_population.py` |
| Frozen peptide population | `artifacts/homology_split/v1/master_population.csv` |
| Population summary | `artifacts/homology_split/v1/master_population_summary.json` |
| Experimental benchmark observations | `data/processed/mic_gram_canonical_homology_v1_population.csv` |
| Statistical analysis script | `figures/dataset/01_describe_master_population.R` |
| Publication plotting script | `figures/dataset/02_plot_dataset_characteristics.R` |
| Statistical tables and summary | `artifacts/homology_split/v1/descriptive_statistics/` |
| R runtime environment records | `artifacts/homology_split/v1/descriptive_statistics/R_session_info.txt` and `R_plotting_session_info.txt` |
| Generated figures | `figures/dataset/` |
| Figure integrity checksums | `figures/dataset/SHA256SUMS` |

Both the descriptive statistical workflow and the
figure-generation workflow completed successfully
on 11 December 2026.

**Release limitation:** This characterization describes
the frozen xTB-approved benchmark population.
Final DFT acceptance and electronic-feature availability
remain to be verified. Homology-aware partitioning has
subsequently been completed and validated in Section S2.5.
The descriptive statistics and publication figures
must be updated if the definitive integrated dataset
population changes.


## S2.5. Homology-aware dataset partitioning

**Status:** Completed and independently validated on
12 December 2026 for the 8,982-peptide xTB-approved
benchmark population. Final DFT and electronic-feature
QC remain pending.

### S2.5.1. Benchmark rationale

The historical exact-sequence-disjoint benchmark
was replaced for subsequent comparative modelling
by a more restrictive homology-aware partition.

The objective was to evaluate generalization to
sequence-dissimilar peptides while retaining bacterial
species coverage in the training population.

Identical partition assignments are intended for all
sequence-based, structure-based, quantum-chemical
and multimodal benchmark models.

### S2.5.2. Exhaustive pairwise sequence alignment

All unique canonical amino-acid sequences in the
frozen benchmark population were compared using
global pairwise sequence alignment.

Alignments were calculated using the Biopython
PairwiseAligner implementation.

| Parameter | Setting |
|---|---|
| Alignment mode | Global |
| Substitution matrix | BLOSUM62 |
| Gap-opening score | -10.0 |
| Gap-extension score | -0.5 |
| Alignment selection | First optimal-scoring alignment |
| Identity definition | Identical residues divided by total alignment length |

The global sequence identity was defined as the
number of identical aligned amino-acid positions
divided by the complete alignment length, including
gap-containing alignment columns.

The 8,982 unique sequences yielded 40,333,671
unordered pairwise comparisons.

The computations were distributed across 202
SLURM chunks on the IBU computing cluster.
Each full chunk contained 200,000 sequence pairs.

The following quantities were retained for each pair:

- Total alignment length.
- Number of identical aligned positions.
- Number of aligned non-gap positions.

Results were stored as NumPy uint16 arrays.

All 202 chunks passed completeness, dimensional,
numerical-consistency and pair-index integrity checks.

SHA256 checksums were recorded for every result chunk.

### S2.5.3. Homology graph construction

Peptides were represented as vertices in an
undirected sequence-similarity graph.

An edge was introduced whenever the global sequence
identity between two peptides was greater than or
equal to the selected identity threshold.

Connected components were identified using a
Union-Find algorithm with path compression and
union by component size.

All members of a connected component were required
to remain within the same dataset partition.

Thresholds of 50%, 60%, 70% and 80% were evaluated.

| Identity threshold | Edges | Components | Singletons | Largest component | Population fraction |
|---|---:|---:|---:|---:|---:|
| 50% | 212,194 | 855 | 665 | 7,401 | 82.40% |
| 60% | 88,652 | 1,540 | 1,137 | 4,992 | 55.58% |
| 70% | 49,421 | 2,437 | 1,762 | 2,378 | 26.48% |
| 80% | 29,216 | 3,567 | 2,672 | 480 | 5.34% |

A global sequence identity threshold of 60% was
selected before subsequent model training.

The threshold represents a compromise between
restrictive sequence separation and the feasibility
of retaining the complete benchmark population
within an approximately 80/10/10 partition.

Connected components may contain indirectly related
sequences whose pairwise identity is below the
selected threshold.

Consequently, component membership does not imply
that all sequence pairs within a component share
at least 60% identity.

### S2.5.4. Species-aware partition optimization

The primary constraint was the complete separation
of homology components between dataset partitions.

The second constraint was complete bacterial species
coverage in the training dataset.

The optimization subsequently targeted an 80/10/10
training, validation and held-out test allocation
at both the peptide and experimental-observation
levels.

The largest homology component was assigned to
training. Components containing species that
occurred in no other component were also reserved
for training.

Additional components were selected through greedy
species coverage optimization with a penalty based
on peptide and observation counts.

Remaining components were allocated using a
weighted squared-deviation objective followed by
local refinement.

The objective included the following features:

- Peptide counts.
- Experimental MIC observation counts.
- Structural cohort composition.
- Sequence-length intervals.
- Log10 MIC target intervals.

Peptide and MIC observation counts each received
a weight of 4.0. Structural, sequence-length and
MIC-distribution feature families each received
a total weight of 1.0, distributed across their
respective categories.

Deviations were normalized by the corresponding
target feature counts, with a minimum normalization
denominator of one.

Sequence-length boundaries were defined at
11, 21, 31, 41 and 51 amino acids.

Log10 MIC category boundaries were defined at
0, 1, 2 and 3.

A total of 32 optimization restarts were performed
using a NumPy random generator initialized with
seed 42.

The best allocation was obtained during restart 17
(zero-based restart index 16), with an objective
value of 0.0365508171.

The allocation was selected exclusively using
dataset-level balancing criteria, without reference
to predictive model performance.

The optimization was heuristic and did not imply
a mathematically proven global optimum.

### S2.5.5. Resulting benchmark partition

| Partition | Peptides | Peptide fraction | MIC observations | MIC fraction | Species | Components |
|---|---:|---:|---:|---:|---:|---:|
| Training | 7,190 | 80.05% | 27,805 | 80.02% | 301 | 885 |
| Validation | 898 | 10.00% | 3,467 | 9.98% | 145 | 336 |
| Test | 894 | 9.95% | 3,474 | 10.00% | 145 | 319 |
| Total | 8,982 | 100% | 34,746 | 100% | 301 | 1,540 |

No peptides or experimental observations were
discarded during partition optimization.

All observations associated with the same peptide
were assigned to the same partition.

### S2.5.6. Independent leakage validation

An independent validation workflow examined all
40,333,671 stored pairwise sequence alignments.

Cross-partition sequence identities were evaluated
directly rather than inferred solely from component
membership.

| Comparison | Sequence pairs | Maximum global identity | Threshold violations |
|---|---:|---:|---:|
| Training–validation | 6,456,620 | 59.574468% | 0 |
| Training–test | 6,427,860 | 59.322034% | 0 |
| Validation–test | 802,812 | 59.090909% | 0 |
| Total | 13,687,292 | 59.574468% | 0 |

No cross-partition sequence pair reached or exceeded
the selected 60% global identity threshold.

The independent audit also confirmed complete
observation retention, consistent peptide-to-partition
mapping, component integrity and complete training
species coverage.

This validation establishes separation according to
the specified global sequence identity definition.
It does not exclude all possible local motif
similarities, structural similarities or biological
relationships between partitions.

### S2.5.7. Bacterial species coverage

All 301 bacterial species were represented in the
training partition.

Validation and test each contained 145 species.

| Species representation | Number of species |
|---|---:|
| Training only | 130 |
| Training and validation only | 26 |
| Training and test only | 26 |
| All three partitions | 119 |
| Total | 301 |

The two evaluation partitions collectively contained
171 distinct bacterial species.

The benchmark therefore evaluates peptide
generalization within bacterial species represented
during training.

It is not a leave-one-species-out benchmark and
does not establish generalization to previously
unseen bacterial species.

### S2.5.8. Descriptive partition characterization

Sequence-length statistics were calculated at the
peptide level. MIC statistics were calculated at
the experimental-observation level.

| Statistic | Training | Validation | Test |
|---|---:|---:|---:|
| Mean sequence length | 18.6293 | 20.1047 | 20.1868 |
| Sequence-length SD | 9.7057 | 9.1432 | 10.0755 |
| Median sequence length | 16 | 18 | 19 |
| Mean log10 MIC | 1.2532 | 1.3052 | 1.2815 |
| Log10 MIC SD | 0.6924 | 0.7083 | 0.7420 |
| Median log10 MIC | 1.2041 | 1.2543 | 1.2621 |

The MIC target was expressed as the base-10
logarithm of MIC in micrograms per millilitre.

The partition-specific MIC distributions were
visualized using common histogram boundaries with
a bin width of 0.25 logarithmic units.

The distributions were normalized within each
partition to permit comparison despite different
sample sizes.

No inferential statistical tests were applied.

### S2.5.9. Statistical analysis and publication figures

Statistical analysis and visualization were performed
using R 4.3.2 and the software environment described
in Section S2.4.6.

The main homology-split figure contains:

- Panel A: sensitivity to sequence identity threshold.
- Panel B: peptide and MIC observation partition balance.
- Panel C: independent cross-partition identity audit.
- Panel D: bacterial species coverage.

The supplementary figure contains:

- Panel A: homology component-size distribution.
- Panel B: partition-specific sequence-length distributions.
- Panel C: partition-specific MIC distributions.
- Panel D: structural cohort balance.
- Panel E: representation of the ten most frequent species.
- Panel F: bacterial species overlap.

Two combined figures and ten standalone figures
were exported in PDF, SVG and PNG formats.

PNG graphics were generated at 600 dpi.

All 36 graphics files passed SHA256 integrity checks.
Statistical output tables and R session information
were retained for reproducibility.

### S2.5.10. Reproducibility and final dataset integration

| Purpose | Project path |
|---|---|
| Pairwise alignment implementation | `src/data/09_homology_split/02_compute_pairwise_identity.py` |
| Pairwise alignment QC | `artifacts/homology_split/v1/pairwise_identity/pairwise_merge_summary.json` |
| Homology graph analysis | `src/data/09_homology_split/03_analyze_homology_clusters.py` |
| Cluster assignments and statistics | `artifacts/homology_split/v1/cluster_analysis/` |
| Partition optimization | `src/data/09_homology_split/04_build_homology_split.py` |
| Frozen partition manifests | `artifacts/homology_split/v1/partition_identity60/` |
| Independent validation | `src/data/09_homology_split/05_validate_homology_split.py` |
| Validation results | `artifacts/homology_split/v1/partition_identity60/validation/` |
| Experimental modelling dataset | `data/processed/mic_gram_canonical_homology_v1_split60.csv` |
| R descriptive statistics | `figures/homology_split/01_describe_homology_split.R` |
| R visualization | `figures/homology_split/02_plot_homology_split.R` |
| Statistical records | `artifacts/homology_split/v1/partition_identity60/descriptive_statistics/` |
| Publication figures and checksums | `figures/homology_split/` |

The frozen peptide-level split assignments will
be incorporated into the final integrated dataset
release together with the associated manifests,
validation records and provenance checksums.

All model implementations must consume these
assignments rather than generate independent
train/validation/test splits.

Final DFT and electronic-feature QC remain pending.

If permanently unsuccessful peptides must be
excluded from the integrated benchmark, existing
partition assignments will be preserved for all
retained peptides.

Population counts, species coverage, partition
balance and leakage validation must be checked
again before the definitive dataset release.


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

# S8. Molecular visualization, quantum-chemical preparation and electronic-structure calculations

## S8.1. Software, implementation and workflow status

The molecular-modelling component uses graphical molecular-structure inspection alongside automated, script-based preparation and quantum-chemical calculation. The software includes **UCSF ChimeraX** and **Avogadro** for visualization and inspection and **xTB** and **ORCA** for semiempirical and higher-level electronic-structure workflows. **RDKit** is being incorporated into the chemically explicit graph-preparation strategy. Each package serves a different purpose; graphical display of a plausible molecule is not evidence that its bonding, protonation or computational geometry is correct.

| Component | Project evidence / source | Status as of 12 October 2026 |
|---|---|---|
| Graphical molecular inspection | UCSF ChimeraX and Avogadro, as used in the research workflow | Used; exact software versions and any editing operations require capture |
| QM feasibility/diagnostic calculations | `src/qm/xTB_DFT_test/` | Initial experiments conducted; not automatically part of the validated production dataset |
| Production molecule preparation | `src/qm/xTB_DFT_production/scripts/` | Implemented for separate unmodified and terminal-modification categories |
| Cohort preparation and resource assignment | `src/qm/xTB_DFT_production/manifests/` and `build_dft_tiers.py` | Inventories and tier assignments available |
| Stand-alone / ORCA-integrated xTB workflows | `slurm/qm_xtb_*`, `slurm/qm_xtb_orca_native_*` and relevant QM scripts | Production underway; individual peptide outcomes not yet validated |
| DFT geometry optimization | `slurm/qm_dft_r2scan3c_opt_array.sh` | Workflow configured; exact execution and calculation coverage require output audit |
| Frontier orbital / cube-file tests | `src/qm/xTB_DFT_test/scripts/submit_orca_frontier_cubes*.sh` and `submit_xtb_frontier_cubes*.sh` | Exploratory scripts exist; do not imply validated orbital-feature availability |
| Vibrational modelling | Planned frequency/normal-mode analysis | Not yet established as completed |

The computational results will be traceable to the peptide identifier, original chemical annotation, generated input structure, executed input, software version, machine/job identifier, and quality-control outcome.

## S8.2. Molecular visualization and interactive inspection

**UCSF ChimeraX** was used for three-dimensional visualization and inspection of peptide structures, including structures derived from the AF3 workflow. **Avogadro** was used for molecular visualization/inspection in the quantum-chemical preparation workflow. The exact extent of any manual structure editing, bond-order adjustment, or hydrogen placement within these programs remains to be documented from the actual procedure; **no systematic manual optimization or editing is claimed here without verification**.

These graphical applications were used as research inspection tools rather than a replacement for automated validation of residue identities, covalent connectivity, charge, stereochemistry, geometric integrity and chemical convergence. When producing figures for publication, figure source files, camera settings (if relevant), the rendered structure identifier and the software version should be archived. An image alone does not define a reproducible molecular structure.

**Version and citation verification pending:** UCSF ChimeraX version/build and Avogadro version/build, operating system, key plugins and any actual manual modifications prior to quantum-chemical calculation.

## S8.3. Initial structures, molecular chemistry and preparation categories

AF3 predictions were provided as structural starting points. A backbone-only AF3 model of a terminally modified peptide does **not** contain the complete terminal chemistry of the experimentally tested peptide. Preparing a QM input therefore requires reconciling the sequence and DBAASP chemical metadata with explicit molecular connectivity, atom types, hydrogen positions, protonation states, overall charge, spin multiplicity and stereochemical assignments before interpreting the calculation as modelling that experimental peptide.

Separate production pathways were established for chemically defined peptide categories instead of applying one common preparation to all structures:

| Preparation cohort | Relevant files |
|---|---|
| Chemically simpler, MSA-free exact structures | `msa_free_exact_manifest.csv`, `prepare_one_peptide.py`, `slurm/qm_prepare_msa_free_exact_array.sh` |
| C-terminally amidated peptides (`AMD`) | `terminal_amd_only_manifest.csv`, `prepare_one_terminal_amd.py`, `slurm/qm_prepare_terminal_amd_array.sh` |
| N-terminal acetylation with C-terminal amidation (`ACT`/`AMD`) | `terminal_act_amd_manifest.csv`, `prepare_one_terminal_act_amd.py`, `slurm/qm_prepare_terminal_act_amd_array.sh` |
| N-terminal acylation variants | `terminal_n_acyl_manifest.csv`, `prepare_one_terminal_n_acyl.py`, `slurm/qm_prepare_terminal_n_acyl_array.sh` |
| Rare and nonstandard terminal chemistry | `terminal_rare_manifest.csv` and `terminal_remaining_exotic_manifest.csv` | 

Additional manifests include `msa_free_input_metadata.csv`, `msa_free_manifest_enriched.csv`, `msa_free_terminal_modified_manifest.csv`, and `terminal_modification_inventory.csv`. These support the accounting of which peptide chemistry is considered explicitly represented and which remains outside the supported preparation protocol. File names describe workflow intent; they do **not** establish the scientific correctness of all generated geometries or the count of successfully prepared peptides.

The actual preparation procedures, including atom mapping from mmCIF to QM coordinates, hydrogen placement, template chemistry, use of external utilities, structure sanitization, generated charge/multiplicity and preparatory optimization, will be documented from `prepare_one_*.py` and representative saved inputs. Geometry must not be compared atom-by-atom across programs without checking atom order and chemical equivalence. A plain XYZ file is insufficient by itself to recover unique bond orders and stereochemistry.

## S8.4. Semiempirical quantum chemistry: xTB and ORCA-native xTB

The project includes both **stand-alone xTB workflows** and scripts that target **ORCA-native xTB** execution. The latter are represented by `slurm/qm_xtb_orca_native_crash_recovery_array.sh` and `slurm/qm_xtb_orca_native_recovery_test.sh`; the existence of recovery scripts reflects practical robustness work rather than a claim that all original computations converged. Production xTB-related script families also distinguish exact and chemically modified input cohorts (`slurm/qm_xtb_msa_free_exact_array.sh`, `slurm/qm_xtb_terminal_amd_array.sh`, `slurm/qm_xtb_terminal_act_amd_array.sh`, `slurm/qm_xtb_terminal_n_acyl_array.sh`).

The semiempirical calculations are intended to provide optimized atomistic geometries and, where present in successfully parsed output, electronic/charge descriptors and molecular properties. **xTB is not a conventional DFT calculation using an externally selected Gaussian orbital basis set**, and its parameterization must not be described as if it used the DFT `def2-mTZVPP` basis. The exact model implemented in each script (e.g. a specific GFN-xTB Hamiltonian), solvent setting, optimization algorithm, charge, spin state, temperature and numerical tolerances will be confirmed from actual input/output files; they are not inferred from the prefix `xtb`.

An earlier IBU Slurm snapshot documented the running array `19516671` (`xtb_orca`, partition `pibu_el8`) with **eight allocated CPU cores per task** and a mixture of completed, timed-out, out-of-memory and still-running array elements. Slurm state `COMPLETED` does not prove successful geometry optimization, intact molecular chemistry or successfully extracted descriptors. A final peptide-level audit must therefore examine both chemical output validity and available downstream features.

Relevant implemented collection and descriptor utilities are `src/qm/xTB_DFT_production/scripts/collect_xtb_results.py` and `src/qm/xTB_DFT_production/scripts/extract_xtb_atomic_features.py`. Their precise output columns, units, missingness and definitions will be frozen for GNN feature construction after running a verified result-collection pass.

### S8.4.1. Recovery cohort accounting and evidence cutoff

**Evidence cutoff: 31 October 2026.** The following recovery accounting
updates the earlier 12 October workflow snapshot in Section S8.4. It
describes historical input populations, computational recovery attempts,
available output records and independently audited geometries. These
quantities are not interchangeable.

The MSA-free structural branch comprised 8,623 peptides. In the
historical xTB production accounting, 7,572 had passed the initial
workflow, 862 were recorded as successful through a previous
ORCA-based recovery route, and 189 constituted the historical
missing/recovery population. These categories sum to 8,623 but do
not establish independent final chemistry QC for every peptide.

The historical 189-peptide population comprised 42 unmodified,
76 C-terminally amidated (AMD-only), six N-terminally acetylated
and C-terminally amidated (ACT/AMD), eight N-acylated and 57
chemically exotic peptides.

Forty-eight AMD structures were subsequently selected through
the linear-conformer recovery workflow: 47 selected AMD cases plus
the earlier pilot peptide `dbaasps_11379`. Subtraction from the
historical cohort yielded a 141-peptide recovery snapshot. The
number 141 is **not** a current count of unresolved peptide
chemistry, because additional recovery and QC work occurred later.

Separately, the original ORCA-native crash-recovery manifest
contained 864 peptide tasks. Two peptide identifiers occurred in
both the historical MSA-free 189 and original ORCA 864 cohorts.
The combined, deduplicated recovery-evidence population therefore
contains 189 + 864 - 2 = **1,051 unique peptide identifiers**.

The frozen peptide-level register is
`docs/supplements/qm_recovery_20261031/RECOVERY_PEPTIDE_REGISTER_1051.csv`.

### S8.4.2. Original ORCA-native GFN2-xTB recovery

The original ORCA-native recovery workflow used the
`Native-GFN2-xTB` Hamiltonian with `ALPB(Water)` implicit
solvation and the `L-Opt LooseOpt` geometry-optimization
settings. The archived submission script specifies
`MaxIter 1800`, eight MPI ranks, 64 GiB requested memory,
a 24-hour walltime and the IBU `pibu_el8` partition.
The executed input used peptide-specific total charge
and singlet multiplicity. Per-job deviations and later
retry settings must be obtained from the corresponding
input and Slurm records rather than extrapolated from
this initial configuration.

The 864 original Slurm array tasks were reconciled against
their scheduler accounting records. Their original terminal
states comprised:

| Original Slurm state | Tasks |
|---|---:|
| `COMPLETED` | 603 |
| `TIMEOUT` | 255 |
| `FAILED` | 5 |
| `OUT_OF_MEMORY` | 1 |
| **Total** | **864** |

The 255 originally timed-out cases were followed through
subsequent recovery families. A later completion marker
was located for each of the 255 cases. The six original
non-timeout failures were separately retained in the
recovery history.

Crucially, a Slurm `COMPLETED` state or a later runner
completion marker establishes an execution-level observation;
it does **not** independently establish convergence,
intact covalent chemistry, correct protonation, stereochemical
integrity or suitability for atomistic GNN features.

The original task-to-peptide and retry reconciliation is
recorded in
`artifacts/qm_xtb_recovery_20261009/final_recovery_reconciliation_20261031_v1/ORCA864_original_and_retry_evidence.csv`.

### S8.4.3. Recovery of selected amidated-peptide conformers

For the historical AMD recovery branch, an alternative
linear-conformer preparation strategy was developed using
OpenMM-based preparatory structures and subsequent
semiempirical geometry optimization.

The selected AMD candidates were optimized using
stand-alone **GFN2-xTB with ALPB(water)** and the
`--opt tight` optimization setting. Candidate selection
and fallback decisions were recorded separately from the
final selected-structure audits.

The archived history contains **52 candidate-attempt
records** across 48 peptide identifiers, including the
earlier pilot. All 52 attempts were recorded as successful
by their respective runner reports. These records are
not 52 distinct final peptide structures.

An independent verification of the **48 selected final
geometries** checked the archived runner QC, selected
candidate identity, optimization/convergence markers,
normal software termination and final XYZ SHA256 values.

The original independent audit falsely classified the 48
structures as `AUDIT_REVIEW` because the search for the
normal xTB termination message inspected stdout only.
The actual message occurred in stderr for all 48 selected
runs. Rechecking both streams corrected the result to
**48/48 PASS**, with zero remaining audit-review cases.
No new QM calculations were executed to obtain this correction.

The authoritative corrected records are
`artifacts/qm_xtb_recovery_20261009/amd48_combined_log_audit_20261031_v1/`
and
`docs/supplements/qm_recovery_20261031/AMD48_AUDIT_PROVENANCE_NOTE.md`.

The historical 0/48 audit output remains preserved
for traceability, but it is superseded for AMD48
verification status by the corrected 48/48 audit.

### S8.4.4. Additional recovery strategies

More difficult peptides were investigated through several
distinct recovery strategies, selected according to the
failure mode and available starting structure. The recorded
methods include GFN2-xTB, lower-level GFN1/GFN0-xTB or
GFN-FF preliminary treatments, electronic-restart attempts,
constrained geometry preparation, and FIRE or L-BFGS
optimization pathways.

The use of constraints and staged optimization was intended
to obtain numerically tractable starting structures while
monitoring molecular integrity. Constrained intermediates
were not automatically accepted as final unconstrained
geometries. Similarly, convergence under a lower-level
method was not substituted for convergence under GFN2-xTB.

These recovery algorithms were not applied uniformly to all
1,051 peptides. The actual computational sequence for each
peptide must be determined from its stored input, output,
execution log and reported stage history. The project
preserves source and recovery stages separately so that
a fallback calculation cannot silently replace the
identity or provenance of the initial input.

### S8.4.5. Numerical, geometric and chemical quality control

Recovery evidence was evaluated at several distinct levels:

1. **Execution evidence:** presence of input, output, logs,
   runner status and recorded Slurm state.
2. **Numerical evidence:** software termination,
   geometry-optimization convergence and method-specific
   failure markers.
3. **File identity:** peptide identifier, selected candidate,
   atom identity/order and SHA256 checksums.
4. **Chemical geometry:** covalent-bond integrity,
   unexpected fragmentation, close contacts, terminal
   amidation and local geometric outliers.
5. **Stereochemical and protonation integrity:** checks
   of chemically relevant local chirality, hydrogen
   attachment and unexplained proton transfer.

One AMD-specific topology-QC implementation applied
bond-length screening intervals of 0.68–1.35 Angstrom
for bonds involving hydrogen and 0.92–1.95 Angstrom
for heavy-atom bonds. It additionally rejected a maximum
bond-length change exceeding 0.45 Angstrom relative to
the reference geometry. These are **protocol-specific
operational screening thresholds**, not universal
equilibrium bond-length definitions or experimental
structure-validation criteria.

Exceptional recovery cases were subjected to additional
targeted audits. A geometry that changed its protonation
topology cannot be labelled an unchanged-chemistry PASS
merely because its optimization converged and its resulting
bonds are geometrically plausible.

Electronic convergence, structural-geometry QC and
independent validation of a molecular protonation state
are distinct claims. None of the numerical or geometric
screens by itself demonstrates a thermodynamic minimum
or experimental conformational accuracy.

### S8.4.6. Independent exceptional-case audits

**Peptide `dbaasps_18704`.** A targeted, staged recovery
culminated in an unconstrained GFN2-xTB FIRE geometry.
The final structure contains 415 atoms with total charge
+10. The independent technical examination supported
the terminal molecular geometry and relevant
hydrogen/bond-retention checks. Its evidence class is
`TECHNICAL_QC_PASS_WITH_TRANSCRIPT`, rather than
membership in the independently audited AMD48 selection.

**Peptide `dbaasps_5852`.** The final unconstrained
GFN2-xTB/ALPB(water) FIRE optimization converged
numerically for a 437-atom, charge +13 structure.
Independent geometry examination identified a genuine
proton transfer from LYS18 N358-H359 to LYS14 O287.
The donor N-H distance increased from approximately
1.052 to 1.708 Angstrom, whereas the acceptor O-H
distance decreased from approximately 1.543 to
0.996 Angstrom.

The source topology additionally lacked the GLY21
N428-H429 bond. This omission was corrected **in
memory for audit purposes only**, without modifying
the archived input, optimized coordinates or source
topology files. The independent audit found no other
flagged covalent-bond failures under its applicable
screen, and the classification was
`CONVERGED_PROTON_TRANSFER_GEOMETRY_QC_PASS`.

This classification does **not** assert recovery of
the original protonation pattern. The transferred
protonation state has not been independently validated
by a higher-level electronic-structure comparison or
experiment. It must not be silently incorporated as
an unchanged-topology atomic graph.

The corresponding exception audit is archived as
`artifacts/qm_xtb_recovery_20261009/amd5852_proton_transfer_audit_v2.json`.

### S8.4.7. Complete recovery ledger and reporting limitations

The final retrospective inventory reconciles the original
864 ORCA-recovery members with the historical 189
MSA-free recovery members into 1,051 unique peptide IDs.
The reconstruction indexed 922 file-backed computation
stage records, 71 archived result reports and seven
independent case-audit records.

The frozen supplement applies the following mutually
exclusive evidence classifications:

| Evidence classification | Peptides |
|---|---:|
| Manifest/history only; execution not established in exported inventory | 65 |
| ORCA runner completion without independent chemical QC | 860 |
| Independent geometry/chemistry screen PASS | 1 |
| Selected AMD GFN2 audit PASS with logs and SHA256 | 48 |
| Execution stages found; final chemistry QC unverified | 71 |
| Independent technical QC PASS | 4 |
| Technical QC PASS with transcript | 1 |
| Converged proton-transfer geometry QC PASS | 1 |
| **Total** | **1,051** |

These are **evidence classifications**, not eight
experimental structure-accuracy categories. In
particular, the 860 runner-completion cases must
not be presented as 860 independently validated
chemical geometries.

The full recovery provenance was assembled through
`src/qm/xTB_DFT_production/scripts/build_qm_full_recovery_ledger_v2.py`,
`reconcile_amp_qm_final_evidence_v1.py`, and
`build_qm_recovery_supplement_20261031.py`.
The peptide-level supplementary outputs are stored
under `docs/supplements/qm_recovery_20261031/`.

The retrospective inventory is limited by incomplete
retention or export of some original execution logs.
Absence from the indexed stage inventory is not
proof that a calculation was never attempted.
Historical snapshots, independently checked final
results, and unverified completion markers are
therefore retained as separate evidence categories.

For downstream GNN construction, availability must
be assessed at the peptide level using the exact
selected geometry and its chemistry-QC status.
Availability of a recovery history alone does not
establish the availability of validated quantum
descriptors, DFT results, vibrational modes or
a chemically correct atomic graph.

### S8.4.8. Completion of the MSA-free recovery workflow

The historical recovery inventory frozen on 31 October 2026
recorded 8,482 successful calculations within the original
8,623-peptide MSA-free production population.

The remaining 141 peptides underwent additional targeted
recovery, chemical preparation and production reconciliation.

The subsequent global production audit established
101 additional documented production successes.

The final MSA-free technical production inventory therefore
contained 8,583 successes and 40 unresolved cases.

Rare terminal modifications were investigated through
dedicated chemistry audits, explicitly defined molecular
structures, stereochemical validation and targeted geometry
recovery.

The original 57-peptide exotic inventory was reduced to
43 peptides within the historical GNN cohort. Two additional
metal-containing peptides were excluded from the metal-free
atomistic QM preparation scope.

Dedicated preparation procedures were developed for
rare terminal chemistries, including ester and
N-methylamide modifications.

Independent preparation checks and post-optimization
chemistry checks were treated as separate acceptance stages.

The later Exotic6 preparation audit identified five
independent preparation-QC passes and one structure
permitted only for preoptimization.

The Exotic41 post-optimization audit preserved original,
recovered and historically selected candidate records.

The final release subsequently required reconciliation
against the global chemistry and provenance criteria.

Detailed procedures, historical counts and individual
recovery decisions are documented in:

[Supplement: Final MSA-free Recovery](supplements/qm_full_msa_recovery_20261208/SUPPLEMENT_MSA_FREE_COMPLETION.md).

### S8.4.9. Full-MSA chemically explicit molecular preparation

The original Full-MSA structural group contained 1,482
peptides.

A restricted molecular-preparation population was established
for 1,022 unmodified and 150 terminally modified peptides.

The initial unmodified preparation screen differentiated
942 clash-screen-clean structures, 41 contact reviews,
38 severe-structure reviews and one isolated terminal
OXT defect.

All 942 initial clash-screen-clean structures passed
independent chemistry QC.

The severe-clash recovery workflow used disulfide-aware
torsional sampling around graph-bridge bonds.

Alternative conformers were subjected to two-stage
restrained OpenMM minimization using AMBER14-all and
implicit GBN2 solvent.

The documented positional restraint strengths were
2,000 and 300 kJ/mol/nm^2.

Additional recovery procedures addressed initially
unprepared terminal geometries, nonbonded contacts and
the isolated OXT defect.

The consolidated unmodified population contained
1,017 independent chemistry-QC passes, of which 1,012
also passed the preparation-level release criteria.

Five preparation-displacement reviews and five unresolved
severe-structure cases were withheld.

The terminally modified cohort comprised seven terminal
chemistry combinations.

Of 150 peptides, 132 initially passed independent
preparation QC and 17 required targeted geometry recovery.

The PEG 5000 peptide DBAASPR_16474 was withheld because
its source annotation did not uniquely define an
atomistic molecular structure.

All 17 terminal geometry-review cases subsequently
passed the independent recovery QC.

The resulting production-input population contained
1,161 unique peptides and 1,225 candidate conformers,
including 32 peptides represented by three conformers each.

The complete molecular-preparation chronology and
independent QC evidence are documented in:

[Supplement: Full-MSA Molecular Preparation](supplements/qm_full_msa_recovery_20261208/SUPPLEMENT_FULL_MSA_PREPARATION.md).

### S8.4.10. Full-MSA GFN2-xTB production and recovery

The Full-MSA production workflow used standalone GFN2-xTB
and ORCA-native GFN2-xTB with ALPB aqueous solvation.

Initial production and subsequent recovery stages were
represented by frozen candidate manifests.

Recovery procedures investigated:

- Geometry restarts from interrupted calculations.
- Extended and modified SCF convergence procedures.
- Cartesian geometry optimization.
- Standalone GFN2-xTB electronic recovery.
- GFN0-assisted preoptimization.
- GFN-FF-assisted preoptimization.
- FIRE geometry relaxation.
- Targeted ORCA LooseOpt recovery.

GFN0 and GFN-FF structures were treated as intermediate
recovery geometries rather than final GFN2-xTB results.

The final recovery versions v7.1.1 and v7.2 used
GFN2-xTB LooseOpt where specified by the respective
recovery protocols.

The frozen Full-MSA technical production audit recorded:

| Production or recovery stage | Successful candidates | Additional successful candidates |
|---|---:|---:|
| Original standalone xTB | 12 | 12 |
| Original ORCA-native xTB | 320 | 313 |
| Recovery v1 | 626 | 622 |
| Recovery v2 | 72 | 72 |
| Recovery v3 | 0 | 0 |
| Recovery v4 | 2 | 2 |
| Recovery v5 | 0 | 0 |
| Recovery v6.1 | 11 | 11 |
| Recovery v6.2 | 1 | 1 |
| Recovery v6.3 | 0 | 0 |
| Recovery v6.4 | 0 | 0 |
| Recovery v7.1 | 0 | 0 |
| Recovery v7.1.1 | 23 | 23 |
| Recovery v7.2 | 43 | 43 |
| Deduplicated total | | 1,099 |

The successful candidate population represented 1,035
unique peptides.

The frozen audit recorded 126 candidates and 126 peptides
without documented production success.

Production success was not interpreted as final
chemistry acceptance.

The recovery history and preparation records were
reconciled with the later global chemistry-QC and
conformer-selection decisions.

The full supplement preserves:

- All 1,482 original Full-MSA peptide identifiers.
- All 1,225 original production candidates.
- Historical recovery-manifest memberships.
- Available calculation-result records.
- Frozen production-success evidence.
- Global chemistry-QC decisions.
- Final dataset-release selections.

A recovery-manifest entry was distinguished from a
documented calculation execution or successful result.

The supplementary registers do not claim exhaustive
reconstruction of every historical SLURM submission
where individual execution records are unavailable.

Detailed recovery methodology and candidate-level
results are documented in:

[Supplement: Full-MSA xTB Production and Recovery](supplements/qm_full_msa_recovery_20261208/SUPPLEMENT_FULL_MSA_RECOVERY.md).

### S8.4.11. Global production reconciliation and final chemistry QC

The final semiempirical production inventory was reconciled across
the original standalone xTB calculations, ORCA-native GFN2-xTB
calculations and documented recovery workflows.

The global inventory contained 9,618 peptides with documented
production success. Calculation success was distinguished from
eligibility for the final chemically validated structural dataset.

A dedicated audit identified 106 peptides whose artificially closed
AlphaFold 3 geometries had been opened during recovery. These peptides
were excluded from the final quantum-chemical dataset to avoid
introducing unsupported changes in molecular connectivity.

The frozen chemistry-QC population comprised 9,512 peptides and
9,533 candidate geometries. The global QC identified:

| Peptide-level status | Count |
|---|---:|
| Has at least one passing candidate | 8,984 |
| No passing candidate | 528 |
| Total | 9,512 |

Candidate-level QC comprised 8,969 direct QC passes, 36 inherited
passes from independently audited exceptional cases, and 528
candidates requiring review.

The global QC evaluated convergence evidence, atom identity and
ordering, reference connectivity, covalent bond integrity,
terminal-group chemistry, hydrogen connectivity, stereochemistry,
disulfide topology and nonlocal atomic clashes.

The nonlocal heavy-atom clash threshold was 1.65 Å and the
all-atom clash threshold was 0.55 Å, with topology-specific
handling defined in the executable QC implementation.

The complete decision criteria and individual results are
maintained in:

- `src/qm/xTB_DFT_production/scripts/global_qc.py`
- `artifacts/qm_global/global_qc_v1/`
- `artifacts/qm_global/opened_cycle_audit_v1/`

### S8.4.12. Final conformer selection

Eligibility for final release required both AF3 SCREEN_PASS
status and at least one chemistry-QC-passing xTB geometry.

This intersection contained 8,983 peptides. DBAASPS_24572 was
withheld because the available chemical annotation did not
unambiguously establish the stereochemistry of its rimantadine
modification.

Where only one passing candidate existed, that candidate was
selected directly.

Where multiple passing candidates existed, selection was based
on the documented ORCA conformer decisions. For distinct
conformers with comparable ORCA calculation protocols, the
lower-energy candidate was selected. Where equivalent conformer
alternatives differed by implementation, the documented ORCA
candidate was preferred.

Energies from incompatible calculation protocols were not used
as interchangeable conformational ranking criteria.

The final selected cohort comprised 8,982 unique peptides.

### S8.4.13. Final xTB dataset release

The final population was frozen as dataset version v1 on
8 December 2026.

| Sequential selection stage | Peptides remaining |
|---|---:|
| Original structural manifest | 10,354 |
| AF3 SCREEN_PASS population | 9,576 |
| After opened-cycle exclusions | 9,470 |
| After exclusion of undocumented production success | 9,319 |
| After exclusion of unestablished geometry convergence | 9,161 |
| After exclusion of unsupported disulfide topology | 9,147 |
| After remaining chemistry-QC exclusions | 8,983 |
| After unresolved stereochemistry exclusion | 8,982 |

### Final release composition by structural cohort

| Selection stage | MSA-free | Full-MSA |
|---|---:|---:|
| Original structural population | 8,623 | 1,482 |
| xTB production population | 8,623 | 1,161 |
| Documented production success | 8,583 | 1,035 |
| Final xTB dataset release | 7,994 | 988 |
| Original cohort coverage | 92.71% | 66.67% |

The final dataset therefore contains 7,994 MSA-free
and 988 Full-MSA peptides.

Of the 141 unresolved MSA-free peptides recorded in the
historical recovery inventory, 101 subsequently achieved
documented production success and 77 were included
in the final xTB release.

| Historical recovery group | Population | Production success | Final release |
|---|---:|---:|---:|
| ACT + AMD | 6 | 6 | 0 |
| AMD only | 28 | 20 | 20 |
| Exotic | 57 | 35 | 34 |
| N-acyl | 8 | 4 | 1 |
| Unmodified | 42 | 36 | 22 |
| Total | 141 | 101 | 77 |

These differences reflect the combined effect of structural
screening, chemical eligibility, optimization convergence,
opened-cycle exclusions and final provenance requirements.

All 8,982 selected geometries passed the final provenance audit.

| Provenance classification | Count |
|---|---:|
| Direct standalone xTB log and parameter evidence | 7,174 |
| Direct ORCA log and input evidence | 1,230 |
| Reconciled historical completed trajectory frame | 578 |
| Provenance review | 0 |
| Total selected | 8,982 |

For historical completed frames, convergence and execution
evidence were reconciled with the recovered geometry and
documented production records.

The final geometry, available reference topology, relevant
calculation outputs, QC records and provenance metadata were
copied to `dataset/xtb/`. SHA256 checksums were generated and
verified before release.

The original production directories were retained unchanged.
No further xTB recovery was performed for the frozen release.

The release contains one selected geometry per peptide.
A fully harmonized atom-level topology representation and
electronic feature dataset remain separate downstream tasks.

Primary reproducibility records:

- `src/qm/xTB_DFT_production/scripts/export_final_dataset.py`
- `artifacts/qm_global/final_xtb_release_v1/`
- `dataset/xtb/manifest.csv`
- `dataset/xtb/SHA256SUMS`

The large dataset files are retained on HPC storage and excluded
from Git. The release manifest and checksum inventories are
version-controlled.

## S8.5. Density-functional theory: r²SCAN-3c workflow

The final xTB dataset was used as the molecular input population
for a dedicated DFT single-point production workflow.

Earlier r²SCAN-3c optimization scripts and benchmark calculations
were retained as development records. The production protocol
does not perform additional geometry optimization.

### S8.5.1. Electronic-structure method

DFT production calculations use ORCA 6.1.1 and the composite
r²SCAN-3c method with its modified def2-mTZVPP basis,
D4 dispersion correction and geometrical counterpoise correction
(gCP).

A conductor-like polarizable continuum model, CPCM(Water),
represents aqueous solvation.

The production input keywords are:

`! r2SCAN-3c TightSCF CPCM(Water) SP`

The molecular charge and spin multiplicity are obtained from
the validated xTB release manifest. No independent alteration
of the molecular geometry or protonation state is introduced.

The method is described in Grimme S, Hansen A, Ehlert S,
Mewes J-M. J Chem Phys. 2021;154:064103.
doi: 10.1063/5.0040021.

### S8.5.2. Production manifest and computational resources

The frozen DFT production manifest contains 8,982 peptides,
with atom counts ranging from 24 to 2,016.

Computational resources were assigned according to molecular
atom count:

| Tier | Atoms | Peptides | MPI ranks | RAM (GiB) | Walltime |
|---|---:|---:|---:|---:|---:|
| S | <=250 | 2,675 | 8 | 32 | 2 h |
| M | 251–450 | 4,871 | 16 | 64 | 4 h |
| L | 451–650 | 1,072 | 16 | 96 | 8 h |
| XL | 651–1,000 | 334 | 16 | 128 | 12 h |
| XXL | >1,000 | 30 | 16 | 200 | 24 h |
| Total | | 8,982 | | | |

These allocations define the initial production configuration;
resource requirements of the larger tiers remain subject to
evaluation.

ORCA MaxCore was assigned using approximately 75% of the
requested memory divided by the number of MPI ranks.

Production calculations are executed on the IBU pibu_el8
partition using job-specific local scratch storage. Relevant
outputs are copied to the central dataset after calculation.

### S8.5.3. Calculation acceptance and provenance

Each production task verifies the DFT manifest checksum,
parent xTB manifest checksum, molecular atom count and input
geometry SHA256 checksum before calculation.

The automated single-point acceptance criteria include:

- Successful ORCA process termination.
- Explicit SCF convergence evidence.
- Normal ORCA termination.
- Finite final single-point energy.
- Nonempty GBW wavefunction file.
- Unchanged input geometry checksum.
- Verified output-copy checksums.

An internal timeout is configured 15 minutes before the
allocated production walltime to allow output preservation.

Successful calculations receive a DFT_SP_PASS status and
a `_DFT_COMPLETE` marker. Unsuccessful calculations retain
available diagnostic records and receive a DFT_SP_REVIEW
status when the runner completes its failure-handling procedure.

Each calculation attempt is stored separately to preserve
the original execution history.

The automated production acceptance criteria do not constitute
a complete electronic-feature validation or independent
wavefunction stability assessment.

### S8.5.4. Initial production status (8 December 2026)

The first S-tier production array, Slurm job 21908315,
comprised 2,675 calculations.

The concurrency limit was initially 16 tasks and was increased
to 100 tasks after an initial execution and storage review.

At completion, Slurm reported:

| Execution status | Count |
|---|---:|
| COMPLETED | 2,616 |
| FAILED | 59 |
| Total | 2,675 |

The initial successful execution rate was 97.79%.

Internal timeout was established for the inspected failed
calculation DBAASPR_1565, which had already reached SCF
convergence before termination. The complete failure
classification and final output audit remain pending.

The remaining resource tiers, recovery calculations and
electronic descriptor extraction are not yet reported as
completed.

Primary reproducibility records:

- `src/qm/xTB_DFT_production/scripts/prepare_dft_production.py`
- `src/qm/xTB_DFT_production/scripts/run_dft_single_point.py`
- `src/qm/xTB_DFT_production/manifests/dft_production_manifest.csv`
- `slurm/qm_dft_single_point_array.sh`
- `dataset/dft/outputs/`

## S8.6. Frontier orbitals, electronic descriptors and cube representations

Test scripts exist for **ORCA frontier-orbital cube-file generation** and for **xTB frontier-orbital visualization / postprocessing**, including exploratory calls to **Multiwfn**. These are evidence of method exploration, not evidence that orbitals and orbital densities have been calculated for the full structural cohort.

Potential outputs include HOMO/LUMO energies, energy gaps, orbital coefficients or derived spatial features, atomic partial charges, and molecular dipole moments where available. HOMO and LUMO energies are **whole-molecule** quantities. To construct an orbital-aware atomic GNN, a reproducible atom- or spatially-resolved feature extraction must be defined (e.g. a clearly specified orbital population or grid-derived quantity), with the representation method, numerical grid and orbital identities controlled across peptides.

**Verification pending:** Actual cube-production method and software version; whether files were generated by ORCA or standalone xTB/Multiwfn; orbital normalization, spin convention, energy units, grid spacing/extent, feature-extraction algorithm and the number of successful samples.

## S8.7. Vibrational analysis

A separate vibration-based molecular representation is planned. Harmonic vibrational analysis, when completed, could provide normal-mode frequencies and displacement eigenvectors, together with IR intensities where computed. Normal modes require consistent atom mappings, units and treatment of translational/rotational degrees of freedom. Mode ordering cannot be assumed to correspond across chemically distinct peptides. Negative/imaginary frequencies may signal non-minimum stationary points or numerical artefacts, and must be investigated before their use as features.

**No production vibrational-frequency dataset or frequency-analysis protocol is reported as completed as of this document version.** Geometry-optimization scripts alone do not establish that analytic or numerical frequencies were calculated.

## S8.8. Calculation status, failure analysis and structural quality assurance

Quantum-chemical results will be evaluated at several levels rather than classified solely by scheduler exit codes:

1. **Input integrity:** source structure and peptide ID, molecular composition, chemically supported connectivity, protonation/charge, spin state, and consistency of prepared molecular coordinates.
2. **Execution:** whether the assigned calculation started and reached normal software termination within Slurm resource limits.
3. **Numerical convergence:** method-specific SCF/optimization convergence, warning messages, stability and acceptable final geometry.
4. **Chemical integrity:** unexpected fragmentation, bond breaks, stereochemical changes, atom count/order inconsistencies, unexplained close contacts or unrealistic distances.
5. **Feature completeness:** presence, validity and units of all descriptors required by a specific downstream GNN.
6. **Provenance:** exact program/input, output file, checkpoint, Slurm array ID, retry status and log location.

Timeout and memory-related failures are computational failure categories and must not be conflated with chemical non-convergence. The final analysis will distinguish initial success, successful retried calculations and permanently unavailable features. Quantum-chemical model comparisons will use matched peptide–species MIC observations when computational coverage differs from the AF3-GNN cohort.

## S8.9. Method-parameter register to complete from original input files

| Parameter | Currently supported information | Verification source |
|---|---|---|
| Visualization software | UCSF ChimeraX; Avogadro | App version/build and figure provenance |
| Quantum-chemical executables | Stand-alone xTB and ORCA-oriented scripts; ORCA-native xTB recovery | Job command / `.inp` / program banner |
| Semiempirical Hamiltonian | GFN2-xTB verified for the audited AMD and ORCA recovery workflows; other branches require input-level verification | Actual xTB command or ORCA keyword/output |
| xTB orbital basis | Conventional independent DFT Gaussian basis **not applicable** | xTB Hamiltonian documentation |
| DFT model chemistry | r²SCAN-3c single-point production | Executed ORCA `.inp` and `.out` |
| r²SCAN-3c composite basis | **def2-mTZVPP**, intrinsic to standard r²SCAN-3c | Official ORCA composite-method manual |
| r²SCAN-3c corrections | **D4** dispersion and **gCP**, intrinsic to standard method | ORCA manual and actual run banner |
| Solvent and environment | ALPB(water) confirmed for documented GFN2 recovery branches; other branches require verification | `.inp`, `.out`, preparation scripts |
| Total charge / multiplicity | **Must be verified per peptide** | Generated molecule/input and original chemistry |
| SCF/optimization thresholds | Selected AMD: `--opt tight`; original ORCA recovery: `L-Opt LooseOpt`, `MaxIter 1800`; other settings require verification | `.inp`/`.out` and run scripts |
| DFT/frequency/orbital success counts | S-tier: 2,616 completed, 59 failed; final feature QC pending | Output parsers and peptide-level status manifest |
| xTB success counts | Final release: 8,982 selected chemistry-QC- and provenance-passing peptides | Input/output QC and collector results |
| Hardware allocation for QM | IBU `pibu_el8` 8 CPUs per task for array `19516671` | Slurm `sacct`, batch scripts and node logs |

**Interpretation:** This parameter register combines the original 12 October workflow snapshot with the independently audited recovery evidence frozen on **31 October 2026**. Exact program versions, method switches, convergence settings and final success numbers must be incorporated from source inputs and execution logs before it can serve as the final quantitative-chemistry methods record.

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
| Avogadro and ChimeraX version and visualization/editing history | Application version reports and project notes |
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

**Release update (8 December 2026).** Global xTB chemistry QC,
final conformer selection and dataset v1 export are complete.
The DFT single-point production manifest is frozen and the
initial S-tier array has completed. Final electronic-feature
validation, remaining DFT tiers and recovery calculations,
harmonized graph construction and definitive model evaluation
remain outstanding.
