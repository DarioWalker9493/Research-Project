# Full-MSA terminal peptide preparation and independent QC

Date: 2026-11-23

## Cohort

150 terminally modified Full-MSA peptides.

Terminal chemistry:
- NONE / AMD: 130
- ACT / AMD: 9
- C16 / AMD: 6
- FMOC / AMD: 2
- PEG 5000 / AMD: 1
- ACT / NONE: 1
- C14 / NONE: 1

## Preparation

Pilot SLURM job: 21647396
Full preparation SLURM job: 21648109

149 structures prepared.
One PEG 5000 peptide, DBAASPR_16474, held because
its atomistic polymer structure is not uniquely defined.

Task 62, DBAASPS_16899, initially failed due to
a C-OXT distance of 1.1384 Angstrom.

Targeted v2 preparation completed locally.
The resulting structure remains a geometry review.

Original preparation outputs and previous failure
diagnostics are retained.

## Independent chemistry QC

Report:
artifacts/qm_full_msa/full_msa_terminal150_independent_qc_v1.csv

Results:
- QC_PASS_NOT_XTB_RELEASED: 132
- GEOMETRY_REVIEW: 17
- CHEMISTRY_HOLD: 1
- Total: 150

All 150 inventory entries were evaluated.
No missing preparation metadata or integrity problems
were found in the preceding global preparation audit.

## Outstanding work

Investigate and recover the 17 geometry-review cases.
Preserve original geometries and QC evidence.

PEG 5000 remains excluded from atomistic QM preparation.

No xTB or DFT calculations were performed.
No xTB release has been granted.
