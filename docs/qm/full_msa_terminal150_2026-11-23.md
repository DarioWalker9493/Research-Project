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

## Terminal17 recovery results

Date: 2026-11-23

### Original independent QC

- 132 terminal peptide structures passed independent QC.
- 17 structures required geometry recovery.
- 1 PEG 5000 peptide remained on chemistry hold.
- Original preparation data and QC reports were preserved.

### Recovery approach

A common, disulfide-aware recovery workflow was applied
to all 17 geometry-review cases.

The initial version revealed an OpenMM coordinate interface
error and excessive backbone deformation in some candidates.

Version 2 corrected the coordinate interface without
loosening the established geometry acceptance criteria.

Recovery combined:
- Selection of torsions outside covalently closed rings.
- Alternative starting conformers.
- Restrained OpenMM geometry minimization.
- Reconstruction of terminal modifications.
- Chemistry and geometry screening.
- Preservation of original structures and provenance.

### SLURM execution

Version 1 pilot: 21738062.
Version 1 array: 21738215, cancelled.
Version 2 pilot: 21738462.
Version 2 production array: 21738538.

The version 2 pilot recovered DBAASPS_16899.
The production array completed the remaining 16 tasks.

### Final independent QC

Original QC-PASS: 132.
Recovered independent QC-PASS: 17.
Outstanding geometry reviews: 0.
PEG 5000 chemistry hold: 1.

Total atomistically defined, QC-validated structures:
149 of 149.

The recovered structures were checked for:
- Molecular composition and terminal connectivity.
- Disulfide topology.
- C-alpha stereochemistry.
- Covalent bond geometry.
- Nonbonded heavy-atom contacts.
- Source and output file integrity.
- Recovery provenance and backbone deformation.

Final report:
artifacts/qm_full_msa/full_msa_terminal17_recovery_independent_qc_v1.csv

Final report SHA256:
87ed19d2f29cea543fe27d49067913b7164efc80bca05aea4fbb5f99e163a107

### Scientific limitations and next steps

The recoveries represent computationally generated
starting conformers, not experimentally validated structures.

The final audit reuses the established chemistry checker
with additional independent execution and provenance checks.

No xTB or DFT calculations have been executed for this cohort.
No xTB release has yet been granted.

Before xTB, prepare a frozen input-selection manifest that
selects the 132 original QC-PASS structures and the 17
independently validated recovery structures.
