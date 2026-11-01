# Full-MSA Unmodified QM Preparation and QC

Date: 2026-11-01
Project: Species-Aware Antimicrobial Peptide Modelling

## Cohort

Original Full-MSA disulfide cohort: 1,482 peptides.

Unmodified QM preparation cohort: 1,022 peptides.

Preparation integrity:
- PASS: 1,018
- Missing/failed: 4

## Structural Geometry Audit

All 1,022 structures were screened for nonbonded
heavy-atom contacts.

| Category | Peptides |
| --- | ---: |
| PENDING_FULL_CHEMISTRY_QC | 942 |
| CONTACT_REVIEW | 41 |
| STRUCTURE_REVIEW | 38 |
| TERMINAL_OXT_REVIEW | 1 |
| Total | 1,022 |

Screening thresholds:
- Severe clash: nonbonded distance < 1.6 Angstrom
- Contact review: distance < 2.0 Angstrom

The provenance audit found that all 38 severe-clash
cases and all 41 contact-review cases already showed
corresponding geometric problems in the original AF3
structures.

One additional peptide has an isolated terminal
OXT geometry defect.

These screening categories do not establish
experimental structure validity.

## Independent Chemistry QC

The 942 clash-screen-clean preparations underwent
independent chemistry QC using:

- qc_full_msa_unmodified_prepared_v1.py
- run_full_msa_unmodified_independent_qc_v1.py

Results:

- Expected: 942
- Checked: 942
- PASS: 942
- REVIEW: 0

No xTB calculations were performed in this stage.

## Frozen QC Reports

Clash provenance:

artifacts/qm_full_msa/full_msa_unmodified_clash_provenance_v1.csv

SHA256:
1cfc4fe629e12a30edc8630ba5872acb5bbfe38f96e55d5087e12e77d7d6d2c8

Independent chemistry QC:

artifacts/qm_full_msa/full_msa_unmodified_independent_qc_v1.csv

SHA256:
a0d68f4e26308c50b874ff80b28548ef65c3a4e022461d7c08b938ea675647e7

## Recovery Plan

Preserve all original AF3 and prepared geometries.

Review the 38 severe-clash cases using a
disulfide-aware conformer recovery approach.

Independently assess the 41 contact-review cases.

Handle the isolated OXT geometry failure separately.

Preserve:
- Annotated disulfide connectivity
- Covalent molecular topology
- Amino-acid stereochemistry
- Original sequence and terminal chemistry

All recovered geometries require independent
chemistry and geometry QC before xTB release.

## GNN Considerations

The 80 structural review peptides were present
in the selected MIC data for the AF3-GNN pipeline.

Membership in the actual graph archives and model
training remains to be independently verified.

Original model results and dataset splits must
remain reproducible.

## Deferred Work

150 terminally modified Full-MSA peptides require
their own structure preparation and QC.

They remain separate from this unmodified cohort.

## Severe-Clash Recovery - Results

### Methodology

The 38 severe-clash peptides were investigated using
disulfide-aware conformational recovery.

Rotations were restricted to graph-bridge torsion axes
to preserve covalent disulfide-connected cycles.

Candidate conformers were screened for terminal
overlaps, nonbonded clashes, covalent bond geometry,
disulfide connectivity and stereochemistry.

Three candidates per successfully screened peptide
were subjected to two-stage restrained OpenMM
minimization using AMBER14-all and implicit GBN2
solvent, with positional restraint strengths of
2000 and 300 kJ/mol/nm^2.

### Three-Peptide Pilot

Three peptides representing one, two and three
disulfide bridges were examined.

- Generated conformers: 9
- OpenMM relaxation screen PASS: 9
- Independent chemistry QC v2 PASS: 9
- REVIEW: 0

The initial independent QC v1 returned nine REVIEW
outcomes due to force evaluation from rounded PDB
coordinates.

A separate precision diagnostic confirmed that
high-precision XYZ coordinates reproduce the recorded
OpenMM forces. The original failed QC report was
preserved as part of the audit trail.

### Recovery of Additional Peptides

Of 32 additional prepared severe-clash peptides:

- 27 yielded suitable torsion-screen candidates
- 5 yielded no candidates in the tested grid
- 0 had input-review errors

For the 27 successful peptides:

- Generated conformers: 81
- OpenMM relaxation screen PASS: 81
- Independent chemistry QC PASS: 81
- REVIEW: 0

### Consolidated Results

| Category | Peptides | Validated conformers |
| --- | ---: | ---: |
| Recovery pilot | 3 | 9 |
| Additional recovery | 27 | 81 |
| No torsion-grid candidates | 5 | 0 |
| Original preparation failures | 3 | 0 |
| Total | 38 | 90 |

Thirty of the 38 severe-clash peptides have passed
the implemented recovery and independent QC workflow.

### Frozen Recovery Reports

All reports are under `artifacts/qm_full_msa/`.

Recovery plan v1:
`full_msa_severe_recovery_plan_v1.csv`

SHA256:
`0c16316d11379c23669f0fbe4c74e70bba65a32883bd255b9d36f9f0ad44b580`

Pilot independent QC v1 (9 REVIEW):
`full_msa_severe_relaxed_independent_qc_v1.csv`

SHA256:
`f7ad90e68bd21fc7569f401965a1e0994ad57779c175e6f31f09c64275280ad0`

Pilot independent QC v2 (9 PASS):
`full_msa_severe_relaxed_independent_qc_v2.csv`

SHA256:
`cbb3a909fda08f22ac61ac3823a3eb58522deabae058af37d9474e672b702d9d`

Remaining-32 torsion screen:
`full_msa_remaining32_torsion_screen_v1.csv`

SHA256:
`2920da7e11cceb5b452606c3a9f343526815d88521a8a933680eb509f4d6a61f`

Screen-27 independent QC (81 PASS):
`full_msa_screen27_relaxed_independent_qc_v1.csv`

SHA256:
`8103a3d6e2716acc835ef9e885aa382ef57bfa362bd539f3f40d07b968eb3aad`

### Limitations and Outstanding Work

Passing these geometry and chemistry checks does not
establish experimental correctness, global energy
optimality or biological relevance.

No recovered conformer has been released for xTB.

Remaining severe-clash cases:
- DBAASPR_4111
- DBAASPR_8050
- DBAASPS_1580
- DBAASPS_24207
- DBAASPS_4296
- DBAASPR_1669
- DBAASPS_1626
- DBAASPS_1627

The separate 41 contact-review cases and isolated
terminal OXT-review case remain to be evaluated.

Further recovery and independent QC results will be
appended to this document.
