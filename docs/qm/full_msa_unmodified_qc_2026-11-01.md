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

---

## Addendum: Full-MSA recovery consolidation (2026-11-03)

This addendum supersedes the recovery-status counts
reported in the historical sections above. Those
sections are preserved to document the chronology.

### Final unmodified cohort inventory

The original Full-MSA cohort contains 1,482 peptides.
The unmodified disulfide preparation cohort contains
1,022 peptides.

| Source | Unique peptides | Chemistry QC |
| --- | ---: | --- |
| Original clash-screen-clean | 942 | PASS |
| Severe-clash recovery | 30 | PASS |
| AF3-terminal recovery | 3 | PASS |
| Contact41 relaxation | 41 | PASS |
| Isolated OXT recovery | 1 | PASS |
| Unresolved severe-clash cases | 5 | HOLD |
| Total | 1,022 | 1,017 PASS |

Consolidated status:

- Independent chemistry QC PASS: 1,017 / 1,022
- Full preparation PASS: 1,012 / 1,022
- Chemistry PASS, preparation displacement REVIEW: 5
- Severe-clash HOLD: 5
- Automatic conformer selections: 0
- xTB release: NO for all entries

### Severe-clash recovery

Thirty severe-clash peptides each have three
independently chemistry-QC-validated conformers.

The three AF3-terminal recovery peptides also have
three chemically validated conformers each.

No conformer has been selected for xTB production.

Five severe-clash structures remain unresolved:

- DBAASPR_4111
- DBAASPR_8050
- DBAASPS_1580
- DBAASPS_24207
- DBAASPS_4296

These retain their HOLD status. Previously generated
provisional structures are not production-ready.

### AF3-terminal recovery

The three originally unprepared AF3-terminal cases
were reconstructed using disulfide-aware torsions,
hydrogen completion and restrained OpenMM relaxation.

- DBAASPR_1669: chemistry PASS, SG-displacement REVIEW
- DBAASPS_1626: chemistry PASS, preparation PASS
- DBAASPS_1627: chemistry PASS, preparation PASS

All nine conformers passed independent chemistry QC.

### Contact41 recovery

All 41 contact-review peptides passed OpenMM
force-field preflight.

Restrained OpenMM relaxation resolved the original
short nonbonded heavy-atom contacts.

Independent chemistry QC: 41/41 PASS.

Preparation PASS: 37.
Preparation displacement REVIEW: 4.

Remaining reviews:

- DBAASPR_1673
- DBAASPR_3719
- DBAASPR_3721
- DBAASPS_5855

Together with DBAASPR_1669, this produces five
chemistry-valid but preparation-review peptides.

### Targeted OXT recovery

Peptide: DBAASPS_16574
Task: 657

Original C-OXT distance: 0.766 Angstrom.
Reconstructed C-OXT distance: 1.250 Angstrom.

Following restrained OpenMM relaxation and
independent QC:

- Final C-OXT: 1.2485 Angstrom
- Final O-OXT: 2.1855 Angstrom
- Minimum nonbonded heavy-atom distance: 2.703 Angstrom
- Maximum CA displacement: 0.3117 Angstrom
- Maximum SG displacement: 0.2200 Angstrom
- Chemistry QC: PASS
- Preparation QC: PASS

The repair preserved all original AF3 heavy-atom
coordinates other than the reconstructed OXT during
initial structure generation.

### Consolidated provenance

The following six independent QC reports were
reconciled using one row per unique peptide:

1. full_msa_unmodified_independent_qc_v1.csv
2. full_msa_severe_relaxed_independent_qc_v2.csv
3. full_msa_screen27_relaxed_independent_qc_v1.csv
4. full_msa_af3_terminal3_independent_qc_v1.csv
5. full_msa_contact41_relaxed_independent_qc_v1.csv
6. full_msa_oxt16574_independent_qc_v1.csv

All are stored under artifacts/qm_full_msa/.

The consolidated audit report is:

artifacts/qm_full_msa/full_msa_unmodified_consolidated_qc_v1.csv

SHA256:
f5ea6ecfc4d3910ad684ed1c0e560c41e1714747ca3a78fc6b60e33f603ba9af

Consolidation SLURM job: 20947758.
State: COMPLETED.
Exit code: 0:0.

The consolidated report contains 1,022 unique
peptide records, with structure paths, SHA256
checksums, recovery provenance, preparation statuses
and all validated conformer references.

### Reproducibility and limitations

Original AF3 structures and frozen source reports
were not overwritten.

No xTB calculation was started by these recovery,
chemistry-QC or consolidation stages.

All xTB release flags remain NO.

Passing computational geometry and force-field QC
does not establish experimental structure accuracy,
global conformational optimality or antimicrobial
activity.

The 150 terminally modified Full-MSA peptides remain
a separate preparation cohort.

Outstanding work:

1. Review five unresolved severe-clash cases.
2. Resolve or explicitly disposition five preparation
   displacement reviews.
3. Prepare the 150 terminally modified peptides.
4. Define conformer selection and xTB release criteria.
