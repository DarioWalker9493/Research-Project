# Supplement: Full-MSA Molecular Preparation

## Cohort definition

The original Full-MSA structural group comprised 1,482
peptides.

The chemically restricted preparation inventory contained
1,172 peptides:

- 1,022 unmodified peptides.
- 150 terminally modified peptides.

Preparation inventory membership, technical preparation
success and final quantum-chemical release are treated
as distinct classifications.

## Unmodified peptide preparation

The initial preparation cohort contained 1,022 peptides.

The initial geometry screen identified:

- 942 clash-screen-clean structures.
- 41 contact-review structures.
- 38 severe-structure-review cases.
- One isolated terminal OXT defect.

The initial nonbonded heavy-atom screening thresholds
were 1.6 angstrom for severe clashes and 2.0 angstrom
for contact review.

These thresholds belong to the historical preparation
screen, not to the later global post-xTB chemistry QC.

All 942 clash-screen-clean structures passed the
independent chemistry-QC workflow.

## Disulfide-aware torsional recovery

Severe-clash recovery employed torsional rotations around
graph-bridge bonds to avoid breaking covalently closed
disulfide-connected cycles.

Alternative conformers were screened for covalent
geometry, nonbonded contacts, stereochemistry and
annotated disulfide connectivity.

The screened conformers underwent two-stage restrained
OpenMM minimization using AMBER14-all and implicit
GBN2 solvent.

The documented positional restraint strengths were
2,000 and 300 kJ/mol/nm^2.

A three-peptide pilot produced nine independently
validated recovered conformers.

The first independent QC implementation identified
force discrepancies resulting from rounded PDB
coordinates. The subsequent independent audit used
high-precision XYZ coordinates and resolved the
precision discrepancy.

The original QC failure record was retained.

A further 27 peptides yielded 81 independently
validated recovered conformers.

## Additional unmodified recovery

Three initially unprepared AF3-terminal cases were
reconstructed using disulfide-aware torsions, hydrogen
completion and restrained OpenMM relaxation.

All nine generated conformers passed independent
chemistry QC.

All 41 contact-review peptides passed independent
chemistry QC after restrained relaxation.

Four of these contact-recovery structures retained
preparation-displacement reviews.

Together with DBAASPR_1669, five peptides therefore
had chemistry-valid conformers but unresolved
preparation-displacement reviews.

For DBAASPS_16574, an isolated terminal OXT defect
was reconstructed.

The original C-OXT distance of 0.766 angstrom was
corrected to approximately 1.25 angstrom.

After restrained relaxation, the final C-OXT distance
was 1.2485 angstrom, and the structure passed the
independent chemistry and preparation QC.

## Consolidated unmodified cohort

| Source | Peptides |
|---|---:|
| Original clash-screen-clean | 942 |
| Severe-clash recovery | 30 |
| AF3-terminal recovery | 3 |
| Contact41 recovery | 41 |
| Isolated OXT recovery | 1 |
| Unresolved severe-structure cases | 5 |
| Total | 1,022 |

Independent chemistry QC: 1,017 peptides passed.

Preparation QC: 1,012 peptides passed.

Five chemistry-valid preparation-displacement reviews
and five unresolved severe-structure cases were withheld.

## Terminally modified Full-MSA peptides

The separate terminal-modification cohort contained
150 peptides.

| N-terminus | C-terminus | Peptides |
|---|---|---:|
| NONE | AMD | 130 |
| ACT | AMD | 9 |
| C16 | AMD | 6 |
| FMOC | AMD | 2 |
| PEG 5000 | AMD | 1 |
| ACT | NONE | 1 |
| C14 | NONE | 1 |

DBAASPR_16474 was withheld because the PEG 5000
annotation did not uniquely define an atomistic polymer
structure.

The initial independent preparation QC identified
132 passing structures, 17 geometry reviews and
one chemistry hold.

The Terminal17 recovery combined disulfide-aware
torsions, alternative conformers, restrained OpenMM
minimization and terminal-group reconstruction.

The initial recovery implementation revealed an
OpenMM coordinate-interface issue and excessive
backbone deformation in selected candidates.

Version 2 corrected the coordinate interface without
loosening the established geometry acceptance criteria.

The pilot recovered DBAASPS_16899, and the subsequent
production array recovered the remaining 16 peptides.

All 149 atomistically defined terminal peptides
subsequently passed independent preparation chemistry QC.

The PEG 5000 peptide remained withheld.

## Frozen xTB input population

The released production manifest included:

| Input group | Candidates |
|---|---:|
| Unmodified single-conformer inputs | 980 |
| Unmodified multiconformer inputs | 96 |
| Original terminal-modified QC passes | 132 |
| Recovered terminal-modified QC passes | 17 |
| Total | 1,225 |

Thirty-two unmodified peptides contributed three
candidate conformers each.

The final production-input population therefore
comprised 1,161 unique peptides and 1,225 candidates.

These preparation-level decisions did not constitute
final post-optimization chemistry acceptance.

## Primary preparation documentation

- docs/qm/full_msa_unmodified_qc_2026-11-01.md
- docs/qm/full_msa_terminal150_2026-11-23.md
- docs/qm/full_msa_gfn2_xtb_launch_2026-11-24.md
- artifacts/qm_full_msa/

Original preparation records and their checksums remain
the primary evidence for individual molecular structures.
