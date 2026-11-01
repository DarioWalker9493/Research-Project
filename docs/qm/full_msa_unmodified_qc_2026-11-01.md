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
