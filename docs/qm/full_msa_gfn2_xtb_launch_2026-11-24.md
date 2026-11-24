# Full-MSA GFN2-xTB Production

Date: 2026-11-24

## Scope

Original Full-MSA dataset: 1482 peptides.
Current preparation cohorts: 1172 peptides.

Frozen candidate manifest:
artifacts/qm_full_msa/full_msa_xtb_candidate_manifest_v1.csv

Manifest SHA256:
74a1e99b4ea8204eed7093d2976fc265052480fa3f436887e21c9658fc592570

## Candidate inventory

- 980 unmodified single-conformer inputs
- 96 unmodified multiconformer inputs (32 x 3)
- 132 terminal-modified original QC-PASS inputs
- 17 terminal-modified recovered QC-PASS inputs

Total: 1225 xTB candidates.
Unique peptides: 1161.

Excluded from production:
- 5 preparation reviews
- 5 unresolved severe-structure holds
- 1 PEG 5000 chemistry hold

## Method

GFN2-xTB with ALPB water.
Tight geometry optimization.

Charges and spin multiplicities are taken from the
frozen candidate manifest.

Technical convergence is assessed separately from
independent post-xTB chemistry QC.

## Pilot

SLURM script:
slurm/qm_full_msa_xtb_gfn2_v1.sh

Job: 21739785

Pilot tasks:
87, 88, 89, 168, 400, 998, 1052, 1081

Results:
- 7 xTB converged, chemistry QC pending
- 1 failed: task 168, DBAASPR_19161, xTB exit -11

## Production

SLURM script:
slurm/qm_full_msa_xtb_gfn2_production_v1.sh

1217 remaining candidate tasks.
The eight previously attempted pilot tasks are excluded.

Configured maximum concurrency: 16.
CPUs per task: 4.
Memory per task: 24 GB.
Walltime: 8 hours.
Internal xTB timeout: 27000 seconds.

Production outcomes are not yet recorded in this document.

## Next steps

1. Collect technical xTB results.
2. Diagnose failed or timed-out calculations.
3. Run independent post-xTB chemistry QC.
4. Select the lowest-energy chemically valid conformer
   for each of the 32 multiconformer peptides.
5. Freeze the final QM structure and descriptor manifest.

No xTB calculation is automatically chemistry-QC released.
