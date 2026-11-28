# Full-MSA ORCA Native GFN2-xTB Recovery v1

## Original production

Original SLURM job: 21739840

Method:
- ORCA 6.1.1 Native-GFN2-xTB
- ALPB(Water)
- TightOpt

Original candidate count: 1225

## Original production results

- 320 technically converged, chemistry QC pending
- 882 interrupted STARTED records
- 14 NOT_RUN records
- 9 ORCA_FAIL_OR_REVIEW records

The original array recorded 893 TIMEOUT tasks,
14 NODE_FAIL tasks and 8 FAILED tasks.

The original SLURM walltime was 3 hours.

## Recovery v1

SLURM job: 21787983

Eligible candidates: 896

Restart geometry sources:
- 878 from orca.xyz
- 4 from orca_trj.xyz
- 14 from original inputs

Nine original failures are reserved for separate review.

## Recovery configuration

- ORCA Native-GFN2-xTB
- ALPB(Water)
- TightOpt
- 24-hour SLURM walltime
- 4 MPI ranks
- 64 GB requested memory
- Maximum concurrency initially 12

Recovery outputs are stored separately.

Original production results and restart geometries
must remain unchanged.

## Remaining work

1. Collect recovery results.
2. Consolidate remaining failed calculations.
3. Perform targeted recovery v2 where needed.
4. Run independent post-optimization chemistry QC.
5. Select chemically valid conformers by final energy.
6. Freeze the final Full-MSA QM manifest.

No automatic chemistry release or conformer selection.
