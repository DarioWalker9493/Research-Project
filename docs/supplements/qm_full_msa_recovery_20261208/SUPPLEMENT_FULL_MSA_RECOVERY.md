# Supplement: Full-MSA xTB Production and Recovery

## Original production

The frozen production population comprised 1,225
candidate conformers from 1,161 unique peptides.

The original standalone workflow used GFN2-xTB with
ALPB water and tight geometry optimization.

The subsequent ORCA-native workflow used ORCA 6.1.1,
Native-GFN2-xTB, ALPB(Water) and TightOpt.

The original ORCA production inventory documented
320 technically converged candidates, 882 interrupted
STARTED records, 14 NOT_RUN records and nine
ORCA_FAIL_OR_REVIEW records.

Technical calculation success remained separate from
independent post-optimization chemistry QC.

## Recovery v1 and v2: interrupted calculations

Recovery v1 targeted 896 interrupted or unstarted
candidate calculations.

Restart geometries were obtained from:

- 878 available orca.xyz geometries.
- Four orca_trj.xyz trajectories.
- Fourteen original preparation inputs.

The documented v1 configuration used four MPI ranks,
64 GB requested memory, TightOpt and a 24-hour
SLURM walltime.

Recovery v2 continued interrupted v1 calculations
from available geometries.

## Recovery v3: electronic convergence

The v3 workflow targeted 84 audited SCF-related
cases using ORCA Native-GFN2-xTB.

The documented input configuration included
VerySlowConv, UseXTBMixer=false, SCF MaxIter 500
and geometry MaxIter 1800.

No additional successful final geometries were
established by this stage in the frozen production audit.

## Recovery v4: Cartesian geometry optimization

Three geometry-related cases were investigated using
Cartesian TightOpt recovery.

Two additional candidate geometries achieved documented
production success.

## Recovery v5: standalone SCF recovery

The standalone GFN2-xTB implementation was investigated
for the 84-case electronic-convergence recovery cohort.

The method included modified Broyden mixing.

No additional final production successes were
recorded for this stage.

## Recovery v6.1 and v6.2

Version 6.1 investigated targeted geometric restarts
from previously interrupted optimization trajectories.

Version 6.2 investigated targeted SCF warmstart and
recovery strategies.

The frozen global inventory recorded 11 additional
successful candidates for v6.1 and one for v6.2.

## Recovery v6.3: GFN0-assisted recovery

The v6.3 workflow investigated GFN0 gas-phase
preoptimization followed by GFN2 electronic recovery.

The documented strategy used a GFN2 electronic
temperature of 1,500 K for the intermediate recovery
stage, followed by a 300 K GFN2 tight optimization
with ALPB water.

No final production successes were recorded.

## Recovery v6.4: GFN-FF-assisted recovery

GFN-FF preoptimization was investigated as an
alternative to GFN0.

The workflow subsequently applied a GFN2
1,500 K single-point stage and a 300 K
GFN2 tight optimization.

No additional successful final candidate geometries
were established by the frozen production audit.

GFN0 and GFN-FF intermediates were not treated as
interchangeable with accepted final GFN2-xTB geometries.

## Recovery v7.1

The v7.1 workflow targeted 131 remaining candidates.

The strategy combined new or previously available
GFN-FF geometries with ORCA Native-GFN2-xTB
LooseOpt and TightOpt stages.

The intended intermediate LooseOpt success was not
automatically accepted as final chemistry release.

The frozen production inventory recorded no final
successes for this version.

## Recovery v7.1.1: FIRE and LooseOpt

The subsequent workflow introduced GFN-FF/FIRE
relaxation, independent geometry checks and ORCA
Native-GFN2-xTB LooseOpt.

TightOpt was deliberately omitted from this recovery
version.

Twenty-three additional candidates achieved documented
production success.

## Recovery v7.2: targeted final recovery

The last targeted recovery workflow differentiated
three strategies:

- Direct ORCA LooseOpt.
- GFN-FF/FIRE recovery followed by ORCA LooseOpt.
- FIRE resume followed by ORCA LooseOpt.

The source manifest preserved the original prepared
geometry, original structure hashes, parent recovery
version, parent results, restart geometries and
recovery implementation hashes.

Forty-three additional successful candidate geometries
were recorded.

LooseOpt production success was subsequently assessed
by the same final chemistry and provenance workflow.

## Frozen production results

| Stage | Manifest cases | Successful cases | New successful cases |
|---|---:|---:|---:|
| ORIGINAL_XTB | 1225 | 12 | 12 |
| ORIGINAL_ORCA | 1225 | 320 | 313 |
| V1 | 896 | 626 | 622 |
| V2 | 192 | 72 | 72 |
| V3 | 84 | 0 | 0 |
| V4 | 3 | 2 | 2 |
| V5 | 84 | 0 | 0 |
| V6.1 | 72 | 11 | 11 |
| V6.2 | 49 | 1 | 1 |
| V6.3 | 84 | 0 | 0 |
| V6.4 | 84 | 0 | 0 |
| V7.1 | 131 | 0 | 0 |
| V7.1.1 | 131 | 23 | 23 |
| V7.2 | 72 | 43 | 43 |

The successful-candidate counts are not additive across
all versions because individual cases could succeed in
more than one implementation or recovery stage.

After deduplication, the final technical inventory
contained 1,099 successful candidates, representing
1,035 unique peptides.

The remaining 126 candidate cases and 126 peptides
had no documented production success in the frozen
global inventory.

## Global chemistry QC and final release

The final dataset release was determined by the global
AF3 screening, opened-cycle exclusion, chemistry-QC,
conformer-selection and provenance procedures.

Production successes alone did not establish inclusion
in the final xTB dataset.

The complete peptide-level register contains all
1,482 original Full-MSA peptide identifiers, including
peptides outside the final preparation or production
population.

The candidate register contains all 1,225 original
production candidates.

The candidate history records membership in each
historical recovery manifest, any locally available
result.json record and the frozen production-success
evidence.

An absent local result.json file is not interpreted
as proof that a calculation was never executed.

The frozen success columns are based on the global
production audit. Locally observed result statuses
are additional execution evidence and do not override
the frozen audit.

Individual repeated SLURM submissions within the same
recovery version are not necessarily recoverable from
the surviving result.json files.

## Scientific limitations

The workflow establishes computationally screened
molecular geometries, not experimental conformations,
global minimum-energy structures or membrane-bound
structures.

The final release includes geometries obtained using
different documented optimization and recovery
protocols, including accepted LooseOpt recovery
geometries.

The effect of these protocol differences on downstream
electronic descriptors and predictive modelling remains
a separate analysis question.
