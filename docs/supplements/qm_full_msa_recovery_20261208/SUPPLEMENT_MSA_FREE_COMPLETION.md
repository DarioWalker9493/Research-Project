# Supplement: Final MSA-free Recovery

Evidence cutoff: frozen global production audit, December 2026.

## Historical starting point

The detailed recovery supplement dated 31 October 2026
contained 1,051 unique historical recovery peptide identifiers.

The original MSA-free production population comprised 8,623
peptides. The historical inventory recorded 8,482 successes,
leaving 141 unresolved peptides.

Subsequent recovery and production reconciliation established
101 additional documented production successes.

The final MSA-free production inventory therefore comprised
8,583 documented successes and 40 unresolved production cases.

Production success is distinct from final chemistry acceptance.

## Remaining recovery groups

| Recovery group | Historical remaining | Production success |
|---|---:|---:|
| act_amd | 6 | 6 |
| amd_only | 28 | 20 |
| exotic | 57 | 35 |
| n_acyl | 8 | 4 |
| unmodified | 42 | 36 |

The peptide-level register preserves the original recovery
category, planned recovery strategy, documented production
sources and subsequent final-release decision.

## Rare terminal chemistry

The original exotic recovery inventory contained 57 peptides.

A chemistry-scope audit retained 43 peptides that were part
of the historical GNN cohort and excluded 14.

The retained cohort contained 23 terminal modification
patterns.

Two additional metal-containing peptides were excluded from
the metal-free atomistic QM preparation scope:

- DBAASPS_17344: ruthenium-containing RuC(O).
- DBAASPS_19265: zinc-containing PcC(O)Zn.

This defined the Exotic41 metal-free cohort.

The preparation of rare terminal modifications required
explicit molecular composition, connectivity, stereochemistry
and protonation definitions rather than treating the chemical
caps as unmodified amino-acid backbone atoms.

## Exotic6 terminal chemistry preparation

Six terminally modified structures were investigated using
chemically explicit preparation and independent QC.

The investigated terminal modifications included benzyl
ester, methyl ester and N-methylamide chemistry.

The independent v2 preparation audit recorded:

- Five independent preparation-QC passes.
- One geometry-review structure permitted for preoptimization.
- No automatic quantum-chemical release.

For DBAASPS_12462, a benzyl-group rotation of 100 degrees
resolved the original cap-related steric contacts.

The resulting minimum cap-related heavy-atom distance was
approximately 2.158 angstrom.

The independently checked methyl-ester structure
DBAASPS_12464 had a minimum nonbonded heavy-atom distance
of approximately 2.511 angstrom.

DBAASPS_3344 retained a nonbonded contact of approximately
1.606 angstrom. The structure was permitted for
preoptimization only, not for final chemistry release.

The original preparation geometries and unsuccessful
intermediate configurations were retained.

## Exotic41 post-optimization chemistry audit

The frozen Exotic41 audit contains 36 original candidate
records, five recovery candidate records and 36 selected
candidate records.

These are candidate-level counts, not necessarily counts
of distinct peptide identifiers.

The audit evaluated molecular connectivity, heavy-atom
bonds, declared stereocenters, optimized geometries and
calculation provenance.

The historical Exotic41 selection was subsequently subjected
to the global dataset-release criteria.

In particular, DBAASPS_24572 was withheld from the final
release because the available source annotation did not
unambiguously specify the rimantadine stereochemistry.

A small computed energy difference between alternative
stereoisomers does not resolve the chemical identity
of the experimentally reported peptide.

## Reproducibility

Primary records are retained under:

- artifacts/qm_xtb_recovery_20261009/
- artifacts/qm_global/global_audit_v1/
- artifacts/qm_global/global_qc_v1/
- artifacts/qm_global/final_xtb_release_v1/

The supplementary CSV files provide the individual
remaining-peptide decisions and exotic candidate histories.

The frozen global production inventory is used for
production-success accounting. It is not an exhaustive
attempt-level log of every historical HPC execution.
