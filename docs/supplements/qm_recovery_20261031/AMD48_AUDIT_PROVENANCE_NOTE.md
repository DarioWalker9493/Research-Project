# AMD48 audit provenance correction

Date: 2026-10-31

The original recovery reconciliation classified 48 selected
AMD geometries as AUDIT_REVIEW (0/48 independently verified).

This was a technical false-negative: normal xTB termination
messages were present in stderr rather than stdout.

The corrected independent audit inspected both streams and
confirmed 48/48 selected geometries as PASS, including checks
of convergence markers, selection records and final XYZ hashes.

The historical 52 candidate attempts are distinct from the
48 independently audited final selections.

The original reconciliation and its results are preserved as
historical evidence. The corrected audit supersedes only the
earlier AMD48 verification statuses.

These findings do not imply that ORCA execution completion
markers constitute independent chemical QC.

Authoritative evidence:
- artifacts/qm_xtb_recovery_20261009/amd48_combined_log_audit_20261031_v1/amd48_final_audit.csv
- artifacts/qm_xtb_recovery_20261009/amd48_combined_log_audit_20261031_v1/summary.json
- docs/supplements/qm_recovery_20261031/RECOVERY_PEPTIDE_REGISTER_1051.csv
