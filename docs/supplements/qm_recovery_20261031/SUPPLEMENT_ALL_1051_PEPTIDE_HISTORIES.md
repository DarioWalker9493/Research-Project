# Supplementary QM recovery histories

**Evidence cutoff:** 31 October 2026.

The 1,051 unique peptide IDs comprise 864 original ORCA-recovery members and 189 historical MSA-free members, with two IDs present in both cohorts.

A completion marker is not independent chemical QC. The historical 141-peptide snapshot is not a current unresolved-peptide count.

## dbaaspn_18514

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaaspn_5449

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaaspn_5507

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaaspn_5514

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaaspr_10049

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_0`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_10049 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0a4b4426819ad4f90efcf2076bf6f7fcfd8d8bfa941d0c9e6e986311ff9082c1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/smoke_frames_v1/completed_frames_19516671_smoke.csv`.

**Indexed scheduler logs:** 9; full paths in the original scheduler-log index.

## dbaaspr_10071

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_673`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_10071 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `756a50bb9e01c9404c856f6d184ecd807c78b718261162970332f2cfbe1bd920` |
| timeout_runs_24h_v1/dbaaspr_10071 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `29a7c35355795d5aa940df61598f56a5e975b8533d21dab94028b5ebda65a746` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaaspr_10182

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_1`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/smoke_frames_v1/completed_frames_19516671_smoke.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_1028

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_2`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_1028 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `102f48df9447398d4e35ec447ed8ed793d25bb0651f2bc455a0e2acdf9a7153c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_1029

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_3`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_10290

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_841`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaaspr_10344

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_4`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_10351

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_5`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_10520

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_6`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_1058

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_7`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_10587

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_8`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_10588

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_9`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_10590

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_10`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_10640

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_674`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_10640 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f01fd8c5a67eb6f62d7233da1aa8ea421d6e6f6025862500e02f554c674a4182` |
| timeout_runs_24h_v1/dbaaspr_10640 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `48dbab79af6381a58b64865776cae5f616a3dcd66983cf957226664a39c3e8f6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaaspr_10691

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_11`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_1071

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_12`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_1073

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_13`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_10759

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_14`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_10760

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_15`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11074

**Evidence classification:** `INDEPENDENT_GEOMETRY_CHEMISTRY_SCREEN_PASS`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

**Original ORCA task:** `19516671_16`; state `OUT_OF_MEMORY`; exit `0:125`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**Independent audits:**

- `INDEPENDENT_GEOMETRY_CHEMISTRY_SCREEN_PASS`; evidence `REGISTER_AND_FILE_MATCH`; file SHA256 verified `True`.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| oom/dbaaspr_11074 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `4afdfa91bd5b75f0980cb8ffa92ad20e5c4b38902a4250b877d5fe62e7752b47` |
| oom/dbaaspr_11074/one_rank_128g | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `4afdfa91bd5b75f0980cb8ffa92ad20e5c4b38902a4250b877d5fe62e7752b47` |
| oom/dbaaspr_11074/one_rank_128g_maxcore32g | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `edd97b92b07105d6bf404b3834ca033e0d6e25ab614986048e365f29ce33e43a` |
| oom/dbaaspr_11074/retry_19723899_r2_mc24000 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `02c35022c4a15d76c6d4239dc23be4b8b56d226d1630d9bf9e00d32db03588db` |
| oom/dbaaspr_11074/retry_20035449_r4_mc40000 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c1bb3ea1c52a9b7ab57f29d19a197d297d02dbb5e24a76ea85a7a35f665b42be` |
| oom/dbaaspr_11074/retry_20272376_r4_mc40000 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `557f421fb60776b3aab5de391dd8fad748855ca16cb866c17da620b5126fe76b` |
| oom/dbaaspr_11074/retry_20393941_r4_mc40000 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1bf33e6dcb843f71e83d280894d48e605255aee76e384530153b4e306362ccf3` |
| oom/dbaaspr_11074/retry_20519647_r4_mc24000 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `24778968257e9f20f2e1dcac2d0569857d8d5fcb71e379f875623dba1af52a68` |
| oom/dbaaspr_11074/retry_20567429_r4_mc24000 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f7a8f679d3b5aea25341b27f5febf4bdd6ca816e935c11e1dccee3e09de4fccb` |
| oom/dbaaspr_11074/retry_20674884_r4_mc24000 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `19b105bddaf0257f2f5d2a168ecd29c2443be81b50fc13303c50c3d6ee3c8208` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/gfn2_recovery5_validated_20261031.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 15; full paths in the original scheduler-log index.

## dbaaspr_11084

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_17`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11165

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_18`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11166

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_19`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11168

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_20`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11212

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_21`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11220

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_675`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11343

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_22`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2;targeted_timeout_retries_24h_v1.

**Retry completion-marker families:** targeted_timeout_retries_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_11343 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f0af6ac758b2e459d1d077a6fc513e7fcbb705ba52d20ef6fb294bfc1259e4aa` |
| timeout_runs_24h_v1/dbaaspr_11343 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3e17b361ca9ba112b9e1c2bcf2f6623ffb383148b059c4a237e8382c01377978` |
| timeout_runs_24h_v2/dbaaspr_11343 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `12b5d52f320001eec267a8b8fe26a132f391edb55bf86048c92211826a1dd70a` |
| targeted_timeout_retries_24h_v1/dbaaspr_11343 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `08d4bae7eb5771beaf0cc6ed227a2e1eee5cb8c12edf065d104d2667f2b4a6e8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/smoke_frames_v1/timeout_frames_19516671_smoke.csv`; `artifacts/qm_xtb_recovery_20261009/targeted_timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaaspr_11384

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_676`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11404

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_23`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_1156

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_24`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11570

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_25`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11808

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_26`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_11808 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `aa78d518ee6c9440d9c3e68476f677a879cf33089f226e38520d3d787155b9c1` |
| timeout_runs_24h_v1/dbaaspr_11808 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6b7ba0f3ea9154abf238b08649df39190e9fdf932eacd7078475d51eea9e6f8d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/smoke_frames_v1/timeout_frames_19516671_smoke.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaaspr_11810

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_677`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_11811

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_27`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_11811 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f71c92f6371b759424d0090eee592a565ecd38c9a7e4ac8dcc04b7abe3e6753d` |
| timeout_runs_24h_v1/dbaaspr_11811 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c22c694197b406ef755075b07d5389b5d5e23d8039db04a65ab7621ef49bb358` |
| timeout_runs_24h_v2/dbaaspr_11811 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d003681c87e3fee5d975de9f3586f120837c7928ca4bc411b7eea14d26bf65be` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 7; full paths in the original scheduler-log index.

## dbaaspr_11812

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_678`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1214

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_28`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_12306

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_29`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_12309

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_679`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_12309 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `64d2d9878d496901ffe26a5e9b91d947a397e8bf24d244705007700314e9f7d9` |
| timeout_runs_24h_v1/dbaaspr_12309 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4fce70b3cb6de7e2cb390f64350ca753838b7df670bf8e2d3e6b0aea5b6225ab` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_1236

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_30`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_1237

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_31`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_1237 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `92ba75577d76947aaa6e3453cd9d55dd5e6b6412c4662c76c492fd92b968f159` |
| timeout_runs_24h_v1/dbaaspr_1237 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4038fc8dbfb90712b59f7f3149d43cad850cab05e548e808010270efb598268e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/looseopt_retrospective_19427387.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaaspr_1238

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_32`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_12428

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_33`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_12436

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_34`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_1263

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_680`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_12669

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_859`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaaspr_13254

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_35`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_13255

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_36`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_13255 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `7be2b484eb52bcf3a82279f893b30791bb9dc376945a547fd351ef15a26e0710` |
| timeout_runs_24h_v1/dbaaspr_13255 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `131e4e56ffb565bb87ed10102bbd1b845c97e7befb4c1742183d8588173864bb` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_13256

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_37`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_13273

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_38`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_13273 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `4fe220a6d0964472f4835dab029aa2983d5d80a982d99539384502131758f063` |
| timeout_runs_24h_v1/dbaaspr_13273 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `62a1d6926810b5fced45de524069bf38112e9523a029a0088a89dd642a2edf61` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_1341

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `429f55401240c11c3f4be1a3e9014f3b48da631d76f4975fcf060fd07547a016`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaaspr_1341/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `429f55401240c11c3f4be1a3e9014f3b48da631d76f4975fcf060fd07547a016` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_13910

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_681`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_13910 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `90aed0e5a3e5d33b92a2f46c078c2b526463d4e8474309a0544d97f19889d5b0` |
| timeout_runs_24h_v1/dbaaspr_13910 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e59234ba692b3e790f1c72971c2c5f3e2e964d1839c6672546bf5245b5b37aa3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_14215

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_39`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_14215 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `84c0e2e99aebfe61df62bed4dc55557e3e20669486e2a71c4938ad8d2b94ab38` |
| timeout_runs_24h_v1/dbaaspr_14215 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `17612dbadcb8b656db0216462e5adbc65e0b83b6e317193bf029aa9ac4b9d156` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_14238

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_40`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1430

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_41`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1431

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_42`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1438

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_682`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_14675

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_43`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_14677

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_44`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_14831

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_45`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1485

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_683`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1492

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_46`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_14969

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_47`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_14970

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_48`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_14984

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_49`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_14985

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_50`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1501

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_51`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_15571

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_52`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_15840

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_53`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_15870

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_54`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_15870 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `19b14a56050a60a645e9336c602143cda0571574e57333ab58b611928df90625` |
| timeout_runs_24h_v1/dbaaspr_15870 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d64357072f301376b6ebf3f29e55cd7d60c561d7e61b37b1258b6f300fe094c4` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_16046

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_55`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1619

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_56`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1651

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_684`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_1651 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a42cd81cc54dae36b26b013c267f22e5b4ba5e63763d730c8421b40651317c77` |
| timeout_runs_24h_v1/dbaaspr_1651 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `8113614f930c081463710420c7aecd5288a29b6232ebfa7e308adbcd9d71f272` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_16644

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_57`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_17030

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_58`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_17238

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_59`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1737

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_60`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1775

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_61`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1776

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_62`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1777

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_63`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1778

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_64`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1780

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_65`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_1780 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `520b570916627405f271e3c02797e77348b15fec29d706e70852fcb8c61346e2` |
| timeout_runs_24h_v1/dbaaspr_1780 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e064871d06f544c59082fa6eafce5c8f6f4af5680530e465cbd635a9b26cfc65` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_18237

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_685`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_18237 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3a149b979333a334b9d1e0c924ab70c7f7a1a980f29dba9f50a2d357099393ce` |
| timeout_runs_24h_v1/dbaaspr_18237 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `8c3d7ba127a90e871ff6a158398c59b8e1b1c3074f4796755eaeca7c21412ecb` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_18250

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_66`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1853

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_67`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1855

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_686`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_18632

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_687`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_18632 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `cacb9a6c46376fdb17073834805b44f3115b78d2eb722861c2728bde77652d1f` |
| timeout_runs_24h_v1/dbaaspr_18632 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9ff983f4df2a1e957e124c670aeebaa1f15bcd34b40249533f2528e05276c84f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_18633

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_688`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_18633 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `4e65b30b5533cfd6b06d2d07005a895245e2d4f57ca52075c93de447ba8301d0` |
| timeout_runs_24h_v1/dbaaspr_18633 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `59c184020835d4aa21c9e455b0a25ee76223e99f8ef54ec9bcb5aa66eed948a1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_18634

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_689`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_18634 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c743b43d1c25c5b478800a469bc568a28cd26519430879961230eb8c83ce4faf` |
| timeout_runs_24h_v1/dbaaspr_18634 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `754398efb7f3b21697eca8d0e405e6ce27ea75738baa98618e64cc14bd2f4b77` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_18636

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_690`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_18636 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `17bcd3bd0b913689538545c4062a7ffa57803b2c1535265cfef78d28c82a1610` |
| timeout_runs_24h_v1/dbaaspr_18636 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b57b7e91481e5c1043cc14a0e4ca4505cc87da93fd0d2e6c2c15c588c27d95bc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_18638

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_691`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_18639

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_692`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_18639 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `9871221c396729197fb91c074d156973a21b99a82af05a6dece9dc28474419a5` |
| timeout_runs_24h_v1/dbaaspr_18639 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a474fdf6215fc26872e77057e3873cddd96de0968e9b965989be1f0a484d73b2` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_18781

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_68`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1910

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_69`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_1910 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `86df34670e5a42c05dd93635610254f51bf09e4492492fc65a616981b582a9fd` |
| timeout_runs_24h_v1/dbaaspr_1910 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9c99d8fb00436aafa9985defd2459c0d263df2d4be0c8ce7fb785d79225cf533` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_19247

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_693`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_19247 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `64fe1483c0648d2116c4819810feed539a11561517eb538d6fabae32382d657a` |
| timeout_runs_24h_v1/dbaaspr_19247 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b6b5779cab23d2cbe38069a4a9eb9941cbdb9dd94c1d24f1ba23ab90e04467b7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_19358

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_70`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_19459

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_71`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1949

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_860`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_1949 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `19bdd440c3d91082ff8374d83414db867b6e9491a0a3e3a12ad1f97222c47667` |
| timeout_runs_24h_v1/dbaaspr_1949 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `3f9225e7a3630f3b46c91302ef05e5d717a8e6a87c9e3daf10800ff142fdfad1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_19597

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_72`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_19599

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_73`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_19601

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_74`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_1983

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_75`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2005

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_76`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2007

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_77`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_2007 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `51d14fda8a2d063bb54b72e7effe7ea7e43585b17cce6c88dc75d88609924c9f` |
| timeout_runs_24h_v1/dbaaspr_2007 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3342c16c5dc10552eee3e172d3cd3390414a132f2ff55dacb359db0697a9313f` |
| timeout_runs_24h_v2/dbaaspr_2007 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e06a14e45eb323a07feab1033a378f3696cd7bcf7a2a3d31e0a9b637494ca02b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_20249

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_78`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2028

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_79`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2031

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_80`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2033

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_81`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_20725

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_82`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21140

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_83`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21141

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_84`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21169

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_85`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21183

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_86`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21189

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_87`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21256

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_88`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2136

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_89`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2141

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_90`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21475

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_91`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2148

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_92`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2149

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_93`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2150

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_94`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21500

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_95`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21502

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_96`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21503

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_694`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2151

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_97`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2152

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_98`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21523

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_99`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21525

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_100`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2153

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_101`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2154

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_102`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2158

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_103`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21627

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_104`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_21627 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `d923dbeb9bf8670bf5d823a9d929c6d665570cd679ef39073c4810aedcbc46b7` |
| timeout_runs_24h_v1/dbaaspr_21627 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f4ddce0b36e7d94fdb68106d1f4cbfd31e224d24d2c55dd0bd1c8d495d005b5e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_21721

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_105`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21722

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_106`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21723

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_107`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21724

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_108`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21725

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_109`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_21725 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f4dce75a1823d44d72a76899c832bce40c7f9f30ed3436a93dbddc9c9110ddf9` |
| timeout_runs_24h_v1/dbaaspr_21725 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f8ec8ebf70c3a6f6f8e596a83e1313ff23cc096ffb15c77006a3a3c07eeb3ca8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_21726

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_110`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21727

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_111`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21728

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_112`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21729

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_113`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21742

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_114`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21743

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_115`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21744

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_116`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_21745

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_117`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_22165

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_118`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_22342

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_695`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_22344

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_119`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_22345

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_120`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_22346

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_121`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_22347

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_122`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_22442

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_696`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_22442 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `33083e1ecd430b267e57946a13d29c76f4f2e3cb6b72f273c25552ad12d91f8a` |
| timeout_runs_24h_v1/dbaaspr_22442 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b233c9602c74f5190f0e264c8420e384f364bf10d10758cc1e1ba6183f40ac93` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_22983

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_123`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_23000

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_124`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_23019

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_125`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_23019 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b0efb772059049de03a49e7ef7531d607b6d3155b8ee7aecaf67183125ddf880` |
| timeout_runs_24h_v1/dbaaspr_23019 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e1117367a48894bea7284ef100fa06bf8f82bbe92911859f4f2a6e56ec8e7259` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_23739

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_126`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_23787

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_127`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2383

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_697`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_2383 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `aedb57317e10e27929d6badd56742822b06924136802115b9e22174c44a8c1bc` |
| timeout_runs_24h_v1/dbaaspr_2383 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `805f19387a4c1c1a57fe7024a60dc66abd3fba5df6030b7a087ce18303ac89a6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_24406

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_128`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_24406 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ba3d06ce7efb81c6af7a5b62ce4a3988d72c1d77665cf112379ba4ef490ae41f` |
| timeout_runs_24h_v1/dbaaspr_24406 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `8f6a6d19fef94eb5611bc23d4a35cf07a0f5cec839b83feaa30e03f61e657b1d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_24423

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_129`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_24438

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_130`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_24439

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_131`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_2445

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_132`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_2445 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `58058f6318a831aa8bb82abacd18529120e38a9a96863ec2e976fa3d8bca3149` |
| timeout_runs_24h_v1/dbaaspr_2445 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `59d911dad886978915da65e6e0b83067e3efaecc11b5dad88c5299946d14fb40` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_3001

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_133`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_3001 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `2a8f763a98dbc3ca8f8ddcb917d168e69d3cc9cc35e74f81003d8339ba5a00c7` |
| timeout_runs_24h_v1/dbaaspr_3001 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `288faf9b17efa0244559ccc841c2ba65e9e7cac80e62dcae2daf210dfcdd3671` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_3164

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_134`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_3164 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `4d77f94c57b56cb2d97b67ad09743255679d4f822a5fe0b8b83b82927a6c11f7` |
| timeout_runs_24h_v1/dbaaspr_3164 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4e8186de2f758332cf5d44ce8e52f1613db6b558e52bdee01778f04f9c4ddabb` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_3198

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_135`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_3245

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaaspr_3460

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_698`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4172

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_136`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4173

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_137`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4174

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_138`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4323

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_139`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_4323 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `568bc32188f681e86efc4b69694b34f0852d605d0b2900aaeb16e4634b23bcef` |
| timeout_runs_24h_v1/dbaaspr_4323 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `fb5bcd99af861a4c75e3f98e247d3bd42aeb092b84cbcb8632a054ff35a87bce` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_4338

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_140`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4348

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_141`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4457

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_699`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4477

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_142`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4478

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_143`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4555

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_144`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4592

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_145`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4612

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_146`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4724

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_147`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4725

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_148`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4743

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_149`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_4871

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_150`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5087

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_700`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5105

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_151`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5114

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_152`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5115

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_153`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5134

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_154`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5134 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `520083a969827b85fe6fd75b9391e8a94b4ab767bb7e5247877f1d2198b34510` |
| timeout_runs_24h_v1/dbaaspr_5134 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9b7c6e614ad77d5e94c75d6fb9a0ce895b822f71be5fbb8fc4e72c758346a8a8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5153

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_155`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5177

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_156`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5177 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f86ebf8591ee5873505873422b486f86ad106043efb8bc8b45684c51f95d240c` |
| timeout_runs_24h_v1/dbaaspr_5177 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ad2f96d004308068855aaab9c0cbf51e9263f37244ef5714cb3df335624835c1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5187

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_157`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5187 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `933dd8f78265210cae1ba49dd661341a3419f653c6cc49f1860a057e215c5938` |
| timeout_runs_24h_v1/dbaaspr_5187 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1a9ee853a82e82c449e982a39fa8ffceaa14af58bb2c53ed461b3fa1edc01f68` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5242

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_158`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5278

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_159`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5349

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_701`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5359

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_160`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5383

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_702`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5383 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `d8dc09a60f96fb7977c66c62f6c7ace5212f0e9d7bac0e409e463ba0b3a14503` |
| timeout_runs_24h_v1/dbaaspr_5383 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `de7f03ed23faa60a5c349956ec7e03ebcb679519bfb43e840dd1ee13dd64f9cf` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5385

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_703`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5385 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `75de5272bc8af20130c2c8b1ac635bb913e38cd944cc96eb6eeba970299835e5` |
| timeout_runs_24h_v1/dbaaspr_5385 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `8db8bab2843dfe12394ffb99292b6fe95a8e27a3ef1a00a7c233c49e97a5f4d7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5387

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_704`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5387 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `314bb44a29ef278c67c11b6519642fdc6777e296e5d5e8ab3d14fd59745cf7d3` |
| timeout_runs_24h_v1/dbaaspr_5387 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `38c92bc0437ad4ed09848cc3631beb6cd0bd754594b22b6ee5d1b595a0b4a6d6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5396

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_161`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5427

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_162`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5427 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1bbe760108e02aa58436c1574815045bea10c3dab3472f91a135bfca385df1ec` |
| timeout_runs_24h_v1/dbaaspr_5427 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f72ea0073e49b28cae739bed1bc31140e5a781b7c8eb341f232e79783cb57a87` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5530

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_163`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5546

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_164`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5547

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_165`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5624

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_166`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5627

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_167`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_565

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_705`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5652

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_168`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5668

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_169`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5668 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `64e8998ef8fe47959995a9f35a29bcb305a62c96c2d8d47ecb6f4c214f677675` |
| timeout_runs_24h_v1/dbaaspr_5668 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `13a155369fbf6cfc5cb48a9655b99f6259bc1b1f4b4eefc342c27e6ef304e155` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_567

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_170`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5672

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaaspr_5672/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `8c8f7231a190e8e6eaab21e34dab75b2c3922caae05863662341f14d852298c5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_568

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_171`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5685

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_172`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5685 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `baa8582653b86d73b7353a677ea9a0f84563c0f94a1d2b3182fb564935758f8f` |
| timeout_runs_24h_v1/dbaaspr_5685 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `59ec47175e6b3a296c16b444984e9be8d9b7202e4f1103f19c75ff36202053aa` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_569

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_173`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_572

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_706`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5736

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_174`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5736 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `4c8adbd9d77a6199636fbbb73e5dc304cbb848708c77ff1b72b3dbb8673e8221` |
| timeout_runs_24h_v1/dbaaspr_5736 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `5544b72bc3dda1825cb1e53377c3f169b4a430aca762a973d463013eb9da7802` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5809

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_175`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5809 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3f8aa49a4a7e4639ea7ed559b1b14f5e8a69baaf78e6b309c9588763293d5bb4` |
| timeout_runs_24h_v1/dbaaspr_5809 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ac198fe87fffc5f1095bb9888913e689e913a0038e8414116cebedfa8d7b9669` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5818

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_176`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5818 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `dfe425a5321f6e213053d6657a65b860cf105c47dbeb18db197c3ae8ed507706` |
| timeout_runs_24h_v1/dbaaspr_5818 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `695d75d16929271647a1aba9af657e04342f0799ff92ab58ab5cd0332d1d67b8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5835

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_177`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5835 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f3c66c0924a2769f1c51ccd9db464f3ebf624b43307f9e11e403cbc6a7fc9574` |
| timeout_runs_24h_v1/dbaaspr_5835 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `10f61e87ef8084199b91043ce79cf804e9a26b6cf5d0bfdffff0ebb5a2bb5322` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_5836

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_178`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5836 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `96221c52fdc2109220b26b172e9d72239c2f2616c3df2ca82148d679f95f0de0` |
| timeout_runs_24h_v1/dbaaspr_5836 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c88f799a437abc669b8fa4e765687b350bb782a874debf700f9126d64011695f` |
| timeout_runs_24h_v2/dbaaspr_5836 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d31892bd156532e294e54f6cbfc544419707a822fe5538bc893f5b50cd364265` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_5839

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_179`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5876

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_180`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_failed_runs_4r_v1.

**Retry completion-marker families:** timeout_failed_runs_4r_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_5876 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `4efc1e4f3dd8673188b1f4619247f88558adaa6ef199c2159e44d33541353500` |
| timeout_runs_24h_v1/dbaaspr_5876 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `006d82d373e545bd03099c511e90ff7e2048ff81afcb7ff94be56e2c0a8e10a8` |
| timeout_failed_runs_4r_v1/dbaaspr_5876 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1dc1d28792c4595e7434b498cceddf15a6a80264d4c4cfef14ce787fda417511` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_timeout_retries_4r_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_5914

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_861`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_5973

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_707`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_6083

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_181`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_6083 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `dad43ae6814916dd02ec7365ac073b04e3408259ab684eeb36300dcdd5f41826` |
| timeout_runs_24h_v1/dbaaspr_6083 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ac6f4ca9b86d8aba4731ccf1da026660077e463caeea7f30f0f69f7000415306` |
| timeout_runs_24h_v2/dbaaspr_6083 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4717d2b70f25983d1326bff59a5051210bec4e2687f5386723b36979b392d676` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_6281

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_182`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_6496

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_842`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaaspr_6587

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_183`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_6587 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `16a4be6d48889865af2d43e244732637d215fc0e0effb80b8e04d1d503331171` |
| timeout_runs_24h_v1/dbaaspr_6587 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b23f44b96d6f9497d2f72a73c0aa1d24ca68175ce6b8b98a8e8566b332908627` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_6594

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_184`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_6615

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_862`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_6622

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_185`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_6693

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_186`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_708

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_187`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_709

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_708`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_failed_runs_4r_v1.

**Retry completion-marker families:** timeout_failed_runs_4r_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8ef3059b2a2ea37d478c47b600e3b213b9a7c18642a76848edeea7a11735d3ee` |
| timeout_runs_24h_v1/dbaaspr_709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `a6e78588464ef53468a96f9010a0b985be2adc5228543afe445f0be871bcc20f` |
| timeout_failed_runs_4r_v1/dbaaspr_709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4a211c406c6f8a650abf8e7936a6642249e815b9404b7232dc49195d0fdb732f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_timeout_retries_4r_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_7129

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_188`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_7130

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_189`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_7449

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_843`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_7699

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_190`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_7987

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_191`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8130

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_192`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8130 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ccfaad87887fe27ba78e9d1888b30dbf812641682547cc29ce8330199eb88c07` |
| timeout_runs_24h_v1/dbaaspr_8130 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `04e4687d86343313a66ffafd7b688b5e3355832a31a143979ad45c38da6e7bd2` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8157

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_193`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_816

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_709`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_817

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_710`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_817 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `40f0a44074e44c8687f205a66dcceb4119a7a64eaadbdb0b98349d5d710b9065` |
| timeout_runs_24h_v1/dbaaspr_817 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `db0f3b5e4340f1e0773401e4ddc93e789ccd0c5b639f14dea8db9af8f43db75a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8173

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_194`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8174

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_195`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8175

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_196`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8176

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_197`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8176 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a689df51d087687f51f63399fa592503efabcbbf9b44e7df809f69010bdd9210` |
| timeout_runs_24h_v1/dbaaspr_8176 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `75963755bad1cdd709eab01abcef705a54e8cf2e7373ec8248e9d1e98921b494` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8177

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_198`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_818

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_199`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8184

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_200`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8184 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `68db6b5dacdc767d32d547b08da26c9f658c757038d8344ff90f504b537fffaa` |
| timeout_runs_24h_v1/dbaaspr_8184 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1c58f4b11c28e59a99589a868c0f1aa3cff7f0a47a85ee016f9b9ca5ee51a93f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8185

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_201`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8186

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_202`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_failed_runs_4r_v1.

**Retry completion-marker families:** timeout_failed_runs_4r_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8186 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `6a8991c9e202116deca62490573058c811921b021ed21457e991629a2c14dda9` |
| timeout_runs_24h_v1/dbaaspr_8186 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `e7489b263810db934e3232cfef8025f82f91bb01445ec7801f94ae82673900f6` |
| timeout_failed_runs_4r_v1/dbaaspr_8186 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f57b1a619b38b9e9407c30294ab43488bc0cc87c784fd2bacdc350adf62c99ef` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_timeout_retries_4r_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_8187

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_203`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8188

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_204`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8189

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_205`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8200

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_206`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8208

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_207`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8208 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `50fb9bb5d9783924f03b7336f7c4a15e892e57ad84a0d049875f3da76cd3ef85` |
| timeout_runs_24h_v1/dbaaspr_8208 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `dc8b8f1648e640771abbef3fec42ec24b4d9eb85db956d22a06d90284f15e1bc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8211

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_711`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_822

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_208`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8293

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_209`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8294

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_210`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8295

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_211`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8295 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `79a8f7425dc161e6826db97989ac47b224524f46a974a49906c67e41510499f5` |
| timeout_runs_24h_v1/dbaaspr_8295 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c0560a3894cb28011c66ce2b7de26d00c79dc28c3e3ff962763a8f9a5a386ba5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8416

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_212`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8606

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_213`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8607

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_214`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8608

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_712`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8608 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5a5b3a71ff73b4b904107b7aaba07f84c6f77785ee880f023d9be523308ac76d` |
| timeout_runs_24h_v1/dbaaspr_8608 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `aa5b55a2b76720daf8b1e1e4b518c9dc19bc7b823a5688db2f21daad66cc9a8c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8609

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_215`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_8645

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_216`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8645 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `cf5db31a69deb3438ee294fe2beb40ce74fad29e890ba54844a391b3d2af773a` |
| timeout_runs_24h_v1/dbaaspr_8645 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `3663b74480b7b6526907e034a4875192e21cfecf029646d7b76099478a8ebc06` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8930

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_217`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_8930 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `551b891c0b3ced98a1a81dce6eb4ceab9454564adc6847bfb4f8556f03ad5f07` |
| timeout_runs_24h_v1/dbaaspr_8930 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6e5829c9a98a9de58994b7762fd755f759978ba3e7b4c02f9711ec71f5e0bb9d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_8974

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_218`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9001

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_219`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9002

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_220`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9208

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_221`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_947

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_222`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9563

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_223`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_9563 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3d44b8f058cae9e210bec1e34afc64db282923aca5eaabb7fc0c07e08dadb729` |
| timeout_runs_24h_v1/dbaaspr_9563 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `bfb048fdad690edb58d8ebe9d745c0a2feddd37ca3db9c3c31a25282cce2451a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_9564

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_224`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_9564 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `2c1ef01f576d0b48e9500bc30b6bc07a13d6e86df3c0e8653471d71019c1417e` |
| timeout_runs_24h_v1/dbaaspr_9564 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `d39d218c8494839e5d247b2570b49f151fcd48ffcd4ac16f477870aa469c2123` |
| timeout_runs_24h_v2/dbaaspr_9564 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `15e6a11a5d159f25c32eadb156d906485087608358e98d47808ecea649d7be7d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_9565

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_225`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaaspr_9565 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `68eae3bdd56989ccb391d172defb2c566803726f787d7d1262317d9bf5485b34` |
| timeout_runs_24h_v1/dbaaspr_9565 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f26132c985ea23eb5214fd0880e6807cdfd5f0585c046b60d1dec70b50806799` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_9595

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_226`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_964

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_227`; state `FAILED`; exit `1:0`.

**Recorded retry families:** failed_runs_24h_v1.

**Retry completion-marker families:** failed_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| failed_runs_24h_v1/dbaaspr_964 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0f12b92de0551fbb5373ee601584c43b01b66cbee1d2af38ae0d0fc187b22453` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaaspr_966

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_228`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9673

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_229`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9674

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_230`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9677

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_231`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9705

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_232`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9708

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_233`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9759

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_234`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_991

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_235`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9920

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_236`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaaspr_9921

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaaspr_9921/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `52b53a794e07ee899431d09a3c22803fbe1dc81ce5b870dae133612c035721e0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaaspr_9972

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_237`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10065

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_238`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10339

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_239`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10340

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_240`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10341

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified11_loose_fallback_v1/dbaasps_10341/direct_best_gnorm | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `d5888b65d45be2d00fe76d9bf9b528a8d88d76d7e2d54107eb8ce151ffed968d` |
| unmodified_trajectory_scc_array_v1/dbaasps_10341/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_10341/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_10341/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_10341/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/unmodified11_loose_fallback_v1/dbaasps_10341/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_10365

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_10391

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v4/dbaasps_10391/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_10391/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_10391/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd4_original_loose_scc_v1/dbaasps_10391 | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10391/gfn2_final | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `4d82ac773f15819ff98a1669264514c3a02a0534ba9a22204f2365ee4c4ad99f` |
| amd9_non_scc_recovery_v1/dbaasps_10391/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10391/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10391/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `4dce3a2382197e6602b759b62c15ccd51b0a8b011cb9f03deb7080f4ce9df5b1` |
| amd_scc_critical_frame_sp_v2/dbaasps_10391/1000K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd_scc_critical_frame_sp_v2/dbaasps_10391/300K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd_scc_geomtemp_pilot_v3/dbaasps_10391/1000K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `68e051cceca50fff2766746fa18274db85324e3c9561e780a82488ba1ff0538a` |
| amd_scc_geomtemp_pilot_v3/dbaasps_10391/300K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `dd12bd2c86bc8bfae90079ae301ad4c2f20bffb124f878f2fb97d6812c503d79` |
| amd_scc_temperature_pilot_v1/dbaasps_10391/1000K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_10391/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 10; full paths in the original scheduler-log index.

## dbaasps_10396

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v4/dbaasps_10396/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_10396/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_10396/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd4_original_loose_scc_v1/dbaasps_10396 | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10396/gfn2_final | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `d7e00c3d01ee33d68b0ed748636e4be89ed56d18b3c51532cf6fdb5c7bb54d7d` |
| amd9_non_scc_recovery_v1/dbaasps_10396/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10396/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10396/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `e9a6657e4a40d80dd311eb36d7e09b3e118e90a5bb93ec987a7c5654baf4abce` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_10396/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_10398

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_241`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_10398 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5217bbbc8643777c75d38051fa2c8ecfa63f86c9f2cab919423c1f37c4220b21` |
| timeout_runs_24h_v1/dbaasps_10398 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5fc83c5a2b479cbe56b181cd8017bb80510b78dae51fac1c7068b260e245d423` |
| timeout_runs_24h_v2/dbaasps_10398 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `af4fc54fe928ec1d9e58d0242f4244f7e8260eb0d69675c0c78410d11de8b60d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_10399

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_242`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_1052

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `98e483475e91675737d7621aa7cf0c0c595e2dfe33c5da63925092934c3afe18`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_1052/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `98e483475e91675737d7621aa7cf0c0c595e2dfe33c5da63925092934c3afe18` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_10641

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_713`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10646

**Evidence classification:** `INDEPENDENT_TECHNICAL_QC_PASS`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**Independent audits:**

- `INDEPENDENT_TECHNICAL_QC_PASS`; evidence `REGISTER_AND_FILE_MATCH`; file SHA256 verified `True`.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v3/dbaasps_10646/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v3_24h_loose/dbaasps_10646/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_10646/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_10646/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn1_warmstart_v1/dbaasps_10646/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd5_gfn1_warmstart_v1/dbaasps_10646/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10646/gfn2_opt_300K_restart | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10646/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10646/gfn2_sp_300K_restart | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_restart_probe_v1/dbaasps_10646 | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_restart_probe_v1/dbaasps_10646/continuation_300K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10646/gfn2_final | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10646/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10646/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10646/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `aec4ae306fb233d50665a45e8d13f81748ebd623e799815cadf348c41cad2d79` |
| amd_scc_critical_frame_sp_v2/dbaasps_10646/1000K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd_scc_critical_frame_sp_v2/dbaasps_10646/300K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd_scc_geomtemp_pilot_v3/dbaasps_10646/1000K | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd_scc_geomtemp_pilot_v3/dbaasps_10646/300K | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd_scc_temperature_pilot_v1/dbaasps_10646/1000K | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd4_lbfgs_recovery_v1/dbaasps_10646/job_20595422/gfn1_lbfgs_preopt | GFN1_XTB | lbfgs | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd4_lbfgs_recovery_v1/dbaasps_10646/job_20595422/gfn2_lbfgs_300K_restart | GFN2_XTB | lbfgs | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd3_fire_nh_release_v1/dbaasps_10646/job_20680360/constrained_fire | GFN2_XTB | inertial | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `43283c0e1874d2aecd6ecfac821966f0e93940944d8912b8ff81fccfa68c70f1` |
| amd3_fire_nh_release_v1/dbaasps_10646/job_20680360/unconstrained_fire | GFN2_XTB | inertial | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c459470455adbd02a499a3486375ad1d6d713a4685b8039cde0d14ba9182a355` |
| amd2_fire_continuation_v1/dbaasps_10646/job_20692560/unconstrained_fire_continuation | GFN2_XTB | inertial | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `31648ca2dd9311b8662584406251beb48bf5fb667821bf0073da4cd221fecfea` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd2_fire_continuation_v1/dbaasps_10646/job_20692560/result.json`; status `FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT`.
- `data/qm/msa_free/xtb_recovery/amd3_fire_nh_release_v1/dbaasps_10646/job_20680360/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd4_lbfgs_recovery_v1/dbaasps_10646/job_20595422/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn1_warmstart_v1/dbaasps_10646/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn2_electronic_restart_v1/dbaasps_10646/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_10646/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/gfn2_recovery5_validated_20261031.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 16; full paths in the original scheduler-log index.

## dbaasps_10647

**Evidence classification:** `INDEPENDENT_TECHNICAL_QC_PASS`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**Independent audits:**

- `INDEPENDENT_TECHNICAL_QC_PASS`; evidence `REGISTER_AND_FILE_MATCH`; file SHA256 verified `True`.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v4/dbaasps_10647/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v4_24h_loose/dbaasps_10647/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_10647/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_10647/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn1_warmstart_v1/dbaasps_10647/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd5_gfn1_warmstart_v1/dbaasps_10647/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10647/gfn2_opt_300K_restart | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10647/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10647/gfn2_sp_300K_restart | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10647/gfn2_final | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10647/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10647/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10647/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `06d1fcde103d591126c596ff6ee79a9be84f5482f1860a87ba7d6ac07633891c` |
| amd4_lbfgs_recovery_v1/dbaasps_10647/job_20595423/gfn1_lbfgs_preopt | GFN1_XTB | lbfgs | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd4_lbfgs_recovery_v1/dbaasps_10647/job_20595423/gfn2_lbfgs_300K_restart | GFN2_XTB | lbfgs | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd3_fire_nh_release_v1/dbaasps_10647/job_20680361/constrained_fire | GFN2_XTB | inertial | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d5e34717cc113dd0e7fab6b841d664660cfcb5220923bdab1437526b7faae911` |
| amd3_fire_nh_release_v1/dbaasps_10647/job_20680361/unconstrained_fire | GFN2_XTB | inertial | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `5889f3bff0ae1d0b999f57b12f27445040d6da92c36c6091abc9269165b33db0` |
| amd2_fire_continuation_v1/dbaasps_10647/job_20692559/unconstrained_fire_continuation | GFN2_XTB | inertial | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `b321bf5caa524aecbcb69b2f19f7bf3df7e35a478da0b4c9ceb2d7b08e5c6694` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd2_fire_continuation_v1/dbaasps_10647/job_20692559/result.json`; status `FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT`.
- `data/qm/msa_free/xtb_recovery/amd3_fire_nh_release_v1/dbaasps_10647/job_20680361/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd4_lbfgs_recovery_v1/dbaasps_10647/job_20595423/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn1_warmstart_v1/dbaasps_10647/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn2_electronic_restart_v1/dbaasps_10647/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_10647/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/gfn2_recovery5_validated_20261031.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 12; full paths in the original scheduler-log index.

## dbaasps_10648

**Evidence classification:** `INDEPENDENT_TECHNICAL_QC_PASS`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**Independent audits:**

- `INDEPENDENT_TECHNICAL_QC_PASS`; evidence `REGISTER_AND_FILE_MATCH`; file SHA256 verified `True`.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v3/dbaasps_10648/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v3_24h_loose/dbaasps_10648/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_10648/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_10648/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn1_warmstart_v1/dbaasps_10648/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd5_gfn1_warmstart_v1/dbaasps_10648/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10648/gfn2_opt_300K_restart | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10648/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_10648/gfn2_sp_300K_restart | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10648/gfn2_final | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10648/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_10648/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_10648/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `1b3f40f818b3c4eda44f5e5afc4891fe34d8d6f6cc089b10c7c17372446290bf` |
| amd4_lbfgs_recovery_v1/dbaasps_10648/job_20595424/gfn1_lbfgs_preopt | GFN1_XTB | lbfgs | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd4_lbfgs_recovery_v1/dbaasps_10648/job_20595424/gfn2_lbfgs_300K_restart | GFN2_XTB | lbfgs | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd4_inertial_pilot_v1/dbaasps_10648/job_20674555 | UNKNOWN | inertial | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `86d2eebe9681407d91b79bf94bc31f38623b01df2482bc48c9a1a44aec34db94` |
| amd10648_fire_release_v1/dbaasps_10648/job_20678199/unconstrained_fire | GFN2_XTB | inertial | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `cc8d7eb46684eb8f45cee0414b9240c689e5e77337690241d665b20717e4fcb0` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd10648_fire_release_v1/dbaasps_10648/job_20678199/result.json`; status `FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT`.
- `data/qm/msa_free/xtb_recovery/amd4_inertial_pilot_v1/dbaasps_10648/job_20674555/result.json`; status `PILOT_NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd4_lbfgs_recovery_v1/dbaasps_10648/job_20595424/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn1_warmstart_v1/dbaasps_10648/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn2_electronic_restart_v1/dbaasps_10648/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_10648/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/gfn2_recovery5_validated_20261031.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 13; full paths in the original scheduler-log index.

## dbaasps_10712

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_714`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_10712 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ac1ae83510c7d2e0c688a653af046c45d382407a817d237e2aa0e0edcf0c4cb8` |
| timeout_runs_24h_v1/dbaasps_10712 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d54e27ac63a4b8b590969cd252bfeabede1a5474cf470c239ffc2f8c182f1913` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_10713

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_715`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_10713 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `79a2925523fb466832cd9358689e61620d7a1217ce3f042151779e8e1fe98127` |
| timeout_runs_24h_v1/dbaasps_10713 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0e3f010c9167fea9c7af5b0fb05d134b631053ca093bcc2262f95a759efd4797` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_10715

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_243`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10716

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_244`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10717

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_245`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10727

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_10727/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_10727/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_10727/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_10727/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10752

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_246`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10753

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_247`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10754

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_248`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10755

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_249`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10788

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_250`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_10788 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a45955950dc70104b81cac7f8d88425101b8ff6379dfe28f16b5819401c597ae` |
| timeout_runs_24h_v1/dbaasps_10788 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `7aa2b00093ae97e3c6c57baab1b9b6c0ad15d08cb22987fb50711578fc4e926f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_10877

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_10889

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_251`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10890

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_252`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_10890 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `60b353b9419f1de7f1a05c83e411ec85a8b51c5492559efb221a246159e70aee` |
| timeout_runs_24h_v1/dbaasps_10890 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `2f07fcf9cbaa7e0a6c9efbd51302c1de7fa53ff6374eb6a7009695c74a0bc599` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_10891

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_253`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_10933

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_254`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11085

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_255`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11086

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_256`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11086 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `fa59b99a087216cda25caf9053c47be15b0dde8076b41e257951baab14d35511` |
| timeout_runs_24h_v1/dbaasps_11086 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `913a406fbc6fa3c1f92630b9768ba2e15af060489824aa8d4881ac44ae48241a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11119

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified11_loose_fallback_v1/dbaasps_11119/direct_best_gnorm | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `d1ff37b022c6b36c515c15d00d47b12dfa760d23b85a1ec4e98cbb69ec5547a3` |
| unmodified_trajectory_scc_array_v1/dbaasps_11119/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_11119/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_11119/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_11119/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/unmodified11_loose_fallback_v1/dbaasps_11119/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11122

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_257`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11123

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_258`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11125

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_259`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11126

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_260`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11158

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_261`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11159

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_262`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11159 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `bc2ea1842bea751847bd681d7f29a20ed111a0fc06b34c58b8faef36c379d955` |
| timeout_runs_24h_v1/dbaasps_11159 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f73975d202cc2fca7f668c44ebc457789ea17fc6898f0d2fd53907f1e3471ff7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11160

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_263`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11160 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c5eb99be99f7cfc9a8c323a641f6b270f7133ba5ab5608100a66f284ffb9a8d8` |
| timeout_runs_24h_v1/dbaasps_11160 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6ce32d135ef2c6da0008006572f0000eb7b41bf1500187f8512eb3aa2b468db7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11184

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_264`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11188

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_265`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11272

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_266`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11277

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_supported_fallback_v1/dbaasps_11277/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `045c59224881a6d2755fc9fbfa4d86716982dc260048c3f4de17dbf827093cca` |
| msa_free_supported_fallback_v1/dbaasps_11277/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| msa_free_supported_fallback_v1/dbaasps_11277/gfn2_1000K_sp | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_11277/gfn2_after_gfnff | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `71cddc2ec49785c189f5f267b32cb6a9073ed70e9a953b5cbd9e6c4e6f773124` |
| msa_free_supported_fallback_v1/dbaasps_11277/gfnff_preopt | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `b0aab10d42a20d2063d12368c5302d4e8d42add1d4af080f1d3137bcfa7caab9` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_11277/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11278

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_11278/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `17a29d7d619ca086f2c1d10aca12546351e983e79c9ddf1766c47cbecb30f933` |
| amd22_scc_trajectory_v1/dbaasps_11278/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_11278/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `8f55800a2e257904b693b5fbd1b26d98e19a0f5dd7129d9125733ea7544543d5` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_11278/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_11282

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_11282/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `c3faf91d46dcbe604abcb02b69d552cc0a15b5de52bd4acf208356aa1c749631` |
| amd22_scc_trajectory_v1/dbaasps_11282/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_11282/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `24e8dee38f6b6b76ca5c03e73165d1d807ad316ec5607ff67c574deb022ecc87` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_11282/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_11320

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_267`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11339

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_268`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11339 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c2f2fd3fe9b1708b3d61bf35e0d2b6c6adf6aa6898933458b10d77439da89856` |
| timeout_runs_24h_v1/dbaasps_11339 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a49e942382dc5e95969c40dc6e8c3dbfe4881d6905e70cc43b0820165c2f1644` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11341

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_269`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11341 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `fe655b02dfb6834ed8cd2f98036db98951aecafa691978b4b5cf1d17494bbf41` |
| timeout_runs_24h_v1/dbaasps_11341 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9b42483868fc23a17558d83eeac7d30f7448ef2077f600a370e63dff51855204` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11379

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `3564f554944dd31cf998ad2d698afd6dc7e8ce8a6f42315ff9fd253ef9ca75ca`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |
| candidate_02 | PASS | True | True |
| candidate_03 | PASS | True | True |
| candidate_04 | PASS | True | True |
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_11379/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `623f042ac53618d0ba3e95a5a3199b023c2a7ccc4fa9948c90d7afbfd066b69c` |
| amd_linear_selected_v1/dbaasps_11379/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `3e91e874d0f5c321871532a1df4424481ea651e4589ac212d8e0ccdde63efbbb` |
| amd_linear_selected_v1/dbaasps_11379/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `9b49fa5f7fcc315fe15e3d739fcf99c559b6f6873a11e2c7f57f6231e2f9c5a5` |
| amd_linear_selected_v1/dbaasps_11379/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `3564f554944dd31cf998ad2d698afd6dc7e8ce8a6f42315ff9fd253ef9ca75ca` |
| amd_linear_selected_v1/dbaasps_11379/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `ad6b09f9de6dada0b0fd591670dbaae9048567de75b36884ab7875386b479e16` |

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_11405

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_270`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11405 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `41ce57960b37701d8a59aa21a0ae4b8f3afb04bb3607313d82b2bdee7d25bb42` |
| timeout_runs_24h_v1/dbaasps_11405 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c5c464dfe8de74752e8e699d8e93ea49500eb93574d55f839799c1468196916d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11406

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_271`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11495

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_272`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11519

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified11_loose_fallback_v1/dbaasps_11519/direct_best_gnorm | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `673935e569e47e7f476f63a1b90a959c0a0d51ccb7751e9e50c9da82c463f9e3` |
| unmodified_trajectory_scc_array_v1/dbaasps_11519/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_11519/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_11519/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_11519/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/unmodified11_loose_fallback_v1/dbaasps_11519/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11526

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_273`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11556

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_274`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11556 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ab3c0e48eedf32a108d7f9a9bb55331c29266e6cd8a008055c2c3c29fcc48b1a` |
| timeout_runs_24h_v1/dbaasps_11556 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9b86de9878c54d95022ff9a739845475827fad5b4c01a79bd886d8d6bfd7f41e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11557

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_275`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11557 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `eaa463a53c164b1f0a3228faeb8b4133dfde3a60cea26333eade2510181813fa` |
| timeout_runs_24h_v1/dbaasps_11557 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d84235894a3e70d64bd7dcf79324265a0498caccdbba4fbc689074ef66663621` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11640

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `9fb2052387cdb51ad3d68e24e31430b1c34a9ff9bc46733ad976e0d99b9c8764`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_11640/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `9fb2052387cdb51ad3d68e24e31430b1c34a9ff9bc46733ad976e0d99b9c8764` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_11644

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `19678339068c5add08d92f87e8153821b05b7d37ac5be82e550580e22635dedc`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_11644/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `19678339068c5add08d92f87e8153821b05b7d37ac5be82e550580e22635dedc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_11649

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `e2757d96f0da204ecacd946af39c06d10614b522d760146f0f889730c9b23fcf`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_11649/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `e2757d96f0da204ecacd946af39c06d10614b522d760146f0f889730c9b23fcf` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_11721

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_276`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11721 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `206c3cb4c5d3833473b50a2fcc5d9c08b7673a32127090fc387d8c0b98885b93` |
| timeout_runs_24h_v1/dbaasps_11721 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `2b218a7e90e43677d96d7f416bb18fea8e2d93769cb2d41297e8656d17c23b5f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11733

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_277`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11733 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `7d8e7d38a74de945163bc28e65389618389bda5503a1117b927516c85e16e04d` |
| timeout_runs_24h_v1/dbaasps_11733 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ce07e6522c146353ebcfce912f2f876f6eff2c77a0333b2f2430f1609abd5988` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11776

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_278`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11776 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f1d3d7169a5b78987710990b314b1bbf4ed74d4613bda7af049a286cf3421b9c` |
| timeout_runs_24h_v1/dbaasps_11776 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `49301416ecd0507c8f2734cb005f82ea88fd9051ee31a7942bc30983f9d876b0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11779

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_279`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11780

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_280`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11781

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_281`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11782

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_282`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11783

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_283`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11784

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_284`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11784 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ef2f4c83e073180eedadceecb2a47a2262100ed32b8b7d7bf3de8f64753be7d3` |
| timeout_runs_24h_v1/dbaasps_11784 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9ce76d144e8833f962b0596d083f8cb4c1bac97c49f79ad4e661f26121556735` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11785

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_285`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11787

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_286`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11789

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_287`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11789 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `282242895ad12b85eb792d64f5eebf9b50e1237a5479313dd8f40569ce0c19ac` |
| timeout_runs_24h_v1/dbaasps_11789 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `5bfbbebe4d9721400a5c8e764626d2d329df7053e8ed0ecbf50141f9f0b66f5c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11790

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_288`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11791

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_289`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11798

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_290`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11799

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_291`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_11799 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `37c2f834f6d6052a2381a7ab9bd1e7a18d10f1198be15666a743b8b6270c6dc4` |
| timeout_runs_24h_v1/dbaasps_11799 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `85593cbd28e501dd0584957cba950d67ad41a5369a51d6c19d324ce60914c0ce` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_11800

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_292`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11801

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_293`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11802

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_294`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_11841

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_295`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12018

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_12101

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_296`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12116

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_12193

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_297`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12195

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_298`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12232

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_299`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_1224

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_1224/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `3fa575feca5654c5070c8c2c3368968c4547aba13b7feb2b2b83801abf94353e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_12282

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_1233

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_300`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12333

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_301`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12342

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_302`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12342 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5121af30eafa82c58f8bf4a9a152ea2bdb7dd86ef191e28ec919abe5652eb019` |
| timeout_runs_24h_v1/dbaasps_12342 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `33349c13aee11f9ee26d3fd33fb826935888e8473736885a78b952f52838cef7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12374

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_303`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12462

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12464

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12465

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12471

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12475

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12478

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12479

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12480

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_12533

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_304`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12533 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b308bc0030264a214d363887f3e1ef4288c47248de0de374a01a3b36b02b7590` |
| timeout_runs_24h_v1/dbaasps_12533 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b53a0073293fa85c110248e0476f688b21e000ea7e7c5604fea5d9fe75528afc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12535

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_305`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12537

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_306`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12562

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_12562/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `41bc762075f53afea9b0f6323a8b5ead816d35225cdc052b5a09297eaad74c33` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_12676

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_307`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12677

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_308`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12677 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `008b6844ed3bd4f860289fc097cae0693ac9e052afb4edd017642c870a862997` |
| timeout_runs_24h_v1/dbaasps_12677 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `2da3559bd50999f2961fb2572fade87327e42b7ee241c348fa29acc76b8f8ab9` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_1269

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_309`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_1269 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `26bbc486c33e992c99c958b2ac23f05aa562e4d77852e45726e079709e629adc` |
| timeout_runs_24h_v1/dbaasps_1269 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `53b562a972f3d5ffb6185c0afb2528f7d1e0fe5ba3206d6441c45c1d8c4f5a7d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12703

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_716`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12704

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_717`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12704 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `790a21c2c5bb1c66b5e73d9a5cedb4ea4195b9251dcb34a3c30106609fd0ad72` |
| timeout_runs_24h_v1/dbaasps_12704 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ca6ee74b8da2127e07913c822fa90b24178f26f7d75ed6d1db64ede2728acffd` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12708

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_718`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12709

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_719`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a95c7305b136659dc2a438b5c04c998798d23f906c6a2f738d481ebe635f76ff` |
| timeout_runs_24h_v1/dbaasps_12709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `dbbccaa78c17c273c30f4fe5bb89b37b1d95c07f518f6ab84700639387af7571` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12715

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_720`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12716

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_721`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12716 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `0cd10ac95e4a15968c7c4690f34ea7d0d138910e22884c9d85eee7d7b59f849e` |
| timeout_runs_24h_v1/dbaasps_12716 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `594d5b61bd6ed8eae61d303148c74a3897a800f8445d50e046a03779fdadd95c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12720

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_722`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12720 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1347709ff28641a1a1814d26b92e079c11f45e30d4a6bd1dfb71f787a6e86260` |
| timeout_runs_24h_v1/dbaasps_12720 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `db87fcef4351a4299440f5907af9a198f2f1294bd128cd33cd1e4c363d4911ea` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12721

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_723`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12721 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `9911b6ecb56535bfe15e28762ae49a76d11dbb0a2d15d4e70cf9f3bc96801245` |
| timeout_runs_24h_v1/dbaasps_12721 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9197de285ea08202e5acdc083c476bb920e0d7d2dbd2a84be3a4f1168174e7aa` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12723

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_724`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_12803

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_310`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12803 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3f73c2ad8bf0de44a4f92c960af8045dfaf39e49b12082bf06f6e21a1cd3507f` |
| timeout_runs_24h_v1/dbaasps_12803 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `598a49e84cf9c91bbd49b2b1e0865a71d2608dfe98b4be85deb822048db82f40` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_12823

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| three_unmodified_selected_v1/dbaasps_12823/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `6f2db9220e73fe23a1284c67521397cec45f581470a85b9db9cc51831ecf3a2b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_12997

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_311`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_12997 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `76309cb95a6cb1dae485f736ea47eab01f1c8cdc65fccc665dd649d3291ec500` |
| timeout_runs_24h_v1/dbaasps_12997 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `3c3b807af0f1d2f6957035b7dea0fca15b21536180c50788d5aae89c89746a1d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13045

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_725`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13045 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c100a534f2b4d7e6dab6a257ffd6c84a86eed2f80f1b3ac9e3e7e109d41a63db` |
| timeout_runs_24h_v1/dbaasps_13045 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6aa0958cc00a70737902bf87a189416e9f53e57c3ac6f99640b3cdf6a04ff9cd` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13075

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_312`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13076

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_313`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13077

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_314`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13078

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_315`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13079

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_316`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13079 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `642a20057e2b9e87bad33cf6cdcdb4d22451e411be99b888e65afcf6eb97eb1b` |
| timeout_runs_24h_v1/dbaasps_13079 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b4e49222f0a4f2eb74ab1ccd55ef52ce72f5e18522b99ae9280933c5136de77e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13080

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_317`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13080 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `08ee35fb0b0c8e18ae01a1ff0100917621da3443a3a9d2f7c07caad2d1549506` |
| timeout_runs_24h_v1/dbaasps_13080 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `dcb1c3aaf8687d5a78cbaa273c6328088f4f1dcaa4d9d37600014678f33b091e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13081

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_318`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13082

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_319`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13082 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `248eb09319c48c633faeddf8a45acd5691ec03a7ca25e0c1d3cf36dba291405f` |
| timeout_runs_24h_v1/dbaasps_13082 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e26948be2ea7f136829887d52d9ae3ed2381c210d74ff82181121847b9c320c8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13083

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_320`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13084

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_321`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13084 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `050b5bc0544e1aa0939614f56a80233b71fd47eab0bc10c77e730657ef6b8d8e` |
| timeout_runs_24h_v1/dbaasps_13084 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b861816d84d602fee864449bd73e8f0603f74aba6e2727b146420d7cb17744b9` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13085

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_322`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13086

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_323`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13087

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_324`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13088

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_325`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13089

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_326`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13090

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_327`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13091

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_328`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13092

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_329`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13093

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_330`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13094

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_331`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13096

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_332`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13096 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `651f7e8f602a11c33be7522baa2b60e0a2e101df2eb1eba0c6be3a6006be0f16` |
| timeout_runs_24h_v1/dbaasps_13096 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6c613c33f7c014b1ee2f4cfdf0efac4517fb9ee5a1b81af79c7f2d10d165a12b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13097

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_333`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13097 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8850c6cf80b018c73b93fa197ab3095059a55eef19fabdfa7e3298fed1aee98a` |
| timeout_runs_24h_v1/dbaasps_13097 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c36cd9db60a97c3c3d817728c1c6e36c97ba496fd67104bf7b123b41a2cb5bcb` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13098

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_334`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13098 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `33f3caffcf0947d5e200657a936413a237542f91d3cbf669acc500b63176b74f` |
| timeout_runs_24h_v1/dbaasps_13098 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a079ba001a04b9862cc3f058b480c0a0fca02a3617d57cd9ce220c775e62aaf2` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13099

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_335`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13099 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `70a07f211afc5cae2ee1376638c2bd2ec90297036d57bade552cb0122980a3b4` |
| timeout_runs_24h_v1/dbaasps_13099 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1e5a9927265bb16509289b7cb52a16f9bec1423c769bda2c854f7f6c4f1c6652` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13100

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_336`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13100 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `787976a831a08403587b088b6616571bdf9290eb0608b49aaad36e6a956cadfe` |
| timeout_runs_24h_v1/dbaasps_13100 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c3d12a5f9c358534823fd2ddd9563d85bccd99f5526db9a87067f0e1f0a91f96` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13146

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_726`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13146 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `70b827e93b7fd67de9db831494b1dd0065935405a0551dcfc125f09bdfa1022c` |
| timeout_runs_24h_v1/dbaasps_13146 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d7c477a580ae1f4b89e5ef8401c0bfa445088642b69c20d246d18c6981285c03` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13183

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_337`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13190

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_338`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13356

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified11_loose_fallback_v1/dbaasps_13356/direct_best_gnorm | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `9d9c1f0c616470d23d6dc7190dfd1cd9a6ed55337310b031b6ee6eb5de4be237` |
| unmodified_trajectory_scc_array_v1/dbaasps_13356/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_13356/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_13356/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_13356/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/unmodified11_loose_fallback_v1/dbaasps_13356/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13357

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_339`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13358

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_340`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13362

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_341`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13363

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_342`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13363 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `da11142ecf40f00f353fa3bb953331ee7afa1907e362de03616668475269e36c` |
| timeout_runs_24h_v1/dbaasps_13363 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `eebaae873b50dab17df405215c0e5a378f7c8cff0b7ee6c7d4fc758902af217b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13364

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_13364/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `f5d69e59a792f28309c84e139b9361700a7b7e08d216c9ee6f7f16b39c6c0db4` |
| unmodified_trajectory_scc_array_v1/dbaasps_13364/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13365

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_13365/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `20a101a129e1f6aeeaa6fa4fec580a90e8aad35155796479a78066ee5f675f77` |
| unmodified_trajectory_scc_array_v1/dbaasps_13365/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13366

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_13366/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `8a650ba693f54459c3efe9a687e972b329ba1d4ecd2e1b510965d585f6909cc0` |
| unmodified_trajectory_scc_array_v1/dbaasps_13366/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13368

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_343`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13369

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_344`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13370

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_345`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13372

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_346`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13373

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified11_loose_fallback_v1/dbaasps_13373/direct_best_gnorm | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `160bf9fa95ee03252e3d051e67b5cc7d1c0231a68ba17460d83f19f36d68cbcf` |
| unmodified_trajectory_scc_array_v1/dbaasps_13373/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_13373/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_13373/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_13373/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/unmodified11_loose_fallback_v1/dbaasps_13373/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13374

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_347`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13376

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_13376/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `0d34e3c68ff9cfc0a2765d4aa080e7d61a39ed593ac2cce78a5561823115d5de` |
| unmodified_trajectory_scc_array_v1/dbaasps_13376/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13377

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_348`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13377 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `19babecd373007024c1e769cc5e98cdc606f3fbde4bcbf902dd5286d197d9634` |
| timeout_runs_24h_v1/dbaasps_13377 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0815e7303ec8b06011c5852b3f78e70b13c7140203f846ed91c45fbd7c36463c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13378

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_349`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13379

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_350`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13389

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_351`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13399

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_352`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13463

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_13698

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_353`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13733

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_13827

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_02`; audit `PASS`; SHA256 `f9edff9fa070aa02efee94a4d16e07b6d580b01ac70dd2b4ca1cd63ab137e93d`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_02 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_13827/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `f9edff9fa070aa02efee94a4d16e07b6d580b01ac70dd2b4ca1cd63ab137e93d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_13880

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_727`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13880 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `de0008ed04be73d4d81c4b905afbfd2a54909cb95f4105c62c66c3737ea747c0` |
| timeout_runs_24h_v1/dbaasps_13880 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `5a299db2e5cab455fcb9e7e15981c0945bdc82007e3beb333f9c1262aefc5573` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13911

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_728`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_13911 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `27f5ad8b2726ec1d370a575091b8dd7bb48428d220d09b5f5094d397d2e8034b` |
| timeout_runs_24h_v1/dbaasps_13911 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e28a569ee3f0ef716c5d0b3ef5b86195f69abdc59fdebff58215dcf7fc55bfc1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_13913

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_729`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13926

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_13926/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `055c90d0254e425ebf3b480993b058fac5888cff0baaa668f9a5bbabe7ffc99c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_13933

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_354`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_13948

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `4ad6b76c05fbbde2f0a3b3c26114052ba2dcf415272a3e2587c1bc309dbd821f`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_13948/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `4ad6b76c05fbbde2f0a3b3c26114052ba2dcf415272a3e2587c1bc309dbd821f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_14003

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_730`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14003 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ed87ffae5b2943d3cfe64d69973b5ca1f1866f8949e35a0d65360c3a8a42d4e3` |
| timeout_runs_24h_v1/dbaasps_14003 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c62a1073a2bb72447b87de0b6e386a068bbcef46b65de263978c0d56ac4a5727` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14004

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_731`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14020

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_355`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14021

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_356`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14024

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_732`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14028

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_733`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14028 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5f1f651533ed7faf1968221a912247c20e4ef7187d1e92d2fb36881618b58f0a` |
| timeout_runs_24h_v1/dbaasps_14028 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9144cd3a3537e743035f7204d622b67de83e3db8f9be1fb7f9cb006dac0f917d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14082

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v4/dbaasps_14082/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v4_24h_loose/dbaasps_14082/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_14082/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_14082/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_14082/gfn2_final | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `a6db6fe2a171682fddf4f6e59c61bdaf31486975d679c0a685c80cd4dda11914` |
| amd9_non_scc_recovery_v1/dbaasps_14082/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_14082/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_14082/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `d7777024da6b18a4cb71b57234a36dd20e4b8e9a01e2836ed183e400d9e1d6f1` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_14082/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 7; full paths in the original scheduler-log index.

## dbaasps_14099

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_357`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14100

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_358`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14106

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_359`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14114

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_14114/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `21cb2febc43b6462336787b5dd474599e434076eb5f1141321f48da2b72a7d2c` |
| unmodified_trajectory_scc_array_v1/dbaasps_14114/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_1414

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_1414/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `e2a31088a57fa826c8a8bd61ab67835cf03ce04a9349cd359649f34fb2696d0b` |
| amd22_scc_trajectory_v1/dbaasps_1414/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_1414/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `407de1cbfdb162145184733643e38e0618ec37c62936e6ed3fb28ebad3083dea` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_1414/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_14140

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_360`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14140 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `846871c68cda48c0b396f90a59e7228153a2bfc0b8c2fcdd03c82483f1e07dfc` |
| timeout_runs_24h_v1/dbaasps_14140 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b364d4aaf76e4a996f674c675988aa843d9b1fb54b83a4db12e7d4ad34eeb766` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14156

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_734`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14156 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `bcbacf2488e9131c81b51297c6ae7f76a93c7fdb47a589727a7efc482dc11bd5` |
| timeout_runs_24h_v1/dbaasps_14156 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `63757d634e496d25e1e3d1f4921dbe80791991bc7f0cdda42f2c3bfdb5276d2a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14157

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_735`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14157 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `29790cef6012afa7e885d3630103a2043578cd68f17fb46bffac82695c2892f0` |
| timeout_runs_24h_v1/dbaasps_14157 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ff15dad955a21a7de5c37f1bb40b315636758a3c0691e4cd4f0774f2157d87f8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14158

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_736`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14158 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b3323f31515ed7ff3aa26ae4fc69c10374b0a361a566f48a82c965c7a141a6b7` |
| timeout_runs_24h_v1/dbaasps_14158 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `7c1aae669ced2124c217d40f912ab3b0faba37aba971628f01cdf8917acff9d4` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14163

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_361`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14165

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_362`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14165 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `dda6fd703ee3631fd936d803e66cf08fd1b58fbdec7b0691bed039d37369c504` |
| timeout_runs_24h_v1/dbaasps_14165 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0706b4cfe9f3aba6365173c99deaa43acb8b2af8608adfb96e51c3fa3ca624f5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14239

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_363`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_14239 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `326399560c3117ce93dafb2b7882a822a4a822f3371af79f7a0ebc142bf83cc1` |
| timeout_runs_24h_v1/dbaasps_14239 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9f17508351240ae7ab23eaaffd1e3ab761de5f4e8e7ccd935c84a46f878fd5e4` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_1425

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_737`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14277

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_364`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14325

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_14325_alternatives_v1/candidate_02/dbaasps_14325/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `dbee23a5007f83190b125b86fc97854b75b8b0aebf22cf90dde9a539d6c4aea9` |
| msa_free_14325_alternatives_v1/candidate_02/dbaasps_14325/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `b0973d973ee443acaa99d3d766bd759c2b76c8c39db3489510e7be3a20919012` |
| msa_free_14325_alternatives_v1/candidate_02/dbaasps_14325/gfn2_1000K_sp | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_14325_alternatives_v1/candidate_02/dbaasps_14325/gfnff_preopt | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `81eeedf1c406c4f401f02f7844d2e6e2eeb5d46a8cb5e5225a8aa5bfd9d9c88c` |
| msa_free_14325_alternatives_v1/candidate_03/dbaasps_14325/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `2af54491b3b8b793743c2e0430bc1a76be624ec90a3232af5554e20c442d6b0f` |
| msa_free_supported_fallback_v1/dbaasps_14325/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `ef0c7b289a277152475eb0df8ae4939515e93d7e55d72978932de110050c5276` |
| msa_free_supported_fallback_v1/dbaasps_14325/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `ad36702f71b746cc1d95140bf58c5a249ff56bf6c4ee8ea04f22cfef3545ce6f` |
| msa_free_supported_fallback_v1/dbaasps_14325/gfn2_1000K_sp | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_14325/gfnff_preopt | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `67dad2546333e0cbcefafd8897051b8ce93831f00d18b5d5aac6783754e1860c` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_14325_alternatives_v1/candidate_02/dbaasps_14325/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/msa_free_14325_alternatives_v1/candidate_03/dbaasps_14325/result.json`; status `XTB_CONVERGED_QC_PASS`.
- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_14325/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_14326

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_final4_fallback_v1/dbaasps_14326/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `173e7caa311f77cd441d99c81cfcae9bb3d4c33dc1f6ccc8333fbf481db7bb66` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_final4_fallback_v1/dbaasps_14326/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_1433

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_365`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_1433 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `25245194b1122ddb204e95e0f80badb32484cd17e7cdfd3bb32d772a3418ce9c` |
| timeout_runs_24h_v1/dbaasps_1433 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a868995ec11b8b7ce0461f7d85caf7465b7110aebb59dea8fa856a73aa520b26` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_14340

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_final4_fallback_v1/dbaasps_14340/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `518824b89772acbbc9d7d0c33780cfa006387f3a83a49e48e4c169c7ab71def6` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_final4_fallback_v1/dbaasps_14340/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_14394

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_366`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14401

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_367`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14404

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_368`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14419

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_738`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14420

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_739`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14426

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_369`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14427

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_370`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14678

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_371`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14867

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_372`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14868

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_373`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_14869

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_374`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_1490

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_740`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15029

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_741`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15045

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_375`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15046

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_376`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_15046 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `50a733a348673fe3b5158c3c30d91d359f3e58014fea1de53e20bf65d912cfab` |
| timeout_runs_24h_v1/dbaasps_15046 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `93c72aa731c72cb25e42cc8ab705242cc8d26f9296abc2d620f1bc959f042220` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_15089

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_377`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_15089 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `bcd7692c73a3d7ad74244e71b1e7ab929fba314f825536b8afce3c92b856f94c` |
| timeout_runs_24h_v1/dbaasps_15089 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `19d72108b7dfc0758b28901aaaed1297fc2a5588fefb0c64d124745b1aef6d4d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_15091

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_378`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15114

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_15114/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `608ec7658e8fb5aa7109cdffa48eb2039e92f271c17410f6ba0e4faf2171ee76` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_15115

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_379`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15116

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_380`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_1541

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_742`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15577

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_381`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15606

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_382`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15607

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_743`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15608

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_383`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15609

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_744`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15622

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_745`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15627

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_384`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15842

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_385`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15893

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_844`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15894

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_845`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15895

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_846`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15896

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_847`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15897

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_848`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15898

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_849`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15915

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_386`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_15957

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v3/dbaasps_15957/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_15957/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_15957/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd4_original_loose_scc_v1/dbaasps_15957 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `da23007941871ab99e1f3200f8923387e774d02ec30bb26355a03875dc69503f` |
| msa_free_supported_fallback_v1/dbaasps_15957/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `73aa73a4fce82aeddd381a7931a892730528f6e8bc4c36139ff11c794b29f23f` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_15957/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_16020

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_387`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16096

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `ed330fb80c8072c382df672479dc52047e00ca5327b2197ca70112117c9c4cb1`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_16096/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `ed330fb80c8072c382df672479dc52047e00ca5327b2197ca70112117c9c4cb1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_16139

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_388`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_1616

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_389`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16169

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_390`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_16169 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `2ffebdb7ef40a8944aa606efdd189ea27070f1a9ff9cec620aebd9b3d46f7447` |
| timeout_runs_24h_v1/dbaasps_16169 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e5c912f2550921c713e6d0ec384aa64b59c8da6d01694d671b3cf2fd77ca1360` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_16202

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_391`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16331

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_392`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16332

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_393`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16333

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_394`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16354

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_395`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16355

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_396`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16356

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** act_amd; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_supported_fallback_v1/dbaasps_16356/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `c387a38f850758f7cb41dae96c5dc1cf8fa9aa615923b934c0175238ca4daf36` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_16356/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_16415

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_746`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_16415 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `7cddc6eb979e8857b62aa7c1925b0e86f85a189cc7826e371236fed5aba80a24` |
| timeout_runs_24h_v1/dbaasps_16415 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `75884bfc78c9ced1ee3b4324a7a27be8143891f7e32c1501236747974abebfbb` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_16419

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_747`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16422

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_16423

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_748`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16426

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_749`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16427

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_750`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16429

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_16429/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `b1b251c897632513561c1c171780655fa694725edca76ee25282883f77a7546b` |
| amd22_scc_trajectory_v1/dbaasps_16429/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_16429/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `107e5c47b13d21bd7af4d2610212c6e325623c20086e3840b399d226156d36a4` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_16429/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_16430

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_751`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_16430 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `34d8b1eb3aca14053eadfdb5e9a19a4e2a77cc6b70f5c36fb8fc90a5cea075e1` |
| timeout_runs_24h_v1/dbaasps_16430 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `3874952a994cd3df664df2edd1cb8bf43dc3df3a9c9c5d4a02190a860248ba8c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_16432

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_16432/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `bd18a2fa4ddf5cb9d5401e306f994ecc262ee89aa0b05f65bbd655a6760ff7a9` |
| amd22_scc_trajectory_v1/dbaasps_16432/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_16432/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `4df9ac916f4b7af0c97ebe07f213a7cecd6b5efcc43bdac89a6c31daeaf4e896` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_16432/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_16433

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_752`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16486

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_16486/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `b28a4404e03c37580bf59f8e20398b12d35895de7518421ed4bd13f5259839b9` |
| amd22_scc_trajectory_v1/dbaasps_16486/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_16486/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `99ae9db6abff481dad4078486aadb1c084c4fbfce355b0d0668f7a5da491877d` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_16486/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_16488

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v3/dbaasps_16488/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v3_24h_loose/dbaasps_16488/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `7bf1fa78308e5f7df8fbf8c30f4f273c0f3559f1b4ed05135568dea772fe7152` |
| amd22_scc_opt_resume_v2/dbaasps_16488/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_16488/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_16488/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `04d6c26dc7414e5bdfcc7d343a020f1317e2616669b9cb09a7db3fc9aabeafc7` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_16488/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 7; full paths in the original scheduler-log index.

## dbaasps_16645

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_753`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16647

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_754`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16648

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_397`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16649

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_755`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16654

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_398`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16655

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_399`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16847

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_400`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_16847 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `fb71aab162d1a03114c88d5970b92eaf4c4e178d9b78cce1933654c590ef22d9` |
| timeout_runs_24h_v1/dbaasps_16847 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d98f0024d595ffe35da530c466f6c9d4968f55318cf4a99a3698e6c5c77c84cc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_16977

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_401`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16981

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_402`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_16986

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `a00e0315794a8f716d096397fa1ec29cf18246fbcad3c0be785c5fadf7db02d5`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_16986/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `a00e0315794a8f716d096397fa1ec29cf18246fbcad3c0be785c5fadf7db02d5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_17078

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| three_unmodified_selected_v1/dbaasps_17078/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `03e4f27d1d54533b53714bc15a9a4ba167ea09a4ecc348ff6410556af609c0f1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_17093

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_17100

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_17101

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_17102

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_17151

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| three_unmodified_selected_v1/dbaasps_17151/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `022182a2e5dc7b71a20c6caa96b15e4b8e0e3d9675a005435f19fa0d641dbeff` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_17179

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_17179/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `0a6e8ec19b19d9b32940a4a89498f7c487c94cabc5814670e5501a7a2d4e1fbc` |
| unmodified_trajectory_scc_array_v1/dbaasps_17179/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_17323

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `ba9d42697d2dbba05f6a7bfe0c29b5f012db6cda3c4ca844699edd13a85a2f7b`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_17323/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `ba9d42697d2dbba05f6a7bfe0c29b5f012db6cda3c4ca844699edd13a85a2f7b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_17340

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** act_amd; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_final4_fallback_v1/dbaasps_17340/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `22e4d067a7d7d372103cccd8a54f74499cb675d7a308f1939eff25a46850c785` |
| msa_free_final4_fallback_v1/dbaasps_17340/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `72755c8165cfc0f57fc2af222da178c25b70e83049a9d0c51d5f9ab37a89f34e` |
| msa_free_final4_fallback_v1/dbaasps_17340/gfn2_after_gfn1 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `938ca4757c2077a7349f6db8e012568d1a94093457c1398b0d91e0603924c12d` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_final4_fallback_v1/dbaasps_17340/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_17344

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_17407

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_17407/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `2f7cb6ef9684cace01c4b6461bef8f9299f2378dcf19ccda4a1eb9e260859de6` |
| unmodified_trajectory_scc_array_v1/dbaasps_17407/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_17436

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_supported_fallback_v1/dbaasps_17436/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `f6f964305af4890af388ef98ebbd5aaf770e9503231b9996d6a7bb212d2bd581` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_17436/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_175

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_403`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_175 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5ff37fa2ed8124aa6db023db104aa5cd39e92b7cc5b245b2ac2921fd386ea929` |
| timeout_runs_24h_v1/dbaasps_175 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4dba514feac9f110c56f13c9e928642cf170522be9f13072989df08f2fe4b797` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_17574

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_404`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_17618

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_405`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_17619

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_406`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_17622

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_407`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_17665

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `3861031682b05cf800ac0b4876a4720652207c56dab2799a573d65a002ebdb08`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_17665/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `3861031682b05cf800ac0b4876a4720652207c56dab2799a573d65a002ebdb08` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_17745

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_408`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_17745 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5fcf5323f8147b7baf4c9afa426c7f0ee26a0dcfc5921945ea01b7cc553054d8` |
| timeout_runs_24h_v1/dbaasps_17745 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `eefdda785832864584cce00288a2f199d286b3419b6d337181a1b917aebd9071` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_17748

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_409`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_17748 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `89747943592896a1dc7727df1badf7949ed2aceac22f7e6f3ec98ad3adaa126f` |
| timeout_runs_24h_v1/dbaasps_17748 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `56894bfc6d65c2b621c8443dc500ecb756fe582167917129fa36965bad684e97` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_178

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_410`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_17934

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_17934/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `6f067379667c0a558ff8a5cf6a485be380cf5d39d840e3c61a8414ce8f6bf5ed` |
| amd22_scc_trajectory_v1/dbaasps_17934/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_17934/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `ca39d304aa9a638c65afddaa79a9c735b790033e3e6364299ffcac8325b18ba8` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_17934/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18051

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_756`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18054

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `addb8162376834c743fe423ee106400cffb36bfce9fc2901f5c7953faea88f70`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18054/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `addb8162376834c743fe423ee106400cffb36bfce9fc2901f5c7953faea88f70` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18056

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_757`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18070

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_411`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18071

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_412`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18072

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_413`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18183

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_18218

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_02`; audit `PASS`; SHA256 `4eb04c7fdf3f149fa0f90cf8251e3608315b22bb20df146553acf71886b2c04f`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_02 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18218/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `4eb04c7fdf3f149fa0f90cf8251e3608315b22bb20df146553acf71886b2c04f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18220

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `08bbb1102636fc6eaae5f24941b86f5e6ee2be2801a4df43b1d684924669bfa3`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18220/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `08bbb1102636fc6eaae5f24941b86f5e6ee2be2801a4df43b1d684924669bfa3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18221

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `853f02722396c48b5829d65d35d50e26486e9db37e55b4d338cf4d348c6bcad0`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18221/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `853f02722396c48b5829d65d35d50e26486e9db37e55b4d338cf4d348c6bcad0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18222

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `236e633f5852fbc4bf5ef7b1e48c37ddfc5695aa620196768be5679d9eb960cc`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18222/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `236e633f5852fbc4bf5ef7b1e48c37ddfc5695aa620196768be5679d9eb960cc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18223

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `7d1ac026c354d5fbda3e1c1dd1502038514da5214497549901c314ba088de366`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18223/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `7d1ac026c354d5fbda3e1c1dd1502038514da5214497549901c314ba088de366` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18224

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `e2371ad9172055e71fc692585f7194d41485a24507e01fa88ce4ab68656994b1`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18224/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `e2371ad9172055e71fc692585f7194d41485a24507e01fa88ce4ab68656994b1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18226

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `b3480bc5ddd65d6397f80807b95e45c1ffad8e676014a690257a57cee11ae988`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18226/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `b3480bc5ddd65d6397f80807b95e45c1ffad8e676014a690257a57cee11ae988` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18227

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `5d987f7f2b353df53479aeea4c41de1f8c283aeb4ff8934b28322ce1d71d216c`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18227/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `5d987f7f2b353df53479aeea4c41de1f8c283aeb4ff8934b28322ce1d71d216c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18228

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `cff68b644b4f892dd1544e9b179e1014c7d8ffa52789cf7f5a5bd1b594e99260`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18228/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `cff68b644b4f892dd1544e9b179e1014c7d8ffa52789cf7f5a5bd1b594e99260` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18229

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `4e52d33d62fcc873552371db226d67a3bd2b7a53e3388ea7df3fcfcff0f74ba7`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18229/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `4e52d33d62fcc873552371db226d67a3bd2b7a53e3388ea7df3fcfcff0f74ba7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18230

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `e93794621d955e9dac16401edf459fadd8170047ccd136d384a9e23e6215b068`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_18230/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `e93794621d955e9dac16401edf459fadd8170047ccd136d384a9e23e6215b068` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_18590

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_758`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18591

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_759`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18609

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_414`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18631

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_760`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_18631 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `03090adda7cb0304a6c8c111e5d0054e4d23de985e2a8f1ccbd24c9be86865a1` |
| timeout_runs_24h_v1/dbaasps_18631 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `116e656ce4d27256de934f04ca79071f0f4409d439790a977ee90073756564e6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_18635

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_761`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_18635 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `070d97c98df822fe7fb31c17e22610c6eeab0ed23474aa2ccc77e974860b0cbe` |
| timeout_runs_24h_v1/dbaasps_18635 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c00fcaa2ca6e39e3efe44b73c5c9984056f74f6b405c753896c0e68b3e8ae189` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_18637

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_762`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_18637 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8ee373394d3e664ff3fd8f90227da63d20b8611361391398ca1b376aeed708f6` |
| timeout_runs_24h_v1/dbaasps_18637 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `2a552dce76b5bd60b2a9e024ccf6c385e13fe065f298deec8a0380d1050e244c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_18640

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_763`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18641

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_764`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_18641 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c515aeeda333b82ec4560018605c157746e826aacb89820517acc76c1271eec9` |
| timeout_runs_24h_v1/dbaasps_18641 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `882b5b6b5ab9a9582b5185b77428ff1aca8be8e80b3b8f7497e1850a098c0bae` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_18642

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_765`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18644

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_415`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18704

**Evidence classification:** `TECHNICAL_QC_PASS_WITH_TRANSCRIPT`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**Independent audits:**

- `INDEPENDENT_TECHNICAL_QC_PASS_REPORTED`; evidence `TRANSCRIPT_AND_FILE_MATCH_NOT_FROZEN_AUDIT`; file SHA256 verified `True`.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd18704_gfnff_sh_restart_v1/dbaasps_18704/gfn2_final | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `846ae42777bdc545da1c594965c23222f6677650378c3bb1dc151881871a504f` |
| amd18704_gfnff_sh_restart_v1/dbaasps_18704/gfn2_sp | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd18704_proton_recovery_v1/dbaasps_18704/constrained_gfn2_300K | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `f4c53d556a56826d46f0e9c5c99fcf3564dd34ad17b75cb0324341cd42f3d480` |
| amd22_scc_opt_restart_v3/dbaasps_18704/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v3_24h_loose/dbaasps_18704/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_18704/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_18704/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_18704/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_18704/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `73452b5f5bb34b2fa42f006bde6f0586537655bfdf1e7071429b4bf07352f178` |
| amd_proton_retention_v1/dbaasps_18704/job_20595419/constrained_gfn2_300K | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd2_final_fire_recovery_v1/dbaasps_18704/job_20695178/constrained_fire | GFN2_XTB | inertial | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `61fffc377016fa05d504275bc540b5c4c2f2a2000d7c027553633e811fec1744` |
| amd2_final_fire_recovery_v1/dbaasps_18704/job_20695178/unconstrained_fire | GFN2_XTB | inertial | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `85593d39a17e1c2f41705c6af25a9cead1ca573c8e22311684afa381190e3d3a` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd18704_gfnff_sh_restart_v1/dbaasps_18704/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd18704_proton_recovery_v1/dbaasps_18704/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd2_final_fire_recovery_v1/dbaasps_18704/job_20695178/result.json`; status `FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT`.
- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_18704/result.json`; status `NO_QC_VALID_GFN2_START`.
- `data/qm/msa_free/xtb_recovery/amd_proton_retention_v1/dbaasps_18704/job_20595419/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 11; full paths in the original scheduler-log index.

## dbaasps_18707

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_766`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_18707 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `7174d5527a22687daca7aeb0e2f8c3f29bd6d0a4dc34c5e6d220ec6255f9651f` |
| timeout_runs_24h_v1/dbaasps_18707 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `dd11c65497c71daec893d70142c0f5a850ed7f6fd561e1909d7a109663e9d255` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_18709

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_767`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_18709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `7c541bf0b30b0c7a5232bf1ac98709dfb418207f3adc5f9e324ea14632f85ab6` |
| timeout_runs_24h_v1/dbaasps_18709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `853c85f7be90e5b1b2302f207ff75c081690f47d64c243e24c87d25db89c6dae` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_18710

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_768`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18746

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_769`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_18747

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_770`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19015

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_416`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19016

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_417`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19017

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_418`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19134

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_419`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 9; full paths in the original scheduler-log index.

## dbaasps_19135

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_420`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19136

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_421`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19137

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_422`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19140

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_423`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19141

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_424`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19142

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_425`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19143

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_426`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19144

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_427`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19153

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_428`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19154

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_429`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19155

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_430`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19156

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_431`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19158

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_432`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19193

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_433`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19196

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_434`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19197

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_435`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19204

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_436`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19206

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_437`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19265

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_19352

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_438`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19353

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified11_loose_fallback_v1/dbaasps_19353/direct_best_gnorm | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `7d3eadbfddd5eaac3feb54140b6a0808df2d789dbb3e5613ecd59b897e48888d` |
| unmodified_trajectory_scc_array_v1/dbaasps_19353/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_19353/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_19353/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_19353/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/unmodified11_loose_fallback_v1/dbaasps_19353/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_19370

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_439`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19400

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_440`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19631

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_19645

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_441`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19677

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `40df53a031e4e22885925cbd1fd341277d763b6f3ae99376a0bdd8158dbe02b6`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_19677/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `40df53a031e4e22885925cbd1fd341277d763b6f3ae99376a0bdd8158dbe02b6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_19699

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_771`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19700

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_772`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19867

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_19867/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `4002c505a7ab668021f2a3c1a67cde8cb9b3254a1c02284ecf316c28e82f0d69` |
| amd22_scc_trajectory_v1/dbaasps_19867/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_19867/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `b941ba3f8c65c96c173c70ed528473a7effc89f08f3a267e8983298c00b6c91d` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_19867/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_19890

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_442`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_19985

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_19985/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `fdd800ef619200246124c064ebb4ab65ad7db0706114534bb062dc0aa0f9449a` |
| amd22_scc_trajectory_v1/dbaasps_19985/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_19985/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `3a7451576035899c812c04561c1c3fd92591f0be7e4d68f1eeeaf501913d4433` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_19985/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_20020

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_443`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_20020 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `85770542663431b980c6e3dee0b470826936c18c487f112d11c41224ceb13a0f` |
| timeout_runs_24h_v1/dbaasps_20020 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d9b3d5b46e12dbca23eda97f4fc4518f01bd086b86d68dc95bfc4f9ece0005f0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_2018

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_773`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2019

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_774`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2020

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_775`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2030

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_444`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_2030 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `0cd5209c2b1966e520e9dd4614a787b80ab94f8b323cc3809131db1afa52fe67` |
| timeout_runs_24h_v1/dbaasps_2030 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `06c9a7eddf1fe8ca05526400540d316b3f63267cc05348e4ac3b507d320c5abf` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_2032

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_445`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20329

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_446`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20371

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_20371/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `c9f80eb85dd20b24837698b462fafa7acb8f8dbe9e07f21b283521425f9629fa` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_20535

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_447`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_20535 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8122a2abe1d393bffa94b8e1a33e57a0e97dbaa028f73e325e7594a72982df90` |
| timeout_runs_24h_v1/dbaasps_20535 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `02fb42213e4a7689429d1e04033317451108aa0d56bd5e606a61ae6d080da78f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_20536

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_448`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20538

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_449`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_20538 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b2c5889cbd10a67ca33a4e6d3dd7b3a62a2c112294e120e33caad121715f87d9` |
| timeout_runs_24h_v1/dbaasps_20538 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `20aa02016d30cff1c0620db4562543e5c08d05721b5eaead2c981beba0a2b650` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_20541

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_450`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20616

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_451`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20786

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_452`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20813

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_453`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20821

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_776`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20822

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_454`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20825

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_455`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20839

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `8e329b8d2ab63b007e622f09588eaf600b5432140c749173b45198408f0ae7f3`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_20839/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `8e329b8d2ab63b007e622f09588eaf600b5432140c749173b45198408f0ae7f3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_20840

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_02`; audit `PASS`; SHA256 `d6e4ce5e612ae0075d7f7095e74f98223c43c9d7a84e791e40601fb21d748dcf`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_02 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_20840/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `d6e4ce5e612ae0075d7f7095e74f98223c43c9d7a84e791e40601fb21d748dcf` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_20841

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_01`; audit `PASS`; SHA256 `aa900532803cdba5c83db03dde5fe01ee8f46c1918e1de48cf59a2d4f1728c88`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_01 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_20841/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `aa900532803cdba5c83db03dde5fe01ee8f46c1918e1de48cf59a2d4f1728c88` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_20842

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `530743b51d68a73b1cc7c50a71b1e9d03fe4e8b6dea65ab380e2f4b9a61cc64c`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_20842/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `530743b51d68a73b1cc7c50a71b1e9d03fe4e8b6dea65ab380e2f4b9a61cc64c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_20885

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_456`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_20952

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_777`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21005

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `2d643e8564e190871b3a1196bff11110e476cf70cc1268d957077f43caaff0d1`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_21005/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `2d643e8564e190871b3a1196bff11110e476cf70cc1268d957077f43caaff0d1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_21007

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `211927c00c7c2946fa067739dfcbfa46a3b93cb22fbf7adb2a817435c97b27ac`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_21007/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `211927c00c7c2946fa067739dfcbfa46a3b93cb22fbf7adb2a817435c97b27ac` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_21078

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Original ORCA task:** `19516671_778`; state `FAILED`; exit `1:0`.

**Recorded retry families:** failed_runs_24h_v1;failed_scf_runs_v2.

**Retry completion-marker families:** none.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21078/xtb_gfn2_alpb_v1/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `362073cdb766e037aad6f3115b29a072e6983f656b2084a8062714c30902e588` |
| dbaasps_21078/xtb_gfn2_alpb_v1/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `e2c9bb697b1a6afbf78fc7fba0eca4e749ed05d725d8ad17685f2323df052645` |
| dbaasps_21078/xtb_gfn2_alpb_v1/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `5e5656c9baf108f1a04ec3ce2d86eb73d56a76b6d4d546762a882775fc4995a5` |
| dbaasps_21078/xtb_gfn2_alpb_v1/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `a78ae26aa14987dd78c8c8299e37c77e944bd67f60005d689007a0ad2090e2ce` |
| dbaasps_21078/xtb_gfn2_alpb_v1/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `27b106c5a15d76c61abbb4877219945bc752017d9940f6799382e21f3679073d` |
| failed_runs_24h_v1/dbaasps_21078 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `cff41ebdb03ed5b398a6d625c7a965e61e868ae81962486d7c04127578e13c34` |
| failed_scf_runs_v2/dbaasps_21078 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `cff41ebdb03ed5b398a6d625c7a965e61e868ae81962486d7c04127578e13c34` |
| dbaasps_21078/orca_native_gfn2_alpb_v1/candidate_04 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `8328790e646b999cd15533c77563ff52e2540a9cf8511da27c830c5093cc9feb` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v2_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_21078_candidate04_from_xtb_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaasps_21278

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_457`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21279

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_458`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21279 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8336faa135c9cfe2a92bd34148a1b56ede6b80e8176034242827de2fe70d8f51` |
| timeout_runs_24h_v1/dbaasps_21279 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9ea254d228839bad7aa3a54d466755511876db14ff076cf23e114933e42ef8b1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21280

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_459`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21284

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_460`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21285

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_461`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21308

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21311

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_779`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21312

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_780`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21313

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_781`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21314

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_782`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21316

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_783`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21316 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5a0dc74c5cd6a144b3be098f7132e404a1741a28f7b5c5b24231bffcc535dd5c` |
| timeout_runs_24h_v1/dbaasps_21316 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `71134d08be21af151cb6ed84bf36b3ab637ae0905a6e82200e0c24370edf48e8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21317

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_784`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21318

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_785`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21318 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8936b163ea688729f736ac940d2abd732ad9c247bd957a89d86cb510918aa0db` |
| timeout_runs_24h_v1/dbaasps_21318 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c4883f42e63806008a128137d47ea11e52dbc3d342d9b8e794c3d5b61f0db511` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21352

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21386

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21387

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21388

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21389

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21390

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21391

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21392

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21394

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21395

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_21462

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_462`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21463

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_786`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21463 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `82dc7dee52a9d14bea420f7c365be5231b76a5c53834fd85b6ad3490993b5fd4` |
| timeout_runs_24h_v1/dbaasps_21463 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `28af84567ffba64c8c579424438cf92121c42dc8abccf7cf50524984884209dc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21464

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_463`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21465

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_464`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21467

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_465`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21470

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_466`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21471

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_467`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21471 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `47b513dfcd12a02346597b9957e2b97259a2a99c6378a6127d74f78ce0632161` |
| timeout_runs_24h_v1/dbaasps_21471 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `10518a1fedc378a33c7daa1644500e814434173094997e16dd599ab244b2fb7a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21472

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_468`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21526

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_469`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21526 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `257c2a2192ec24b0c0148c780efa7e658c471e5551b8ec235b65e1e201e8fb83` |
| timeout_runs_24h_v1/dbaasps_21526 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4e15101dd7467b80408aef6d32b14ae320cca2013837fabe534af42abb045223` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21527

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_470`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21528

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_471`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21528 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f324c113dcca806318a5a6db484d94f27fd59b3d77f207733cdf5a1c521b3663` |
| timeout_runs_24h_v1/dbaasps_21528 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a183d99c9c64ed168793c8f94bbad5da933f882e9ac2f84356750fc9c3e17621` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21529

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_472`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21529 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `20a2204233958e5884422d666259659b6409535b8b7af67347203141fdf5cb6b` |
| timeout_runs_24h_v1/dbaasps_21529 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1d3e5321d4c8756734aa2f8e4c2d448e7e55d73f490e1c0a66ec905a90308be9` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21530

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_473`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21530 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `12a5b6473413fa697943e55519358f4b3b1e35f34b125dad715f0e7e574d1e8e` |
| timeout_runs_24h_v1/dbaasps_21530 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6fc8189b4f61c9e1948bee55c076530ed2ac8223b8ae539f14a85d47e26d5eb3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21531

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_474`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21531 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ce606d205314e4dc00f9858a06f23a9201e962e8138899cd09c12585427fc9ad` |
| timeout_runs_24h_v1/dbaasps_21531 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `84b3bcac7bc8edd888168628ccca5ef965b45e30bc7e1847862f33df554f98da` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21532

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_475`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21532 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b918e6ecf1422096dec1274b20fea0d9c4d47f40d5a7d2939efa64649316fc9e` |
| timeout_runs_24h_v1/dbaasps_21532 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `96a59a6bf700e3f9a48ff425a931b8730027c88244049b663dc38afe0ff4cacb` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21533

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_476`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21533 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `9afe985b4616815dd864f175985caca63c4f47ac01ad1fc10b7606fc94aeb85d` |
| timeout_runs_24h_v1/dbaasps_21533 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c3fa0c79e666020df8596d7025bac2c4482dbbaec6fd007ed31b582a66b5522f` |
| timeout_runs_24h_v2/dbaasps_21533 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ced7136a8917e14561c524494140374e0d91515813ea0f9e296b1af9bc759ae5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_21534

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_477`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21534 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1abe7a7acb6ca0c4ef5f284686b27ff2e1f3913bba10c52e746229d099f9f68e` |
| timeout_runs_24h_v1/dbaasps_21534 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e9e620b668b64723aae1db2cd397e52b814767c8975759794620122fe124d469` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21535

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_478`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21535 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `62c12fa1ba06a8e1fca52c70d73e8a17d7b95f6a6107f0b5231ce85b30265463` |
| timeout_runs_24h_v1/dbaasps_21535 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `42cd417160e73535e5eb93eaaf8f283452d2cd12665732c04c53e92403ad0e7d` |
| timeout_runs_24h_v2/dbaasps_21535 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d11a416414178e6c7440c74e7833bc97780b77139efc93eb857e836c28a0900e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_21536

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_479`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21536 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `0fe35c9afc2bd1990ac0b2166e847b90b471164785c0cba71374d2aaa1900a80` |
| timeout_runs_24h_v1/dbaasps_21536 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `40e2683f60bd9b0bd033dbe751df87c092a58fdb709aaa8343cd9694f1c594ae` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21537

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_480`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21538

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_481`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21538 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5d0d7db61dbd8052f771dc1faa1143147171eee4f04ee12f03fd77deff649f41` |
| timeout_runs_24h_v1/dbaasps_21538 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `5e20f4eee6e2ceae0602232ab2c2c49818be30747503e2b8907a65e2815fb85c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21917

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_787`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21917 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `0e835fa4a67f5870c0d3d45c8dae0fcdd2edcb31cbcfa4d8009e35096cecde61` |
| timeout_runs_24h_v1/dbaasps_21917 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `196a6e214d0de203a1ef9164cf5fd6e10a62d50657a0f723ff1d8b5f4266f4e7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21918

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_resume_v2/dbaasps_21918/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `fdaaccf53c88cbd721b082b3be5963d9a5a4d298c00a73f58e29a6c0c05aa1fe` |
| amd22_scc_trajectory_v1/dbaasps_21918/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_supported_fallback_v1/dbaasps_21918/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `05abf4eef9a099613e1b2c3f5c94160bdd51370b6dff4231c130d260a2e288b9` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_21918/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_21919

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_788`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_21919 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `565aa7a87368a81b975ff9490fb3f761b29c9339bb24fa9d943bc7d8e6523b94` |
| timeout_runs_24h_v1/dbaasps_21919 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c613a6309891d6f758bab5f6a538e405094d66242d30145d1a87a653e0585dcc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_21920

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_789`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21923

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_790`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_21991

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `08c6efbcdc656374ef80fe54243f0ad26a6d013bda341f5ca1ccc09e553daa09`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_21991/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `08c6efbcdc656374ef80fe54243f0ad26a6d013bda341f5ca1ccc09e553daa09` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_22032

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `27cbf4127a642c10d50a9161e1b41a53e9d27f35fff5ae3eb856cc72856125b7`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_22032/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `27cbf4127a642c10d50a9161e1b41a53e9d27f35fff5ae3eb856cc72856125b7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_22049

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_791`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22082

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_22482

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `a3f3c150b7aed5fdcf598b9305c4db710c84123105f84e71ab89014afa09445a`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_22482/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `a3f3c150b7aed5fdcf598b9305c4db710c84123105f84e71ab89014afa09445a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_22546

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_482`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22550

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_483`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_22550 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a86930baa11e9afec0b0dbad56fce25ab9c9eb4103245b8a0adca65d1d2e9583` |
| timeout_runs_24h_v1/dbaasps_22550 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4cb1c568dc1d82aa2e0da6eac2a820d3eed5084f49ab2af4dd995a2b812b6513` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_22586

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_484`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_22586 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `d7cb263e7356e44536b041931a908f414aac8e9fa6e0782ceaf996e56927b1ee` |
| timeout_runs_24h_v1/dbaasps_22586 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d63d1018d96d1b5a442ba4d37141b53e6ee21eb31c2ae540178e44786be0dfc6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_22587

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_485`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_22587 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3a38767e9250ea062a42aa75d0401c974ddb3ad1dafb479bc60a2919e8f4c53c` |
| timeout_runs_24h_v1/dbaasps_22587 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `46c7a90b5823df83e89bb95832d88beb0e143aea8b2b7814c30e39c95d8d7b59` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_22588

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_486`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22591

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_487`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22670

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_488`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22678

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_22678/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_22678/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_22678/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_22678/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22680

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_489`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22685

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_22685/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_22685/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_22685/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_22685/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22687

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_490`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_22687 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `2d7c7c891c9d44d2b3ac710baa338d60ea9d77c7d6ad3a4ece5b4f5f0e147866` |
| timeout_runs_24h_v1/dbaasps_22687 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `de8a3e3a5309b35331e97e17fdbea3e658f4dcfaa69bd03fdb34beaf31365448` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_22689

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_491`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_22999

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_23001

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_492`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23079

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_23079/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `d98c58280f1957565e9cbeaf111d07bc4b5e6ce26ff40d2a42cdc772dcb92442` |
| unmodified_trajectory_scc_array_v1/dbaasps_23079/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23147

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_493`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23223

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_23223/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `1f043b2b6f3d49ae6618edbaf330e24b691cbbcc7e0765458347be23c5429d3d` |
| unmodified_trajectory_scc_array_v1/dbaasps_23223/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23227

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_494`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23330

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_792`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23331

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_793`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_23331 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `561380014ded80d5f7f740af8591b5a0d5394ed667a3d9b88ae2724a761ac980` |
| timeout_runs_24h_v1/dbaasps_23331 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `9767f10f564a8d9814688440dd48099909dfc3183ad937d8d8a00cc698179c25` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_23332

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_794`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_23332 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3dd16d6cee5955f00a0b5946da32538a5d841a181a9d77b472f099d29efb37fe` |
| timeout_runs_24h_v1/dbaasps_23332 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6ca87e648a925b72e8df2c7e2d1e3168bee3b84b78e9c89d76aa1b5519e38562` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_23333

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_795`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23334

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_796`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_23334 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `47c149aa2a2eee22e1b9e5034429946813f541ce72c7030b122638ccf3c5795b` |
| timeout_runs_24h_v1/dbaasps_23334 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `7ebbe736f33a0f7ffc958fe55cf509d94b63e4357cf4c7b563b73251a5757fe3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_23335

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_797`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23338

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_495`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23339

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_496`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_23339 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `90d7f13ee85da904a03b0373f94508f13b9d0160f5cec050e9632a61543b3786` |
| timeout_runs_24h_v1/dbaasps_23339 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `26418d5519d33c66e736eb6437ef9dc9ee5a5265d9d4153a00dcf9122b39c23d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_23341

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_798`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_23341 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `d0bfee97ed1cdc05c592003d8273c82ab8218feab0c0b4b41c618a41154d6dc5` |
| timeout_runs_24h_v1/dbaasps_23341 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `decb49e560d82b084e75f557574986f4999117de12ae9716c5cc6c3216b2fd7a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_23343

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_799`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23344

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_800`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23345

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_801`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23346

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_802`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23347

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_803`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23348

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_804`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23349

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_805`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23350

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_806`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23351

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_807`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23352

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_497`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23396

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_498`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_23396 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1c4289eb437d1a4d6dea6dc55ac2bfc00fd92f3f17a578efa3d976347efbed86` |
| timeout_runs_24h_v1/dbaasps_23396 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c8e55597777e18bca6109d76a8990c446106dffca8040ae009089033cf919763` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_23397

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_23397/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `ad2c7fc56ce92b9fca02dc90fd57d07cbe338ae257342251592467a989e6104f` |
| unmodified_trajectory_scc_array_v1/dbaasps_23397/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23437

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_23438

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_23439

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_23440

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_23449

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_23450

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_23710

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_499`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_23933

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_500`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_23933 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `e7ba372dc0ef3a1dc2ae90faf9b0e0032f8665e1818547ab9162b02c0b62b286` |
| timeout_runs_24h_v1/dbaasps_23933 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ed9711d7e689304205935d0400fb935d62396e5f70c238648320721e906413a4` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24016

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_501`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24016 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1f2e805aeb5efc3f27a4a15fbdf2ef930121cb0119b61d83a2f5af65b3b13057` |
| timeout_runs_24h_v1/dbaasps_24016 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c25cddaf7c6e77a22bacf3f255eea24b486d0612a04ab43e66bc216881ba7a0a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24018

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_502`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24019

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_503`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24020

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_504`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24021

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_505`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24022

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_506`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24022 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `d1d95e79be7223f75b727b8f0e44d08bc8f7a6a35c6c3c5947753a167e1aec01` |
| timeout_runs_24h_v1/dbaasps_24022 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a5c88207f729c8ed5cf30af7bb064f7e65fe3ad92f983644a10b5ceabbb3c26a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24023

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_507`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24024

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_508`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24024 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1568320181c3979cdee1fdbfe9c6fd7105a00c652f51106e63da8078e4be2881` |
| timeout_runs_24h_v1/dbaasps_24024 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f5fbb7b3d573684705095b04af9c2cb33645ad6f99ab2939fc1604687720d217` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24025

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_509`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24027

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_510`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24028

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_511`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24028 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `bb85eef6f6f3434ed7a3876a55f6f81c05f65b1d09201ef048c4891752e6bf52` |
| timeout_runs_24h_v1/dbaasps_24028 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `14a581bfc790e2407d420ed8d52e6ebbbf39f11d724b224cdd51b0c29a23d715` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24029

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_512`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24029 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ecb35115cd6c911e120cb1bd1c198efe590a8bf3f02528e800ac6bf5098bc131` |
| timeout_runs_24h_v1/dbaasps_24029 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `816aea9f0f40661919c6f14c7c68a4831b897352e2ba83055c0be16be850a75b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24030

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_513`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24030 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `0124a11ef429687cde0f2cd2ed2918ce7c60f0bc4686d9ad08a80c59b9f62486` |
| timeout_runs_24h_v1/dbaasps_24030 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `48955531419d54e651c28093d2b12b7e03ac6b57e753da8ecee2ae34ec6f3a3e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24031

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_514`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24031 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `45026b6628733be5644f5afcfeda567c728987a1ed6c4242ddc86a4b2a85ecee` |
| timeout_runs_24h_v1/dbaasps_24031 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f7700783a065f9c3f3bb5ffd74a22b0efb23377a35b3c6672a33efe8aa715481` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24032

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_515`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24034

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_516`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24034 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ee0e86248c2bf89d1d032da6051c1803729c19cbf891f85c0c65bc7d8ca69729` |
| timeout_runs_24h_v1/dbaasps_24034 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `79d514e2ac3d9558e47235bc783b403d1724fac1fb1715ec07b2dbc5c6c7752b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24035

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_517`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24035 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ce57a2f2e8b46b5339d8921d35a0dd837f13099d0b599324f40c73dd0efc3ff9` |
| timeout_runs_24h_v1/dbaasps_24035 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `4a80e959afaa1af34e68d09363d7ccc53f646d5c59c4d73220043a31789c616e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24036

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_518`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24036 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1f1794a55a17cecce30f12f85703c6ef9b3e32d88abe6932db7bff94776caf63` |
| timeout_runs_24h_v1/dbaasps_24036 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `fa0ea8bf544f2fd9e3d3d2b36c57d574db98caca0d9c334c0e5d69d97f992514` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24037

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_519`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24037 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `402c902a5bd5f526c42de3c1053922104bd554dd55063c088550514833e9ed9b` |
| timeout_runs_24h_v1/dbaasps_24037 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ab4ec9fd19aabd02a7f9ea8b875e06b1417936b78533093d1190814b607eb15d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24038

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_520`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24038 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ac5c67a87ed279bb380c28cc177a8091c08c7ed3fdb999cee7eda29eff6006b8` |
| timeout_runs_24h_v1/dbaasps_24038 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a1678007bf18a61fc2c6bb3178b7454da5ae138997afe4a3d62d11e7f80dc5c3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24039

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_521`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24039 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `082eae11235cec25a609fb7656efd1f0ab27262e4b2739f2aef17dc8c622d15c` |
| timeout_runs_24h_v1/dbaasps_24039 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `08291f98695ac5fc83ab76f364549444873910f0976c567ecf3f83f6cc558dbd` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24040

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_522`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24040 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `d570e09fa8d9706edae1c2b182ffac29784c22296e13d74859e53e84bd39067c` |
| timeout_runs_24h_v1/dbaasps_24040 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `849c230a9a24e9d61955b236b9142069631db71f1ed8139a591a8198f30b7c32` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24041

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_523`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24041 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `207bd6cd04a171c8df9d3bc4ddf7bce4d19c8927e8fdc9ee2764a6bab408b738` |
| timeout_runs_24h_v1/dbaasps_24041 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `52f877d7ba4828a60e019aba4db88c146b41ee1ab016a25ae9b24beb22d960e5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24042

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_524`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24042 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8c4872d26c475ddc6317e2de9c44fbf61d7b95907e38c83b43d64d005430d0c3` |
| timeout_runs_24h_v1/dbaasps_24042 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `06346976369366e9af80acea20210b1f181dee404139e92672469b0c35396697` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24043

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_525`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24043 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `e119963c193f3e7dec138e963a76c6605da5c07f6a43e5e0121f53ff92aea5ed` |
| timeout_runs_24h_v1/dbaasps_24043 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `3246050de6a7d7bb565eea55c5df3f1ec82ab6af39f6918546df6c819977c182` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24044

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_526`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24045

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_527`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24045 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `e1f800af0909a3800d4238d1353a4e28869ddf8b386e722ae5c990c0626af758` |
| timeout_runs_24h_v1/dbaasps_24045 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0f5914cc3cae8b47d1592b1492ba88b621015a7f1e0d19f50d7f25e58a58d845` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24046

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_528`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24046 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `7eae8d519e4af702eb202fc45a543cd19d81acdeae877354c92b01e91cef3e79` |
| timeout_runs_24h_v1/dbaasps_24046 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `7e259216b23b5737a490fba0840eacc4234d5e657d35ccee2cdfeb6977b378f1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24047

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_529`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24047 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `51f66afbea6783ea6da7689396bcddc8ae6d98cf6f26d1c62e9e41995dd3f753` |
| timeout_runs_24h_v1/dbaasps_24047 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6bb6dbdd31dc77766c72b9f9cc6dea13f4bc1d3e78c86d66d5d6eea4104c7e38` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24048

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_530`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24048 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c8f64be2adfe594518b7be8d67f7b23ab37b8df6c3f7cd68217b464cc2b952e7` |
| timeout_runs_24h_v1/dbaasps_24048 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `fbff1c856b07e3d7600df7e136f4aa3689d135f650340c467b203e89e47d4f50` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24049

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_531`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24049 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5c337bcb43135d919dc8fd8c59b588f6afe50d4aa2c86e19039251a048b94cb8` |
| timeout_runs_24h_v1/dbaasps_24049 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1c321fccd2cc4e42474bda0cb1d014ae8d22480eff3dc55a5e93989d28308ec6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24050

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_532`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24051

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_533`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24051 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3d243ef61b9ebc204cbd6b5a440df11b389d1a0308c6c39520874a86520b9a93` |
| timeout_runs_24h_v1/dbaasps_24051 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `589faaac29811d3d9aa28670f88c0aa146fa2d4b8376fc71c1110844329701b3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24052

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_534`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24052 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `074d6e67402e7ae76e7beaa5af34267d52fc2417e82c669fd10f5ba71c0c31bb` |
| timeout_runs_24h_v1/dbaasps_24052 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e2f177816338ee5f92a7ce5f2cd19aec151a23c0d515afa315b2a847b7193751` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24054

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_535`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24055

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_536`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24055 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `20787cb62ffc79ccfe1b1bbc7bdeaa196d77923b41e7a852b4cbe0f366914f52` |
| timeout_runs_24h_v1/dbaasps_24055 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `57781c59d3f21c81902ffc4393c809598cbafdc968c436d93b5ce39f6e361c56` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24070

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_808`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24199

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_537`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24201

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_538`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24203

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_539`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24203 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b085c2f2f95fe9b76bb87afc2fc4f0a1b1b87a4534e8adeb6d5687d50b9db49d` |
| timeout_runs_24h_v1/dbaasps_24203 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ac7b86813c0962154de65c39f9ea0602ede5edd599b1f8a2a54504fb604f1665` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24270

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_540`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24270 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `bc6ee70c2016e7e3e2276e595c4940ce545e19350c889da7a291992047bd42a7` |
| timeout_runs_24h_v1/dbaasps_24270 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `5d1cf2ce27a825d462f5794effa875a47441244f01e21d64d500aa78bc28e6c0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24272

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_541`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24277

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_542`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24277 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `162cc1f10325a6d74cceadeb44330d5c53cfbb24a0548d068630869156f644bd` |
| timeout_runs_24h_v1/dbaasps_24277 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0c6466a3c5d6ea027cb39865497a8c5b7834c1746f859d13b81b032a4087bb77` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24286

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_543`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24292

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_544`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24294

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_545`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24298

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_546`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24304

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_547`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24307

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_548`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24307 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `9954303a58f95def44ff11091ef6a19a37be0b53869f1bebd56f31b0c520d5e4` |
| timeout_runs_24h_v1/dbaasps_24307 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `04da251631be2a43b8708692532bbba9704104d3bbba2c00875dc148df7be3aa` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24308

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_549`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24309

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_550`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24311

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_551`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24314

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_552`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24314 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `90c1810a116a606226ee84c18d9effb31abf32ba60976bac26822c9fa93a85b1` |
| timeout_runs_24h_v1/dbaasps_24314 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f5f81b723f25cf836cf3d5176d517b64b4a017ef4d7ed3f50dd0ed51f4a38b12` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24318

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_553`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24318 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `0ae746497c2e4af107903d7c41c9f2d4939d8a8a52a5f4aaeb54a0634d0733b5` |
| timeout_runs_24h_v1/dbaasps_24318 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a115217dee90f201ab99fd66de4eb47ed9d9f781e4938dd4dfbc3ba27ae17c87` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24328

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_24328/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `913e1a78c7ccd7e089c1018be39a85ff191f5329da5818afbbfbe31e57560491` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_24337

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_554`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24337 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `e64d862f94fbc84a7f684d696dd3b691e98e1c362d2acc277f56e42e1cbce8a1` |
| timeout_runs_24h_v1/dbaasps_24337 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `34c6c1c20e27a5f91db87df78bf4a45b91bd32714ff23631f39750960eddedd1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24338

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v4/dbaasps_24338/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_24338/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_24338/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd4_original_loose_scc_v1/dbaasps_24338 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `e17319b2436e6ba057a91e3ce31021d6c80eb72f9f087bc060a1c6f043964dd5` |
| msa_free_supported_fallback_v1/dbaasps_24338/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `6e8264be0fdcad1632856e60511dc7fc36eb465789f21c62ea2452f58243db5a` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_24338/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_24380

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_555`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24424

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_556`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24425

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_557`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24426

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_558`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24427

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_559`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24428

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_560`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24431

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_561`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24513

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `d3a41e17a704bb51a4da83efd2510482d564e341e82c3b42b5f82ae72bf071c5`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_24513/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `d3a41e17a704bb51a4da83efd2510482d564e341e82c3b42b5f82ae72bf071c5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_24572

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_24618

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_562`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24620

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_563`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24622

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_564`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24622 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ab19a295fc726f8215d714a2ed132e8d80b4cfabcf441e51ce45c3a8a9cca886` |
| timeout_runs_24h_v1/dbaasps_24622 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b060b3d160e970695faa3e240998c885462a97f4e08bc07352a1b876b76e572e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24661

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_565`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24661 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `f874379c5df6921ed10b02ce68734ea82af75ae341bd699a38eae86aff1d7ae5` |
| timeout_runs_24h_v1/dbaasps_24661 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `2f03de21f07589cb2454c79315192bb9c136ed8863715e5514d4010132de0761` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24872

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_566`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_24882

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_567`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24882 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `597f793e7814d0413be0fc0b7232aa27f4cf124fad8915c597f94e4f24c506b3` |
| timeout_runs_24h_v1/dbaasps_24882 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `630c57113b8f3818ff66f90f2f86286641663cc3623a03cf6dddc24286f45c3c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24898

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_568`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_24898 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `7f0e73f4e2bf2da0586c4ffb5801e3e3d05135e0cf64979cf0a70f56088d0bec` |
| timeout_runs_24h_v1/dbaasps_24898 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b3a774c93a61951e24029310b550a6364aea8774c2365a59b0490510c0ca19b4` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_24945

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `39fdd7e6a2c717651cc98cd7c76c4dc8d1049ae99110acec04710462c1a0aa93`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_24945/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `39fdd7e6a2c717651cc98cd7c76c4dc8d1049ae99110acec04710462c1a0aa93` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_2498

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_569`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2499

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_570`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_25147

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `69c29291e7993b0a6a1dd53cb7c4a145d61c7553c1dc2cc639e215bab8e99a70`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_25147/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `69c29291e7993b0a6a1dd53cb7c4a145d61c7553c1dc2cc639e215bab8e99a70` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_25165

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_571`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_25167

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_572`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_25172

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_25172/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `830c9115e2331e2903158de4c755ed9f40591b6e5f552540e01035510f07e123` |
| unmodified_trajectory_scc_array_v1/dbaasps_25172/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_25175

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_573`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_25188

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_574`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_25188 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `2e2591128ad58b3dac62ce0072630f3cd1f6aa1bd5c67b0c58a8376ddb429971` |
| timeout_runs_24h_v1/dbaasps_25188 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f731ff4a73c832c5ff1ea5324aa0404a2883ed78582eef28556b5805967bc86d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_25189

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_575`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_25210

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_576`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_25211

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified11_loose_fallback_v1/dbaasps_25211/direct_best_gnorm | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `dce708da8fe28be862e603127b7b7e3d1cd6d2044fc282b5239d50b63565e9c9` |
| unmodified_trajectory_scc_array_v1/dbaasps_25211/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_25211/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_25211/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_25211/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/unmodified11_loose_fallback_v1/dbaasps_25211/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_new10_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_new10_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_25217

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_25217/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `a31c354b9762db2b6b69c787ac7d7c5e076db4694c9e23a25485b062993ffa7a` |
| unmodified_trajectory_scc_array_v1/dbaasps_25217/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2623

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `07cc8c698b757aaeb06e1b1c55b663e413b79c289c620551d46582dd63a4671d`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_2623/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `07cc8c698b757aaeb06e1b1c55b663e413b79c289c620551d46582dd63a4671d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_2650

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_577`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_2650 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b818f6c3c4097433c8035827b5d040b67362ecfa8c0eabd3a3d9e0522a504ff9` |
| timeout_runs_24h_v1/dbaasps_2650 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e7570d1819c1a63e9775811ac64c4fbfc4a1fec7c2ea61c6ab956b7474501ba8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_2651

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_578`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_2651 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b7a9138d11d85026321bb2adc0672a80b9c88e12085ec0e63a950c2f1f1e5fca` |
| timeout_runs_24h_v1/dbaasps_2651 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `07bd5f22434e2e5ed5e621563ce9edfdc961bb10cf0832a89c636f2a384f1862` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_2652

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_579`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2653

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_580`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_2653 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a9497b18f07c1ed8fdfd0229e1b890fb280e60ddc84ff7b9fffe4d5554ff5669` |
| timeout_runs_24h_v1/dbaasps_2653 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f79a788195f7b0cafd0f6856cfbecb994d26b6b3377561046cc35f3c265e44cd` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_2654

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_581`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_2654 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `4cc552cf8eb62cb2a32dcaaf72b3c7b3260f492b60ee1a22c4ee50a0cc02551f` |
| timeout_runs_24h_v1/dbaasps_2654 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0111ad471777c0a70a2a425afb29a1e6d58fca4460fba195fd2367553f8aad33` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_2655

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_582`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2656

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_583`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2657

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_584`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2658

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_585`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2685

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_586`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_2690

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_587`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_2690 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `83953acfb5d4ffc66b7bab7938296b129d7ef236c8868c295e1b526e02334353` |
| timeout_runs_24h_v1/dbaasps_2690 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `49b984f08cec36fb7bf9597171a5714bf3333760d50cc2f8bdad65244741bbde` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_292

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `eb7e0e51b1d0790b8c879bd68feeffb18f636019f1bf86fbf965594896f9ee3c`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_292/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `eb7e0e51b1d0790b8c879bd68feeffb18f636019f1bf86fbf965594896f9ee3c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_293

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_809`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_294

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_810`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_295

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_811`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_296

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_812`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_298

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_813`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_300

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_814`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_3165

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_588`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_3280

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_02`; audit `PASS`; SHA256 `b2832f593ff6bc0b93b69d23ae2be41ced07f5200dfcf1641d33c75c2307a5e5`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_02 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_3280/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `b2832f593ff6bc0b93b69d23ae2be41ced07f5200dfcf1641d33c75c2307a5e5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_330

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_815`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_332

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_816`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_334

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_589`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_3344

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_370

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_4105

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_590`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4129

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_591`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_417

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_02`; audit `PASS`; SHA256 `c9cfc085383c22d1e3ef12cfd7a8605e93c327af77e02cdaf2a71937e7330458`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_02 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_417/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `c9cfc085383c22d1e3ef12cfd7a8605e93c327af77e02cdaf2a71937e7330458` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_4176

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_592`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_4176 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5f31aa249a751d5bc2de02ad895ea47cbb21a4c0ce4f10669331be074df35542` |
| timeout_runs_24h_v1/dbaasps_4176 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `488afc438190ef8b714805729890d1e0fe0464ffae57e11ce58452e3b9464115` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_4181

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_593`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4182

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_594`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_4182 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `67b19077ac07e3d8882563c78f5ba78e3989e656334860421285f8b4ebd4da1f` |
| timeout_runs_24h_v1/dbaasps_4182 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ec5d4cf5a0cf2681786d7dbeb6d915e208a6ee71f8f82680805a458a456bf64e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_425

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_817`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_426

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_818`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_427

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_819`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_428

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_820`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4327

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_595`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4387

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_596`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_4387 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `964793bc7dd131a9fb560fdf2052dbb5e2f27fb0c6772d823b439fca1b6afe89` |
| timeout_runs_24h_v1/dbaasps_4387 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f84d097c6bf4e7a6d46a9098375eb33de0a9e38c29534591453a55bcd18a38a8` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_4423

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_821`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4424

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_822`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4425

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_823`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4571

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_597`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4674

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_4674/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `d8d9e71924e9b05aa1333766cd7427a1e5b9f448df4439b2ce26c9fb3ac23b6e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_4694

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `7b31afe71ac654a75160f43c0b81f2c9d22f13201895ae8acbc7fcd8b5b762fa`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_4694/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `7b31afe71ac654a75160f43c0b81f2c9d22f13201895ae8acbc7fcd8b5b762fa` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_4736

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_824`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4737

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_825`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_4810

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `d3d801ef569fdd0182eefacda75e86ea0d13b52e12d20c45dd47ef48615ec684`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_4810/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `d3d801ef569fdd0182eefacda75e86ea0d13b52e12d20c45dd47ef48615ec684` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_4813

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `5c649eb86f675b8e4521c70db252c0d66302f667d57d37d015cd5a2b5bb921d7`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_4813/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `5c649eb86f675b8e4521c70db252c0d66302f667d57d37d015cd5a2b5bb921d7` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_5007

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_598`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5011

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_599`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5011 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c2f9cc368fc3ecd6690a9123e401ba1ac029c5dc192504de2cc633ae9cf5f27f` |
| timeout_runs_24h_v1/dbaasps_5011 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f291c575a8523e9504a408b02965be8ce3eceec7c37d882674841d1e5f92f1b5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5013

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_600`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5036

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_5036/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `564b5948120bf23e51294fdc25db1cf5453560e4fb6abed1e8e89a5aef046693` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5037

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_5037/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `e84af4b29ed171deb859db12fd7b3dfdb79acaedc0c91ccdcd6389f26e1e5e28` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_5064

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_826`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5065

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_827`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5108

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_601`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5108 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `c8be426b266931e9374f90484ffa707bbb4727ce0866b2f659143ec8baaf6710` |
| timeout_runs_24h_v1/dbaasps_5108 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `56eee9b28e06c7419b33d199b38c16266bb3b4d3feed725c2a283e1eeb21ffa0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_512

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** act_amd; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_supported_fallback_v1/dbaasps_512/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `ca6e8f69f4878b04072bc06ad2399cc81ab1d23f11298006e3aa9ed1eda34975` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_512/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5145

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_602`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5145 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b1b0366d6475e374527e3bf85d9356b093489ae4073626d80cbda070d985a912` |
| timeout_runs_24h_v1/dbaasps_5145 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c2e2d29709f033bd2c9c83216d50d3692853eedce3b3e7c47875aa1ebed97c3c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5146

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_603`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5148

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_604`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5148 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1deb21fcc4b6cf7945089170a13702f3bfb4dbc4869bec00f2d6e0a2fafaa039` |
| timeout_runs_24h_v1/dbaasps_5148 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `32258ea64b65acc35e072f3214ca075660604fc5c67fecc0b52cb72125b5066f` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5149

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_605`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5149 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3728540303f4f0a9266661e47b9e82183f2a6281b5c257bc56aaa5a92d4ab8c5` |
| timeout_runs_24h_v1/dbaasps_5149 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `24b52b29147ebfb4c015a8219787abaee12d641776a6abc9721064cffcc082ed` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_516

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** act_amd; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_516_alternatives_v1/candidate_02/dbaasps_516/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `511bc56143a3bb8bc31fd251a8f1c1ea796961cdd8d32aae01fc249bd82efeec` |
| msa_free_516_alternatives_v1/candidate_02/dbaasps_516/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `69893ca5edc70a0ff611507dddfa5640c9802ed556586d481c623d0805fa851e` |
| msa_free_516_alternatives_v1/candidate_02/dbaasps_516/gfn2_1000K_sp | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_516_alternatives_v1/candidate_02/dbaasps_516/gfnff_preopt | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `00d4da426fd2f38267cf0aa7a42ada81e6575230dad7e3760a05e97ccc7a212a` |
| msa_free_516_alternatives_v1/candidate_03/dbaasps_516/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `b3945eb9fe896f94dd1b76207842d1747b88bf75590f57e81db507ab1802c3b6` |
| msa_free_final4_fallback_v1/dbaasps_516/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `3f64d4066763e4586c0e8e709b279c16287c370de3497b8e9969c43940ec4535` |
| msa_free_final4_fallback_v1/dbaasps_516/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `dcb103acc53dd5d38da799b1576660527e93c78a84c0ea85dbad60c896b3fb86` |
| msa_free_final4_fallback_v1/dbaasps_516/gfn2_1000K_sp | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| msa_free_final4_fallback_v1/dbaasps_516/gfnff_preopt | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `58e7ec1d88d5207313922a0e06ff625d43f1013505bea65f705e516b65bf956b` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_516_alternatives_v1/candidate_02/dbaasps_516/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/msa_free_516_alternatives_v1/candidate_03/dbaasps_516/result.json`; status `XTB_CONVERGED_QC_PASS`.
- `data/qm/msa_free/xtb_recovery/msa_free_final4_fallback_v1/dbaasps_516/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaasps_518

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** act_amd; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_supported_fallback_v1/dbaasps_518/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `a7de5ddbd185c4b0f02fce12f9a74caaee40630d8bef84940202db6713a8cfa5` |
| msa_free_supported_fallback_v1/dbaasps_518/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `ce379a4186430e58939f2e5f94ab983bdbcf6bad7cab892eb894fe3bb132280b` |
| msa_free_supported_fallback_v1/dbaasps_518/gfn2_after_gfn1 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `cd01d2d9c3c7b195c2505470c98fe28839d4d5bc0b4399c8505f8d5cb44a9dff` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_518/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5197

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** act_amd; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| msa_free_supported_fallback_v1/dbaasps_5197/direct_gfn2 | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `03467b54c448bbb8d8fa289424fd621cd7e6f65dac9a84e325cf63823bd29e59` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/msa_free_supported_fallback_v1/dbaasps_5197/result.json`; status `XTB_CONVERGED_QC_PASS`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5228

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_828`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5229

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_829`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5244

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_606`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5550

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_5551

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_5593

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_830`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5612

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_607`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5612 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `9f2e756a59e3185b2155df71af3b440a5cdbd5ce92a3949a2c6d041ec559ffcc` |
| timeout_runs_24h_v1/dbaasps_5612 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `fb373a7dfd2c0b391318520cb8aaeb904e2045c0873be0196fad99d7f3f12b48` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5614

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_608`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5614 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b2f01ebda67bb8c18ee6b2b5280960befdd213c5ea560142e718b22bde1be34a` |
| timeout_runs_24h_v1/dbaasps_5614 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `bad4a4e709ec399a65d8572fa5735519a7fe1716df80034eb49963034c2461e0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5615

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_609`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5615 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `865e4f99dfe536c53a8f9705b7adfc532deeb9f2f4e6938a93b6d46f6e417132` |
| timeout_runs_24h_v1/dbaasps_5615 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `7ac987825ba7c77194c8283c04ad795ca4150f4328f78ecae562890994368d98` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5616

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_610`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5616 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b58e39934c6778a76afa38c4ac5c40eb56db344c3c820cef4adf077bc8bc4a2b` |
| timeout_runs_24h_v1/dbaasps_5616 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a030e7be04528c7285d70662d2ce6584bec275f3791ad797edb6791eadcd750d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5619

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_611`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5619 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8a395d697dff774913dae8dc65f1b071334b2728cd54b944c8ab6487e7005331` |
| timeout_runs_24h_v1/dbaasps_5619 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c8c89f07681cc52dd8be478c655ca0a6a1973494f45aa22b41ea4b9f042ac99e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5621

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_612`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5819

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_613`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5820

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_614`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_5820 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `11c17cfc911ba0a59d07f99bfb22153b31b1fc6b54753141c8d692949bdbbbd3` |
| timeout_runs_24h_v1/dbaasps_5820 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a62558ffa31fced142b1bbf98beefdad1669b896d999766955a5a107a7992497` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_5852

**Evidence classification:** `CONVERGED_PROTON_TRANSFER_GEOMETRY_QC_PASS`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**Independent audits:**

- `CONVERGED_PROTON_TRANSFER_GEOMETRY_QC_PASS`; evidence `INDEPENDENT_GEOMETRY_AUDIT_WITH_PROTON_TRANSFER`; file SHA256 verified `True`.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v3/dbaasps_5852/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v3_24h_loose/dbaasps_5852/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_5852/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_5852/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn1_warmstart_v1/dbaasps_5852/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd5_gfn1_warmstart_v1/dbaasps_5852/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_5852/gfn2_opt_300K_restart | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `fec33ce66fc90cdf9d1cbf2aa9625f35a532b307780cbecf1395867676cb23a5` |
| amd5_gfn2_electronic_restart_v1/dbaasps_5852/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_5852/gfn2_sp_300K_restart | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_5852/gfn2_final | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `10702fc24adfa309734f0c1bad93403009bba15b299575699729af00c1fdb184` |
| amd9_non_scc_recovery_v1/dbaasps_5852/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_5852/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_5852/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `2e4dac2b7ce2c16ac41fc9a39f1aafddfb6823b7b89199434c10c92749da4393` |
| amd_proton_retention_v1/dbaasps_5852/job_20572646/constrained_gfn2_300K | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `8ac83a2f184bc160c15bed6fbdc9dd97ca6677cc83cf75bb96a85de33d4e4ef5` |
| amd_proton_retention_v1/dbaasps_5852/job_20572646/unconstrained_gfn2_300K | GFN2_XTB | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `cb38cbe29200af4431234c14b9afef89bef9616cbdbfac312765027b6de15554` |
| amd2_final_fire_recovery_v1/dbaasps_5852/job_20695177/unconstrained_fire | GFN2_XTB | inertial | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `36e414209f202cb18262a34581a684f96ad2a6961c71bc45e42b52154270a381` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd2_final_fire_recovery_v1/dbaasps_5852/job_20695177/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn1_warmstart_v1/dbaasps_5852/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn2_electronic_restart_v1/dbaasps_5852/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_5852/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd_proton_retention_v1/dbaasps_5852/job_20572646/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 11; full paths in the original scheduler-log index.

## dbaasps_5859

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_615`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5875

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_616`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5968

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_831`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5969

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_832`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5970

**Evidence classification:** `INDEPENDENT_TECHNICAL_QC_PASS`

**Historical MSA-free cohort:** amd_only; REMAINING_141_SNAPSHOT.

**Independent audits:**

- `INDEPENDENT_TECHNICAL_QC_PASS`; evidence `REGISTER_AND_FILE_MATCH`; file SHA256 verified `True`.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd22_scc_opt_restart_v3/dbaasps_5970/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_opt_restart_v3_24h_loose/dbaasps_5970/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd22_scc_opt_resume_v2/dbaasps_5970/optimization | UNKNOWN |  | NOT_RECORDED | INCOMPLETE_OR_UNKNOWN | `` |
| amd22_scc_trajectory_v1/dbaasps_5970/singlepoint | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn1_warmstart_v1/dbaasps_5970/gfn1_preopt | GFN1_XTB | loose | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd5_gfn1_warmstart_v1/dbaasps_5970/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_5970/gfn2_opt_300K_restart | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_5970/gfn2_sp_1000K | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd5_gfn2_electronic_restart_v1/dbaasps_5970/gfn2_sp_300K_restart | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_5970/gfn2_final | GFN2_XTB | loose | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_5970/gfn2_sp_gfnff | GFN2_XTB |  | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| amd9_non_scc_recovery_v1/dbaasps_5970/preopt_gfn0 | GFN0_XTB | loose | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| amd9_non_scc_recovery_v1/dbaasps_5970/preopt_gfnff | GFN_FF | loose | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `72f32cf1419bfe6e4f071bbaa4e592890790210a5b424679fe27f9d87a3ed982` |
| amd4_lbfgs_recovery_v1/dbaasps_5970/job_20572651/gfn1_lbfgs_preopt | GFN1_XTB | lbfgs | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `` |
| amd4_lbfgs_recovery_v1/dbaasps_5970/job_20572651/gfn2_lbfgs_300K_restart | GFN2_XTB | lbfgs | ALPB(Water) | FAILED_OR_REVIEW | `` |
| amd3_fire_nh_release_v1/dbaasps_5970/job_20680359/constrained_fire | GFN2_XTB | inertial | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `a7d14ab186b8ac6f017ca7a4cf8edf74d0b1c968c60300d636ae3b345e469d73` |
| amd3_fire_nh_release_v1/dbaasps_5970/job_20680359/unconstrained_fire | GFN2_XTB | inertial | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `46cd63359f338db4e111bf53eb460727161e41a0b1e5f1103847291edbb93849` |

**Archived JSON result reports:**

- `data/qm/msa_free/xtb_recovery/amd3_fire_nh_release_v1/dbaasps_5970/job_20680359/result.json`; status `FREE_GFN2_QC_PASS_PENDING_INDEPENDENT_AUDIT`.
- `data/qm/msa_free/xtb_recovery/amd4_lbfgs_recovery_v1/dbaasps_5970/job_20572651/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn1_warmstart_v1/dbaasps_5970/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd5_gfn2_electronic_restart_v1/dbaasps_5970/result.json`; status `NOT_FINAL_QM_RESULT`.
- `data/qm/msa_free/xtb_recovery/amd9_non_scc_recovery_v1/dbaasps_5970/result.json`; status `NOT_FINAL_QM_RESULT`.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_restart_topology_qc_v2.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_audit_v1.csv`; `artifacts/qm_xtb_recovery_20261009/amd28_xtb_trajectory_candidates_v1.csv`; `artifacts/qm_xtb_recovery_20261009/gfn2_recovery5_validated_20261031.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 11; full paths in the original scheduler-log index.

## dbaasps_5971

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_833`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_5972

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_834`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6080

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_617`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6082

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_618`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6082 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `1a6e9c0fbace748a9478e438b9a5c50c2c5eea4de76b538d05e2cae186584efc` |
| timeout_runs_24h_v1/dbaasps_6082 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `580a380be4b97cb6a211672f0ff3210d1c50a7557108f5312a5ee1630eea615e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6084

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_619`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6084 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8cd5e925f8a1af35b423329e9071d4e45f1313c3ec47749f86d2b9d8c1750b27` |
| timeout_runs_24h_v1/dbaasps_6084 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e6214cd5ed0521302e448dff393ea86a4258dba23af0bd456651e6afd5f13775` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6104

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_620`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6157

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_6162

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_6228

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_621`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6304

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_622`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6418

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_623`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6420

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_624`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6422

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_625`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6428

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_626`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6428 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a98e74da8c8b8ba94db31e1f85e0e466baa68008e16675d42b41dd2619b22ba8` |
| timeout_runs_24h_v1/dbaasps_6428 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `7d3d24c3949198d0b01a168a22630b2fb133189abae0632f1f0d934b1b0f7e39` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6430

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_627`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6430 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `96d974e8fdd64ec0a46dd13feb35db00222d94290f113cb5e3cd9d7156c44718` |
| timeout_runs_24h_v1/dbaasps_6430 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `eff8e6924d209c7509ed8b8f95732de1ef57e86ae7b401ec9eabdfd86b66457b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6435

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_628`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6440

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_629`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6441

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_630`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6503

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_850`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6505

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_851`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6505 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ada2c021d5afa54e0a5d11d1d12ed2af8b9162daa108523ca1eb8400959c4db9` |
| timeout_runs_24h_v1/dbaasps_6505 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `c241f9431161eeefc4d6d4ccb38d74741287defda5f539be84ecfd9a7bf7c8a2` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6525

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_852`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6526

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_853`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6527

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_854`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6528

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_855`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6529

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_856`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6530

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_857`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6543

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_631`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6543 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `94b20eea3d7d8734c6fcc978d3626a8e2874ef3914b0a20577abed9441948d61` |
| timeout_runs_24h_v1/dbaasps_6543 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `01ffe8aaced5b28f23ba6bb3d7bbe1b384f93652f0b0e36f4748ca2226cbe4d1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6546

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_632`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6547

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_633`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6551

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_634`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6752

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_05`; audit `PASS`; SHA256 `b641bc7ff4e1e5ab116b143ce4d585fec9e8f02137137c0ee094a92ca98d4f30`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_05 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_6752/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `b641bc7ff4e1e5ab116b143ce4d585fec9e8f02137137c0ee094a92ca98d4f30` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_6755

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_835`; state `FAILED`; exit `1:0`.

**Recorded retry families:** failed_runs_24h_v1;failed_scf_runs_v2;failed_scf_runs_v3_veryslowconv.

**Retry completion-marker families:** failed_scf_runs_v3_veryslowconv.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| failed_runs_24h_v1/dbaasps_6755 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `5cc0680bd21b22e8c30012a1da4298506ccb7367e1fb1d54856b53b941062b05` |
| failed_scf_runs_v2/dbaasps_6755 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `5cc0680bd21b22e8c30012a1da4298506ccb7367e1fb1d54856b53b941062b05` |
| failed_scf_runs_v3_veryslowconv/dbaasps_6755 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `8882fa5d3f6384e856682d0430d3f3f5809de2d1d87e53f4094705a991dd4d18` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v2_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v3_veryslowconv_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_6790

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_635`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6790 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `38e8ec7a1b68f8aeb7e3edd4d3394e934c7e0c46c6215f75dcb1bd5daeed73c9` |
| timeout_runs_24h_v1/dbaasps_6790 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1553eaa13a0b35b1c3d442e076a827b5aa5a7c4ad69cd8a15ac7b34257cb9451` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6791

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_636`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6791 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `ad9c8bd4422925d7c2d8cbd3c34f8d3b5d348e4b71158ca9a7ea2a50a89ca8e5` |
| timeout_runs_24h_v1/dbaasps_6791 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e968faacfe66c50b720ea3d36b83a75812cde1b95b87923647aed7d5415233c5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_6797

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_637`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6804

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_6808

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_6852

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_6852/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_6852/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_6852/last/optimization | UNKNOWN |  | NOT_RECORDED | FAILED_OR_REVIEW | `` |
| unmodified_trajectory_scc_array_v1/dbaasps_6852/last/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6884

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_836`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_6918

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_638`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_6918 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `84a4f8856ed867a7e3c9750982678f690c143f34afcbe4f74e1b9e8082b024f2` |
| timeout_runs_24h_v1/dbaasps_6918 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `cc00e774c24d9f6ef41a95a47b09e05a933396a1eb99c3e145c4e99c8f0fddc1` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7011

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_639`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7011 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `37db778806a9059fa7e2d80cd8b09dd351e40eb579c976cc9bcc9d59897fdeb2` |
| timeout_runs_24h_v1/dbaasps_7011 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `890d569446478590e6c6a8d3847266d4ca3b817f573f21a511bd6354484ba655` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7012

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_640`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_7028

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_641`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_7120

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_642`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7120 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `220f4e4f5d7ef3bdbf0b27fd5d5022f34214667392171e367d7d135d0536cf4e` |
| timeout_runs_24h_v1/dbaasps_7120 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `441d6dab28741a71e4c316a8eb33e861874ff253b48c3515bc585c6e53c66273` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7235

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_643`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7235 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5b8eafe9e10a2ae5ac2dc25c380173c78f568e31a544c274fcf58634befd9f43` |
| timeout_runs_24h_v1/dbaasps_7235 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e532b91087325a7ae6d7cc899dee1d9b1c661c6effc8348b2d8dda23f942a2bc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7239

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_644`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7239 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5276de2fe5e410a7443b7066403232fae30f1992a2c5c01e4f0158062f44f467` |
| timeout_runs_24h_v1/dbaasps_7239 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `2f69fa4634d952299f7c2441ad491b8ec4f4f93462453f024fd99870396fb1f3` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7444

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_858`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;targeted_timeout_retries_24h_v1;timeout_failed_runs_4r_v1.

**Retry completion-marker families:** targeted_timeout_retries_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7444 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `5da967ce70028ab41a2882964d97a57b5846ce3f24e2644f84942ee348eff057` |
| timeout_runs_24h_v1/dbaasps_7444 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `e365c54e7c08801cbe59e2a95700b776f0c5ad63cc901a022801bd66f79a7b69` |
| timeout_failed_runs_4r_v1/dbaasps_7444 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `772e6ff94a4caf6ac41b42e07b429c3b1df3080761045fb3e75c455162080e23` |
| targeted_timeout_retries_24h_v1/dbaasps_7444 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `bf0c012e639c8a9e6cc98f5f67734b382173b7e751e08dfdff6bf09630c1124c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_timeout_retries_4r_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/targeted_timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_7499

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `aeaf3be7be353e03bc10ad3976ec58b2296e4cae7786dbc70dfd187ab602818b`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_7499/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `aeaf3be7be353e03bc10ad3976ec58b2296e4cae7786dbc70dfd187ab602818b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_7543

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_645`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7543 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a6eb582425c55c622d63ae7cf047f957adb4231ee1da0f6ea5564777ce324b35` |
| timeout_runs_24h_v1/dbaasps_7543 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `e93b4896f6d24e42a523e95c2e2d1247850049cd53d5627c74dcc35d987ca3a5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7544

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_646`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_7635

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Original ORCA task:** `19516671_837`; state `FAILED`; exit `1:0`.

**Recorded retry families:** failed_runs_24h_v1;failed_scf_runs_v2;failed_scf_runs_v3_veryslowconv.

**Retry completion-marker families:** none.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7635/xtb_gfn2_alpb_v1/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `0731e2a8d11d94b39379d8685722bfb7f34f701eb175d5acdda8adaaca8e20da` |
| dbaasps_7635/xtb_gfn2_alpb_v1/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `04af93e2ad697efcf30d4413b4178915679f62bbfe09bf66fc156bd4bb8563d0` |
| dbaasps_7635/xtb_gfn2_alpb_v1/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `73b8fe3f34597d6230bf67e047c74873edda6ef6f5d7f92fc4eedab175f54218` |
| dbaasps_7635/xtb_gfn2_alpb_v1/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `6065d626a4cca086161f39dfcc4a85fb9882c358ad58b36cb52eb4eac9df59a4` |
| dbaasps_7635/xtb_gfn2_alpb_v1/candidate_05 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `64ce26fc65bd388a7ef75d5d80d758bd00404d7e2fdb3b645723f8594f1944be` |
| failed_runs_24h_v1/dbaasps_7635 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `3048e35851f2fefb7e9aa19a7e4074b1c76549a41b08e205154d851b04c9581c` |
| failed_scf_runs_v2/dbaasps_7635 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `3048e35851f2fefb7e9aa19a7e4074b1c76549a41b08e205154d851b04c9581c` |
| failed_scf_runs_v3_veryslowconv/dbaasps_7635 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `3048e35851f2fefb7e9aa19a7e4074b1c76549a41b08e205154d851b04c9581c` |
| dbaasps_7635/orca_native_gfn2_alpb_v1/candidate_02 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | GEOMETRY_CONVERGED_LOG_ONLY | `e6296fa897509d4c3289475e28d92ff07cf76b7fd6634de8eeea6fce3fe1a052` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v2_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v3_veryslowconv_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_7635_candidate02_from_xtb_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 8; full paths in the original scheduler-log index.

## dbaasps_7639

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_647`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7639 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3b9712f235987263c5146361e99293321a960b00d4be3ad9165b4bc4584c8c99` |
| timeout_runs_24h_v1/dbaasps_7639 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d5526a3fe6c6689e7d8c92bce9d692dbeb22079bb3c8c77fffb0d800d6abec4e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7640

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_648`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7640 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `3ca2b1b3f3fd28c045d3760d2ad1b63e4554d4d6d9cead225d7e3c42be65221f` |
| timeout_runs_24h_v1/dbaasps_7640 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `b24554f6f5b3a46a4d1707e3db634716c40620b49da9080e041327a6ed69917b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7641

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_649`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7641 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `2f8a6d9266eb9d27e69860c143ec6b1f090f0957137d5a3b48668bd74d04e39a` |
| timeout_runs_24h_v1/dbaasps_7641 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `11019ae48a4e458374097f1ad5a485494bd5a0ece3971d8f402de33463fb321a` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7642

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_650`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_7644

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_651`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7644 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `31502f1f52dfb9a0b8ce8855138d59fe4b7120a76d72ff626bf38a2c171ef918` |
| timeout_runs_24h_v1/dbaasps_7644 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `f8ee7b2d64620dab226c3f602b26afab17b4fec01ceb0918b76ed4c6cb25d72e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_766

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_652`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_7717

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_653`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_7729

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_838`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_777

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_654`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_777 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `09814d8e69309416ab5b1a71f2bf811e0f03f863fbcd07e038bbef80aca30af4` |
| timeout_runs_24h_v1/dbaasps_777 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `bf3b8cf4622d3ed4178a5c8c425fc13338100829e98b23ef9e92bbd1e5423d3d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7772

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_7772/candidate_01 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `2b25f3413dc304fdb379bc8684313eca312e8ed90c460ca04cd4878f0647dbff` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_7775

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_7776

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_778

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_655`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_7786

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_7786/candidate_02 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `7ef5337f8d9e6b511d52e63b316ecc7d73832e123e2f19c1286398e7b5a69fb0` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_7790

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_7791

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_7840

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_656`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7840 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `093cceeb99edb7890231f186f004609ddb22d5c616538ee70417238860080122` |
| timeout_runs_24h_v1/dbaasps_7840 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0b7d02977de9b68bbd38e06f2ef83ee3bf68c667b5ec2e53e76579329f3949a6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_7841

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_657`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1;timeout_runs_24h_v2.

**Retry completion-marker families:** timeout_runs_24h_v2.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_7841 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `13bc67a6bc3bc33b49136a5de181ee1926cf041ad0c50fa5568086db67a5367f` |
| timeout_runs_24h_v1/dbaasps_7841 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `e58523291e6fb8adbd249496ad129bcaa2e652dbb0154c0a56a1d81e4d9b86c7` |
| timeout_runs_24h_v2/dbaasps_7841 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `ebbe24812b32adb7f1a227096866f0a1083d429c3795bf3b5ff9d7f4e492731c` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v2_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_8057

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_839`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_8158

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_658`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_8159

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_659`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_8159 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `8bebc409cb8d0bcdd43e06bc09a9c6f339132fa5f9066d820e5a6306c77fb954` |
| timeout_runs_24h_v1/dbaasps_8159 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `48a0135eb3e5d7d58377b684bf6521ee48a199bb74d092cbb4e6cac37542922d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_8172

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_660`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_8172 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `651e0e5b750a65f8f518d5cbd222ce971324ae4dad6ab44b7c63e4f564092d63` |
| timeout_runs_24h_v1/dbaasps_8172 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `3fe9ae00837aa4d25b295f54e5bce0f7fbb19f2f4054fc7de81025728abc26a6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_8371

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_661`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_8371 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `b285c60b12db7f1974c86533d360fd84de7552b773eb12575e2d556e6c710460` |
| timeout_runs_24h_v1/dbaasps_8371 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `42b5ac5fd2f256466ab431b39b05bdd807cd81a7bd86751a9882a7ee3286cb2d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_8375

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_662`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_8375 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `091ec1e24395a7f5ec079ec45cbfd980ee810ec31686a58cf029158371b0576f` |
| timeout_runs_24h_v1/dbaasps_8375 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `6e1baa93ac774a0e74984b0d0f7211d2e03d2159d7f16c80d7d2f4090053daaf` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_8376

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_663`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_8376 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `65c8753e07edb74e3133119cc2ffb927836f993d85845e633e5c826243d845d0` |
| timeout_runs_24h_v1/dbaasps_8376 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `d3654dc11bc880a51bd8e5511d9fd6cce5d975f94606d99d79ea8ef1663f43ae` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_8381

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_664`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_8381 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `6829d1ca0dca0495c7bc09a0c6bb7807d125d3a750991baadaa8d0882bdf0edd` |
| timeout_runs_24h_v1/dbaasps_8381 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1fefc66cf1eee214cf351ec144015700e44dddfdeeea7d90344faa3c6460cea5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_8507

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_8509

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** exotic; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exotic43_chemistry_cohort_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 0; full paths in the original scheduler-log index.

## dbaasps_8787

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_665`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_8787 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `2e8691a786162eae035c09b34730005ce3489b184eebfc07b75556ec9129dedd` |
| timeout_runs_24h_v1/dbaasps_8787 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `cb59e1a7c3a4b4cb1405ffee2eef0c368bd04e2b3242c9f23197fb81b8621082` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_8878

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_666`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_9115

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_667`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_9245

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_03`; audit `PASS`; SHA256 `901887e8243a1ae9ea340b62b7ac8991151fea6bd6320c80071bb2779c4694cc`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_03 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_9245/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `901887e8243a1ae9ea340b62b7ac8991151fea6bd6320c80071bb2779c4694cc` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_9277

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_9298

**Evidence classification:** `MANIFEST_ONLY_OR_HISTORY_NOT_EXPORTED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 2; full paths in the original scheduler-log index.

## dbaasps_9302

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** n_acyl; REMAINING_141_SNAPSHOT.

**Original ORCA task:** `19516671_863`; state `FAILED`; exit `1:0`.

**Recorded retry families:** failed_runs_24h_v1;failed_scf_runs_v2;failed_scf_runs_v3_veryslowconv.

**Retry completion-marker families:** none.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| failed_runs_24h_v1/dbaasps_9302 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `12ef96b6465bb3fbbbb627b5c9fc4ad236216e58dba588a27f7b235255ca01df` |
| failed_scf_runs_v2/dbaasps_9302 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `12ef96b6465bb3fbbbb627b5c9fc4ad236216e58dba588a27f7b235255ca01df` |
| failed_scf_runs_v3_veryslowconv/dbaasps_9302 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | FAILED_OR_REVIEW | `073f06c83a88178f96df6a3930ed0091926a06a1b0f817c2f3c4c171f81230e5` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/failed_retries_24h_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v2_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/failed_scf_retries_v3_veryslowconv_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/remaining_99_chemistry_error_audit_v1.csv`.

**Indexed scheduler logs:** 6; full paths in the original scheduler-log index.

## dbaasps_9329

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| exact_linear_selected_v1/dbaasps_9329/candidate_03 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `b5618df90271de70d928ddc3563d22cede6e10fbe6fd50bc1077ac09e19c380e` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/exact_linear_xtb_candidate_priority_v1.csv`; `artifacts/qm_xtb_recovery_20261009/exact_terminal_overlap_batch_v1_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_9604

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_668`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_9605

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_669`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_9605 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `14682d11089c9fa2323d83424044da0b90f2950fe252b7c35c050eab2cdfc97a` |
| timeout_runs_24h_v1/dbaasps_9605 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `1f7bd4b65253546bf34c6fa2be073d300d0e139b4c4be69fc2dd04b60ef4263b` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_9671

**Evidence classification:** `STAGES_FOUND_FINAL_QC_UNVERIFIED`

**Historical MSA-free cohort:** unmodified; REMAINING_141_SNAPSHOT.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| unmodified_trajectory_scc_array_v1/dbaasps_9671/best_gnorm/optimization | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `f69b0308f603eabba0195cc142ce0a79560f1053d5ca5ed7ae851f7c834c93cf` |
| unmodified_trajectory_scc_array_v1/dbaasps_9671/best_gnorm/singlepoint | UNKNOWN |  | NOT_RECORDED | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/msa_free_remaining_recovery_v1.csv`; `artifacts/qm_xtb_recovery_20261009/msa_free_supported_fallback_inventory_v1.csv`; `artifacts/qm_xtb_recovery_20261009/qm_gnn_alignment_original_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_15_accepted_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_completed_16_independent_qc_v1.csv`; `artifacts/qm_xtb_recovery_20261009/unmodified_xtb_trajectory_candidates_v1.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_9709

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_670`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_9709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `e94342f6fc46322e0b480af5559f744270aef65fb5fe453736f001188f977705` |
| timeout_runs_24h_v1/dbaasps_9709 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `368a02e0c1ce3622a80abcd66143f36539ffaaa6ebe1c4da3d9ce96d15674227` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

## dbaasps_972

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_840`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_9761

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_671`; state `COMPLETED`; exit `0:0`.

**Recorded retry families:** none.

**Retry completion-marker families:** none.

**File-backed execution-stage records:** none in the scanned stage inventory. This is not proof that no job ran.

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/completed_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`.

**Indexed scheduler logs:** 3; full paths in the original scheduler-log index.

## dbaasps_9879

**Evidence classification:** `SELECTED_GFN2_CHEMISTRY_QC_PASS_INDEPENDENT_LOG_AND_SHA_AUDIT`

**Historical MSA-free cohort:** amd_only; AMD48_SELECTED.

**AMD selected structure:** `candidate_04`; audit `PASS`; SHA256 `7209766b5f8e1f305b318492254c23afac2f8949bc4f16a1027a8077c04c245d`.

| Candidate | Runner status | Log converged | Geometry SHA verified |
|---|---|---|---|
| candidate_04 | PASS | True | True |

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| amd_linear_selected_v1/dbaasps_9879/candidate_04 | UNKNOWN |  | NOT_RECORDED | GEOMETRY_CONVERGED_LOG_ONLY | `7209766b5f8e1f305b318492254c23afac2f8949bc4f16a1027a8077c04c245d` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/amd_linear_overlap_batch_v1_manifest.csv`.

**Indexed scheduler logs:** 5; full paths in the original scheduler-log index.

## dbaasps_9968

**Evidence classification:** `ORCA_RUNNER_COMPLETION_NO_INDEPENDENT_CHEMISTRY_QC`

**Original ORCA task:** `19516671_672`; state `TIMEOUT`; exit `0:0`.

**Recorded retry families:** timeout_runs_24h_v1.

**Retry completion-marker families:** timeout_runs_24h_v1.

| Execution stage | Method | Optimizer | Solvent | Log assessment | Output SHA256 |
|---|---|---|---|---|---|
| dbaasps_9968 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | INCOMPLETE_OR_UNKNOWN | `a9825f69cea526e0c97027223c6c1fecc19a3b2d6793025f822349f42d3f2269` |
| timeout_runs_24h_v1/dbaasps_9968 | ORCA_NATIVE_GFN2_XTB | L-Opt | ALPB(Water) | NORMAL_TERMINATION_NOT_OPTIMIZATION_CONFIRMED | `0dfc88c15d364e50109582371511405b17e815d98ebd69b8a599ee71fcffe1d6` |

**Manifest references:** `artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv`; `artifacts/qm_xtb_recovery_20261009/recovery_audit_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_convergence_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_frames_19516671.csv`; `artifacts/qm_xtb_recovery_20261009/timeout_retries_24h_v1_manifest.csv`.

**Indexed scheduler logs:** 4; full paths in the original scheduler-log index.

