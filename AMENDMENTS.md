# Amendments

Protocol v2 is still a draft. Nothing here changes the primary endpoint, the value of δ, the margins, or H1/H2. Clarifications are marked as such. Every entry records an effect on sealed data of none.

## A1. Stage 1 dev pilot ran before Freeze 1

- **UTC:** 2026-11-10T17:48:43Z (the Stage 1 summary stamp). This entry was written 2026-11-10T18:24:05Z.
- **IST:** 2026-11-10T23:18:43+05:30 (Stage 1 summary). Entry written 2026-11-10T23:54:05+05:30.
- **What changed:** Nothing in the protocol text. This entry records that a development pilot was run before Freeze 1.
- **Reason:** Protocol §1.2 places Freeze 1 before the pilot. Stage 1 ran the pilot while the protocol was still a draft and the Section 18 decisions were unset.
- **Informed by dev pilot (fold_L4 source):** yes. The pilot is the event being recorded.
- **Effect on sealed data:** none. The pilot read only `data/derived/folds/fold_L4/source/` (lineages L1–L3). No sealed file was decrypted. `unseal` was not called.

What was seen, from `outputs/stage1/stage1_summary.json` and `STAGE1_REPORT.md` (DEV-ONLY, not a sealed-lineage result):

- Role 1 pre-dedup counts matched the attached table for RIF and INH on L1–L4.
- After subject de-duplication: RIF 11,203 isolates (R by lineage L1 119, L2 1,847, L3 370, L4 1,939); INH 11,517 (L1 163, L2 2,289, L3 405, L4 2,635).
- On the fold_L4 source, RIF E3 macro-Brier was 0.039132 against B0 0.039509. INH E3 macro-Brier was 0.052232 against B0 0.046431. The E3 grid had no identity (no-edit) point.
- Oracle ΔBrier on that source (L1, L2, L3): RIF 0.001009, 0.000929, 0.000997; INH 0.007306, 0.000377, 0.002326.
- The stub language-model backend made no edits. No external model was called.
- Genomic 12-SNP blocks were not computed. Confirmatory block counts were left UNKNOWN.

## A2. The editor grid includes the identity edit

- **UTC:** 2026-11-10T18:48:47Z
- **IST:** 2026-11-11T00:18:47+05:30
- **What changed:** E1, E2, E3, E4, E5, and the R2 scaffold now include an identity (no-edit) point. That point is eligible for the same inner-fold argmin as the other points. The grid uses protocol budgets B ∈ {5, 10, 20} and κ ∈ {0.1, 0.25, 0.5}. Thresholds stay {2, 3} and multipliers stay {0.5, 0}, the levels named in the Stage 1 configuration. R1 is drawn for 200 seeds at the budget of the selected E3 point. The S1 output includes L minus B0. The R2 scaffold has no distilled rubric, so its only point is the identity edit.
- **Reason:** A grid with no no-edit point cannot select the unedited model when every edit is worse. Stage 1 ran only B = 10 and κ = 0.25. Adding the identity point is a parity correction. The numeric value of δ is unchanged, and so are the endpoint, the margins, and H1/H2.
- **Informed by dev pilot (fold_L4 source):** yes. On that pilot every INH E3 point that was run had a higher macro-Brier than B0.
- **Effect on sealed data:** none. The argmin reads fold_L4 source pseudo-targets only.

## A3. Recipient sealing is added as tooling and is not applied to the real folds

- **UTC:** 2026-11-10T19:10:53Z
- **IST:** 2026-11-11T00:40:53+05:30
- **What changed:** A second sealing path can encrypt to an X25519 public key. The outer runner now refuses to proceed unless a private-key path is supplied and the registered salted commitment matches. The symmetric seal of the real folds is unchanged.
- **Reason:** The development side should be able to seal without holding a decryption key. The custodian who would hold the private key has not been named (open decision U1), so the real folds were not re-sealed and `data/custodian/seal.key` was not deleted. A retirement record with `deleted: false` was appended to `logs/key_retirement.jsonl`.
- **Informed by dev pilot (fold_L4 source):** no. This is tooling, not a result of the pilot.
- **Effect on sealed data:** none. No sealed file was read, rewritten, or deleted. Tests use throwaway keys.
