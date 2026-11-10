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
