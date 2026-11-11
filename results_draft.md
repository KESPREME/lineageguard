# Results draft

This is a thesis-chapter draft of the dev results. It is not the custodian's chapter. Confirmatory numbers that have not been run are marked PENDING CUSTODIAN RUN. No sealed file was opened.

## 1. Cohort and mapping

The source folds used here are fold_L2, fold_L3, and fold_L4. Fold_L1 source labels are not used. The held-out labels stay sealed.

The Stage 3 mapping audit is unchanged. `outputs/stage3/mapping_fixes.json` records 43 name-only codon-verified tokens. All seven rpoB Group 1/2 rows in that audit matched at amino-acid level with the codon check. Unmapped-and-observed Group 1/2 rows were 0 in every grade block. Five grade collisions were kept at the more severe grade. The fold_L4 INH genotype check found 90/90 L203L carriers were c.609G>A, grade 1. Positions for the study genes matched the derived coordinate on the SNV rows that were checked. Six FASTA disagreements were outside the study-drug genes. Thirty-six cohort accessions are absent from the Marin block table. They are excluded from eligibility counts. A sensitivity that drops them is in the Stage 3 bootstrap files and is copied into `outputs/stage4/studyA_descriptive.json`.

## 2. Pilot and the veto

The result is insufficient headroom for attenuation-only coefficient editing under protection of Group 1 and Group 2 variants, with κ ≤ 0.5 logit. It is not a finding of no lineage effect.

From `outputs/stage3/veto.json` (SHA-256 `728e5e47de608ace38a98bdfb8b1a940d07140a7d6244c8ccc69e3d2ddb67c3c`), common action space, δ = 0.005:

- RIF, 6 eligible pseudo-targets, median H_oracle 0.0011341762760920318, outcome insufficient_headroom, hypothesis not tested.
- INH, 9 eligible pseudo-targets, median H_oracle 0.002473586841962201, outcome insufficient_headroom, hypothesis not tested.

AP-4, written before those pilots, says Family A is not tested, θ and TOST and the safety co-primaries are still reported descriptively, and Study B leads under its own veto. The positive Room lower bounds do not override that. Family A is empty for Holm.

PENDING CUSTODIAN RUN: descriptive θ, the TOST interval, and the safety co-primaries, labelled "descriptive; hypothesis not tested".

## 3. Descriptive Study A diagnostics

The committed pilots, not a new fit, are tabulated in `outputs/stage4/studyA_descriptive.json` (SHA-256 `e0d2c668b3c27bca2187c1334ae84c85f24e0d3ef772bdf094dce7e1c80e3a16`). κ is what binds, not the edit budget: on fold_L4 RIF L2 the common-space greedy gain at κ 0.1 is the same at B = 5 and B = 20, and at κ 0.5 the B = 5 and B = 20 values are close. The figures `h_oracle_dots.png` and `stratum_shares_fold_L4.png` are DEV-ONLY and carry the JSON hash in the caption.

On fold_L4 INH L1 the greedy path's incremental gain from negative-β steps is 0.024127221095955366. The gain is not mainly attenuation of negative-β blocks. The grade class stored on those steps is the pilot's own field.

A beam of width 50 at κ = 0.5 and B ≤ 20 (`outputs/stage4/beam_b20.json`, SHA-256 `8c18f5e1548a0883cb5409d7653a5eb9a7896229c9de1897fac81531bdfad1dc`) has median best_delta 0.0011400556584017785 for RIF and 0.002473586841962201 for INH. Both stay below 0.005. This was pre-committed not to change AP-4, and it does not.

## 4. Study B

The dev veto is AP-11, committed and tagged as `freeze1-rc2` before any Study B number. The file is `outputs/stage4/studyB_veto.json` (SHA-256 `e80723ff949b8ae8c2c0153e62cdadb28987635bbe56640ed5f6e60024e7f946`). No sealed file was opened. L_k was not run.

At n=50 the median H_oracle is 0.0008958454699072931 for RIF (6 pseudo-targets) and 0.002645683528951527 for INH (9 pseudo-targets). Both are below δ = 0.005. The outcome for both drugs is insufficient_headroom. The hypothesis is not tested. The label is "H2-d: insufficient headroom". One INH mean, fold_L4 L1, is 0.006556253334903808 and sits above 0.005. The veto uses the median. That point is non-confirmatory.

This is insufficient headroom for the support-to-query transfer under P_k. It is not a finding of no lineage effect. Family B Holm has nothing to run over, because neither H2 survives AP-11.

The across-draw SDs of Δ for F1, F2, and F4, the λ chosen on each fold, and the probe timings are in `STAGE4_REPORT.md` section 7. Room was not computed: the written `room.status` is `not_computed` on every fold, for the reason recorded in A22. AP-11 does not read Room. The file was not regenerated.

Seeds used were 50 for both drugs. The probe projections, 0.08671506716666676 CPU-hours for RIF and 0.3865153219999229 for INH, were under the 24-hour cap.

PENDING CUSTODIAN RUN: none for a confirmatory Study B result. The dev veto fired for both drugs. L_k remains a separate consent item and was not run. AP-9 is unchanged.

## 5. LLM descriptive check

The editor is Grok 4.7, this agent session. The training cut-off is UNVERIFIED. There is no weight hash. The open-weights model was dropped before any pack was sent to it (AP-12).

The check is non-confirmatory. It uses fold_L4 source pseudo-targets only, frozen prompts, B = 10, κ = 0.25. The numbers are in `outputs/stage4/llm_descriptive.json` (SHA-256 `b2ff85e435feb60da709a47e299ce1c989bdd101e8e9fa0bea3992b175bc30c4`).

Against identity, the deltas (Brier(identity) − Brier(Grok)) are 0.0005280809329805888 on RIF L2, 1.833364690623923e-05 on RIF L3, −3.962311482336167e-06 on INH L1, 0.000125694919707299 on INH L2, and −3.195758669948673e-05 on INH L3. Against E3 the RIF deltas are −0.0004203634102836751 (L2) and −0.0005674798065412115 (L3). On these three INH pseudo-targets the selected E3 point does not move the coefficients, so the E3 deltas equal the identity deltas. Against the oracle, Grok is worse on all five targets. The oracle deltas are −0.000760881447490841, −0.0009610565248063946, −0.006682176315674734, −0.0002737466665549415, and −0.00024060825173231187. One RIF L3 proposal was rejected for κ and was not rewritten. No protected coefficient moved. The repeat of `fold_L4/RIF/L2/L` matched exactly (response SHA-256 `4fd4b3886963166086650ee56105b1be34b468d788ff2adfd1d32b7b57d37973`). That is two reasoning passes, not a bit-exact rerun. L and X1 produced the same edits on these packs.

A lower dev Brier than identity is not evidence of benefit. The oracle gap is an opportunity under the constraint, not evidence that the editor captured it.

## 6. S5 and S4

S5, one planted neutral proxy: the grade-4 synonymous block was attenuated and the unlisted missense was not. Selectivity on that single block is 1. The Brier did not move, because the proxy coefficient was 0. S4 was not run. The cut-off required for a temporal regrade, before 30 Oct 2026, is UNVERIFIED for this editor.

## 7. Limitations

The oracle is greedy, with a beam sensitivity that barely moves it. The dev key is still on this machine and the custodian steps are deferred, so nothing sealed has been scored. WHO and CRyPTIC catalogues are public and may be memorised by the editor; the pack cannot be separated from that memory in this session. The editor is one session of a hosted model with no weight pin and an unverified cut-off. The benchmark is internal. There is no clinical validation.

## 8. Placeholders

PENDING CUSTODIAN RUN:

- Study A outer descriptive θ, TOST, and safety co-primaries.
- Study B confirmatory result: not pending. The dev veto fired for RIF and for INH, so neither drug has a sealed Study B run.
- Study C estimates, only if the draft is registered.
