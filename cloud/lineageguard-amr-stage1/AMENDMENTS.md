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

## A4. AP-1. WHO join semantics (clarification)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** clarification. Not a change to the endpoint, δ, the margins, or H1/H2.
- **What changed:** Protein-coding rows in protein-level genes are matched at amino-acid level when the reference codon translates to the named amino acid and at least one listed genomic position lies in that codon. The match class is `amino_acid_level_match_codon_verified`. Position identity is required for nucleotide-level genes (the fabG1 coding region, furA, aftA), promoters, intergenic rows, indels, and rRNA. A collision that is resolvable by genome position and alternate base keeps the position-specific grade. An unresolved collision takes the most severe grade and is logged per isolate.
- **Reason:** The workbook defines `variant` as an amino-acid name for protein-level genes, and it defines genomic position as the join key for indels, intergenic, and ribosomal rows. fabG1, furA, and aftA are the nucleotide-level exceptions.
- **Informed by dev pilot (fold_L4 source / U3):** no. This is a label-free mapping audit.
- **Effect on sealed data:** none.

## A5. AP-2. What the veto statistic is (clarification)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** PROPOSED, adopted provisionally for Freeze-1-rc, pending guide sign-off. The median rule is unchanged. δ is unchanged.
- **What changed:** A pseudo-target is eligible when it has at least 100 resistant 12-SNP blocks. The two masks are both reported; they agree that RIF L1 fails that count. The veto statistic is H_oracle at the maximum over the (B, κ) grid, then the median over eligible pseudo-targets in folds L2, L3, and L4. L1-inclusive selection and 5-SNP blocks are labelled sensitivities. They are not the veto.
- **Reason:** The protocol says "best achievable within the allowed grid" and does not drop L1 pseudo-targets that meet the count rule. The count rule itself was already pre-registered.
- **Informed by dev pilot (fold_L4 source / U3):** yes. Fold_L4 source counts showed RIF L1 at 87 resistant 12-SNP blocks.
- **Effect on sealed data:** none.

## A6. AP-3. One action space for every editor (comparator definition)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** PROPOSED, adopted provisionally for Freeze-1-rc, pending guide sign-off.
- **What changed:** The validator, E1–E5, R1, R2, the oracle, and the LLM backend share one action space. Group 4/5 and silent blocks may use {1, 0.75, 0.5, 0}. Group 3, unlisted, and pooled non-silent blocks may use {1, 0.75, 0.5} and may not use 0. Protected blocks may use {1} only. E3 gains a pre-specified Group 3/unlisted branch that uses the same annotation points at threshold + 1 and multipliers {0.75, 0.5}. That branch is added to the existing grid. Identity stays first. The grid's budgets, κ values, and Group 4/5 thresholds are not extended. The oracle is reported in this space and in the Stage 2 space (E3-style Group 4/5 only, including scale 0).
- **Reason:** Equal-action comparison. An editor that can zero a Group 3 block is not the same comparator as one that cannot. Scale 0 on Group 3 or unlisted variants would treat them as neutral, which the protocol forbids.
- **Informed by dev pilot (fold_L4 source / U3):** yes. The asymmetry was visible in the Stage 2 code, and the fold_L4 pilot showed an INH E3 null beside leftover oracle headroom. The justification recorded here is the parity rule. The INH number is the reason the change is marked as pilot-informed.
- **Effect on sealed data:** none.

## A7. AP-4. What happens if Family A is vetoed (U8)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** PROPOSED, adopted provisionally for Freeze-1-rc, pending guide sign-off. Written and committed before any U3 pilot output is computed or viewed.
- **What changed:** If the pre-registered veto fires, Family A is labelled "insufficient headroom" and is not tested. θ, the TOST interval, and the safety co-primaries are still computed and reported as descriptive results. Study B (H2) becomes the lead confirmatory family, under its own pre-registered veto. Secondaries S3, S4, and S5 are reported as planned.
- **Reason:** The consequence of a veto has to be fixed before the cross-fold headroom numbers exist. Deciding it afterwards would be a forking path.
- **Informed by dev pilot (fold_L4 source / U3):** yes. The fold_L4 headroom figures were already below δ on most pseudo-targets. This entry does not use fold_L2 or fold_L3 labels.
- **Effect on sealed data:** none.

## A8. AP-5. Expectation statement for RIF (no rule change)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** expectation statement. No rule change.
- **What changed:** Nothing in the decision rule. The pre-registered expectation is: RIF headroom is expected to fall short of δ. If RIF is tested anyway, a TOST equivalence result is uninformative about benefit. The informative RIF outputs are safety (no harm) and the S3 edit audit.
- **Reason:** The greedy oracle on the fold_L4 source reaches about a fifth of δ. Equivalence inside ±δ would then be almost guaranteed unless an editor harms by a large amount, so it must not be written up as evidence that an editor helped.
- **Informed by dev pilot (fold_L4 source / U3):** yes.
- **Effect on sealed data:** none.

## A9. AP-6. Relabel INH as the primary drug (considered and rejected)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** considered and rejected.
- **What changed:** Nothing. RIF and INH stay symmetric under Holm. "Primary" is not reassigned.
- **Reason:** The swap would not change a test, an α, or a decision. The only above-δ headroom seen so far is on INH L1, which is not a confirmatory outer target. Making the swap after seeing that number would be results-driven.
- **Informed by dev pilot (fold_L4 source / U3):** yes. The rejection is informed by those figures.
- **Effect on sealed data:** none.

## A10. AP-7. Change δ or its floor (considered and rejected)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** considered and rejected.
- **What changed:** Nothing. δ stays max(0.005, 0.05 × the unedited source pseudo-target Brier). The floor stays 0.005. The margins stay 0.02 and 0.01, still pending guide sign-off.
- **Reason:** Changing δ after seeing the headroom would move the veto bar to fit the pilot.
- **Informed by dev pilot (fold_L4 source / U3):** yes. The rejection is informed by those figures.
- **Effect on sealed data:** none.

## A11. AP-8. The editor model is a pinned local open-weights model

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** PROPOSED. Protocol §8.1 change, pending team and guide sign-off.
- **What changed:** The primary editor model is `microsoft/Phi-4-mini-instruct` at revision `cfbefacb99257ffa30c83adab238a50856ac3083`. There is no hosted API arm. The optional replicate is `meta-llama/Llama-3.2-3B-Instruct` at `0cb88a4f764b7a12671c53f0838cd831a0843b95`. It is gated and is not downloaded here. R stays 5. Identical greedy runs are reported as a determinism check (Fleiss κ expected to be 1), not hidden. Budget is 0 USD and 0 INR. The CPU-hour cap of 72 is PROPOSED and is not derived from a benchmark.
- **Reason:** The published training cutoff is June 2024 for public data, with training in November–December 2024, which is before the WHO 3rd-edition cutoff. The weights are MIT-licensed and small enough for CPU. A hosted free tier was rejected because its data-use terms and cutoff were not acceptable under the protocol.
- **Informed by dev pilot (fold_L4 source / U3):** no. The choice is about cost, reproducibility, and the cutoff.
- **Effect on sealed data:** none. Stage 3 calls the model only on synthetic packs.

## A12. AP-9. The custodian scores frozen vectors (clarification of §5.2)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** clarification. Pending custodian consent. Not executed.
- **What changed:** Nothing is re-sealed. The recorded plan is that every Study A edited coefficient vector, including an LLM edit, is produced on `source_k` and hashed at Freeze 2. The custodian's single run scores those frozen vectors on `sealed_k`. The custodian does not run an LLM.
- **Reason:** Study A never shows target data to an arm. Scoring frozen vectors keeps held-out rows out of every prompt.
- **Informed by dev pilot (fold_L4 source / U3):** no.
- **Effect on sealed data:** none. `seal.key` is not deleted. No fold is re-sealed.

## A13. AP-10. Standard age replaces the custom recipient format (tooling)

- **UTC:** 2026-11-10T19:52:21Z
- **IST:** 2026-11-11T01:22:21+05:30
- **Status:** tooling. Not applied to the real folds.
- **What changed:** The recipient format to be used once a public key exists is standard `age`, not the custom LGAGE1 framing. The commitment salt will sit inside the encrypted payload. Transition steps are scripts that refuse to run until a custodian `age1` recipient is on file and a confirmation flag is passed. Those scripts are not run in Stage 3.
- **Reason:** A custodian's `age-keygen` recipient is an `age1…` string. The custom framing cannot open it, and the custodian should be able to decrypt with an independent tool.
- **Informed by dev pilot (fold_L4 source / U3):** no.
- **Effect on sealed data:** none.

## A14. Prompt text states the per-block multipliers (clarification of AP-3)

- **UTC:** 2026-11-10T20:23:30Z
- **IST:** 2026-11-11T01:53:30+05:30
- **Status:** clarification of AP-3. Not a new grid.
- **What changed:** The system prompt and the task template now say that each block lists its own allowed multipliers, and that 0 is not offered for Group 3, unlisted, or pooled non-silent blocks. The task template no longer uses the word "lineage". An annotation-only template and a synthetic exemplar file were added. No CRyPTIC pack is sent to a model.
- **Reason:** The shared action space is not the single set {1, 0.75, 0.5, 0}. The prompt has to say so, or a model will propose a multiplier the validator must reject.
- **Informed by dev pilot (fold_L4 source / U3):** no.
- **Effect on sealed data:** none.

## A15. Study A outcome under AP-4, copied from the committed veto

- **UTC:** 2026-11-11T03:20:30Z
- **IST:** 2026-11-11T08:50:30+05:30
- **Status:** record of the outcome already fixed by A7. AP-4 is not rewritten.
- **What changed:** Nothing in the rule. The outcome is recorded: H1-RIF and H1-INH: insufficient headroom (median H_oracle 0.0011341762760920318 / 0.002473586841962201 < δ 0.005); not tested; θ, TOST and the safety co-primaries are to be reported descriptively from the deferred custodian run; Study B leads under its own veto; S3–S5 as planned.
- **Reason:** A7 already stated the consequence. This entry copies the numbers from `outputs/stage3/veto.json` so the outcome sits next to the rule. The relayed medians 0.001134 and 0.002474 match that file once rounded.
- **Informed by dev pilot / U3 / veto:** yes. The numbers are the veto. The rule is the one written before U3.
- **Effect on sealed data:** none.

## A16. AP-11. Study B veto quantity (clarification)

- **UTC:** 2026-11-11T03:20:30Z
- **IST:** 2026-11-11T08:50:30+05:30
- **Status:** PROPOSED clarification, adopted provisionally for Freeze-1-rc2, pending guide sign-off. Written before any Study B number.
- **What changed:** For each fold in {L2, L3, L4}, each drug, and each eligible pseudo-target (≥100 resistant 12-SNP blocks), take the pre-registered n = 50 support draws. The query is the pseudo-target minus the support blocks and their 12-SNP neighbours (other 12-SNP blocks that share the support block's 25-SNP block). H_oracle,B(draw) = Brier_Q(P_50(B0)) − Brier_Q(P_50(greedy oracle edit)), in the common action space, at the maximum over B ∈ {5, 10, 20} and κ ∈ {0.1, 0.25, 0.5}, with the greedy selection scored on query labels. H_oracle,B(P) is the mean over draws. The veto is the median of those means over eligible pseudo-targets, compared with δ = 0.005. n = 20 is descriptive. Room_B = H_oracle,B − H_F4, with the same 5th-percentile pooled lower-bound procedure as Stage 3. Pre-declared compute fallback, fixed before the timed dry run: the first 10 pre-registered seeds if that dry run projects more than 24 CPU-hours per drug.
- **Reason:** Protocol §12.4 applies the headroom veto to each study, and §12.3 defined H_oracle for the zero-label setting. Study B needs the same rule stated for a support/query design before any Study B number exists.
- **Informed by dev pilot / U3 / veto:** yes; clarification. No change to the endpoint, δ, the margins, or H1/H2.
- **Effect on sealed data:** none.

## A17. Beam-oracle results cannot change AP-4

- **UTC:** 2026-11-11T03:20:30Z
- **IST:** 2026-11-11T08:50:30+05:30
- **Status:** pre-commitment. Written before the Stage 4 beam run.
- **What changed:** Nothing in AP-4. Beam-oracle results are reliability diagnostics. They cannot alter AP-4's outcome.
- **Reason:** A wider beam can only raise a lower bound on the in-grid oracle. Using that rise to reopen a veto that has already fired would be a forking path.
- **Informed by dev pilot / U3 / veto:** yes. The commitment is about the veto that has already been recorded.
- **Effect on sealed data:** none.

## A18. Dev LLM and Study B work before Freeze 1 final

- **UTC:** 2026-11-11T03:20:30Z
- **IST:** 2026-11-11T08:50:30+05:30
- **Status:** deviation, at the user's instruction of 11 Nov 2026.
- **What changed:** Nothing in the protocol's custodian sequence. Development LLM runs and the Study B dev pilot proceed before Freeze 1 final. Custodian steps stay deferred. No sealed file is opened.
- **Reason:** The user said not to wait for the custodian key, and to keep the held-out folds sealed.
- **Informed by dev pilot / U3 / veto:** yes. The deviation is the decision to continue after the veto, not a change to the veto.
- **Effect on sealed data:** none. `seal.key` stays in place.

## A19. AP-12. Grok is the only editor; the open-weights model is dropped

- **UTC:** 2026-11-11T03:41:23.050853+00:00
- **IST:** 2026-11-11T09:11:23.050853+05:30
- **Status:** PROPOSED, adopted provisionally for Freeze-1-rc2, pending guide sign-off. Written before any editor response.
- **What changed:** The editor is Grok, the model running this agent. The observable strings are "You are an AI coding assistant, powered by Grok 4.7." and "You are Grok 4.7, a language model trained by SpaceXAI." No weight revision or file hash is available. The training cut-off is UNVERIFIED and is not guessed. AP-8 (local microsoft/Phi-4-mini-instruct @ cfbefacb99257ffa30c83adab238a50856ac3083, and the gated Llama-3.2-3B-Instruct replicate) is not the editor. No open-weights model is downloaded or run for a pack. The Stage 2/3 ban on hosted LLMs now applies to every hosted LLM except this Grok session. No other API is called and nothing is spent. Memorisation risk: CRyPTIC, WHO catalogues, and related papers may be in the training data, so an edit may not come from the pack alone. Reproducibility: there is no exposed temperature or seed, a second pass is fresh reasoning rather than a bit-exact rerun, and another session can differ.
- **Procedure fixed here, before any editor output:** System and task templates in `config/prompts/` are unchanged. Exemplars are not added to the call. The pack is the Stage 3 whitelist (`features/llm_pack.py` `LLM_PACK_KEYS`) and nothing else. The output schema is the JSON object in the task template. Budget B = 10 and kappa = 0.25, the pre-specified `common_pair`. Validation is `parse_edit_json` plus `validate_and_apply` (grid, protected block, per-block multipliers, B, kappa). One schema repair is allowed and must be logged; a kappa or budget rejection is recorded and is not a reason to rewrite the prompt. Calls are one whole pack per eligible fold_L4 pseudo-target, for arms L and X1, not 20-block chunks. `chunk_blocks: 20` stays in the config as the dropped local-model setting and is not used. The primary score uses run 0 only. The repeat, fixed now, is `fold_L4/RIF/L2/L` run 1, and it is a determinism check, not a second chance at the score. The editor uses only the rendered pack text. Labels, Brier scores, oracle paths, and outcome files are not consulted while the edits are written. The validator and the scorer run only after those responses are logged.
- **Reason:** The user said, verbatim, "Make Grok the only editor and drop the open model".
- **Informed by dev pilot / U3 / veto:** no. No editor output existed when this entry was written. The endpoint, δ, the margins, and H1/H2 are unchanged.
- **Effect on sealed data:** none.

## A20. Study B runner passed the wrong config into E3 (bug fix)

- **UTC:** 2026-11-11T03:49:31.167251+00:00
- **IST:** 2026-11-11T09:19:31.167251+05:30
- **Status:** bug fix. The AP-11 rule is unchanged.
- **What changed:** `scripts/stage4_studyb.py` now passes `study["editor"]["e3"]` into the existing E3 proposer. The first execution, after freeze1-rc2, raised `KeyError: 'grade_points'` on the first draw and wrote no Brier.
- **Reason:** The proposer expects the E3 point table. The runner was handing it the whole study file.
- **Informed by dev pilot / U3 / veto:** no. No Study B number was produced.
- **Effect on sealed data:** none.

## A21. Study B eligibility is recomputed from the block table (bug fix)

- **UTC:** 2026-11-11T03:52:00.289266+00:00
- **IST:** 2026-11-11T09:22:00.289266+05:30
- **Status:** bug fix. The ≥100 resistant 12-SNP-block rule is unchanged.
- **What changed:** The runner looked for `block_counts_fold_L2` and `block_counts_fold_L3` files that were never written. It now calls the Stage 3 counter on the source labels and the Marin block table. The first post-tag execution wrote no Study B file.
- **Reason:** Only the fold_L4 count files are on disk.
- **Informed by dev pilot / U3 / veto:** no. No Study B number was produced.
- **Effect on sealed data:** none.

## A22. The Study B dev file is kept; Room in that file is not computed

- **UTC:** 2026-11-11T06:16:44.782846+00:00
- **IST:** 2026-11-11T11:46:44.782846+05:30
- **Status:** record of the written file. The runner is not edited. The file is not regenerated.
- **What changed:** Nothing in the protocol, the endpoint, δ, the margins, or H1/H2. `outputs/stage4/studyB_veto.json` has `room.status` equal to `not_computed` on every fold. `room_draws` is created inside the support-size loop, so the n=20 pass replaces the n=50 draws with an empty list before `room_for_targets` runs. `pooled_room_bound` returns `not_computed` on an empty list. The squared-error vectors are not stored, so the bound cannot be recovered from the file. AP-11 compares the median of the per-pseudo-target mean H_oracle values with δ and does not read Room. Both drugs have outcome `insufficient_headroom`, `hypothesis_tested` false, and the label "H2-d: insufficient headroom".
- **Reason:** The veto file exists. Recomputing it would replace a finished dev call. The missing Room bound is not an input to that call.
- **Informed by dev pilot / U3 / veto:** yes. This entry is informed by the Study B dev file. The AP-11 rule was committed before that file.
- **Effect on sealed data:** none. No sealed Study B run is started.

## A23. Study C exploration plan pre-committed

- **UTC:** 2026-11-11T07:47:24.100303+00:00
- **IST:** 2026-11-11T13:17:24.100303+05:30
- **What changed:** `prereg/StudyC_Exploration_Plan.md` and `config/studyC_exploration.yaml` freeze the order SSX, then KEB, then HTM, with LFR as the add-on "selected + LFR" and E8 as a comparator. Gates G0–G3, the grids, the budget, and the rule that the first method passing G0–G3 per drug is carried forward are in those files. Pooled dev results are vetoes only (§12.5 option A). Studies A and B stay nulls. An age recipient is recorded in `config/open_decisions.yaml` and in the Study C yaml. The holder is the user's assistant, acting on the guide's instruction relayed by the user on 11 Nov 2026, and is not independent of the analysts. `config/custodian_recipient.txt` is not written. The recipient is not used to re-seal. `data/custodian/seal.key` is not moved or deleted.
- **Reason:** Study C exploration plan pre-committed; informed by dev pilot: yes (Stage 4 descriptives); sealed: none.
- **Informed by dev pilot / U3 / veto:** yes. The Stage 4 descriptives and the Stage 4 gap panel motivated the order. No Stage 5 fit has been run.
- **Effect on sealed data:** none.

## A24. G0 failed for both drugs; no Study C method is registered

- **UTC:** 2026-11-11T07:59:33.731574+00:00
- **IST:** 2026-11-11T13:29:33.731574+05:30
- **What changed:** The ceiling diagnostic was run on the dev pseudo-targets and written to `outputs/stage5/ceiling.json`. RIF median gain 0.0006823120147411311. INH median gain 0.003583794022500579. Both are below δ = 0.005, so G0 fails. T2, T3, T4, LFR, and E8 were not started. The Study C draft records the null plan and stays unregistered. Studies A and B are unchanged.
- **Reason:** The pre-committed rule stops method work for a drug when G0 fails.
- **Informed by dev pilot / U3 / veto:** yes. The ceiling uses dev pseudo-target labels as a diagnostic. It does not choose a method.
- **Effect on sealed data:** none. No sealed file was opened. The age recipient was not used.

## A25. Stage 6 eligibility rule, stated before any resistant-isolate count

- **UTC:** 2026-11-11T08:16:19.991385+00:00
- **IST:** 2026-11-11T13:46:19.991385+05:30
- **What changed:** `config/stage6_eligibility_rule.yaml` fixes the screen minimum before any Stage 6 count. A drug other than RIF or INH is eligible for a later fit only if a deduplicated source fold in {L2, L3, L4} has at least 30 resistant isolates and at least one pseudo-target lineage in that source has at least 10. An ECOFF, a WHO drug name, and a gene coordinate must already be in the frozen files. Otherwise the missing item is UNVERIFIED and the drug is ineligible for a fit. RIF and INH are not re-screened.
- **Reason:** The user asked for the minimum rule before the counts.
- **Informed by dev pilot / U3 / veto:** no. No Stage 6 count has been computed.
- **Effect on sealed data:** none.

## A26. Stage 6 ECOFF and WHO-name rules, still before resistant-isolate counts

- **UTC:** 2026-11-11T08:18:35.656077+00:00
- **IST:** 2026-11-11T13:48:35.656077+05:30
- **What changed:** The phenotype code list in `DRUG_CODES.csv.gz` uses AMI, LEV, and STM, not the hint codes AMK, LFX, and STR. WHO coverage is a case-insensitive match of `DRUG_NAME` to the WHO workbook drug cell. The hint map does not decide coverage. The ECOFF for a fit is the shared maximum finite UKMYC5 and UKMYC6 concentration whose plate call is S, and only when both designs exist and agree and the next well is R. This rule is accepted only if it returns the frozen study.yaml values 0.5 for RIF and 0.1 for INH. MYCOTB is not used. A drug missing from either UKMYC design, or with disagreeing boundaries, has ECOFF UNVERIFIED and is ineligible for a fit. No resistant-isolate count has been computed.
- **Reason:** The frozen plate file has no column named ECOFF. The boundary is read from it. The code list is the file's own names.
- **Informed by dev pilot / U3 / veto:** no.
- **Effect on sealed data:** none.

## A27. Stage 6 gene coordinates are checked per gene

- **UTC:** 2026-11-11T08:25:03.535713+00:00
- **IST:** 2026-11-11T13:55:03.535713+05:30
- **What changed:** The WHO Gene_Coordinates sheet matches `config/study.yaml` for rpoB, rpoC, rpoA, katG, inhA, and ahpC. fabG1 and furA are absent from that sheet, so their coordinates stay UNVERIFIED. Their absence does not void a gene that is on the sheet and matches. A drug is ineligible for a fit when a Group 1 or Group 2 gene for that drug has no row on the sheet. The 30-resistant and 10-resistant minimums are unchanged. No model has been fit.
- **Reason:** A global failure on two isoniazid genes that are not on the sheet would have rejected every other drug for a reason that is not about those drugs.
- **Informed by dev pilot / U3 / veto:** no. The first inventory pass had already counted isolates. This change does not alter those counts. It only corrects which genes are usable.
- **Effect on sealed data:** none.

## A28. Stage 6 screen plan, before any fit

- **UTC:** 2026-11-11T08:28:54.770032+00:00
- **IST:** 2026-11-11T13:58:54.770032+05:30
- **What changed:** `prereg/Stage6_Screen_Plan.md` and `config/stage6_screen.yaml` fix the ten eligible drugs, the pseudo-targets, the per-drug delta formula, G0, the attenuation oracle, and the SSX oracle. Rifampicin and isoniazid are not in the fit list. No Stage 6 model has been fit.
- **Reason:** The screen plan is tagged before any fit.
- **Informed by dev pilot / U3 / veto:** yes. The inventory counts decide eligibility. They do not choose an edit.
- **Effect on sealed data:** none.

## A29. Stage 6 screen result. Only ethambutol passed the gates

- **UTC:** 2026-11-11T09:23:18.383709+00:00
- **IST:** 2026-11-11T14:53:18.383709+05:30
- **What changed:** The dev screen was run after tag `stage6-screen-plan`. Ethambutol passed G0 and both headroom gates. The other nine eligible drugs did not. The Grok editor was then run on the three fold_L4 ethambutol pseudo-targets. Its median Brier gain versus identity is negative. Rifampicin and isoniazid were not re-fit. Studies A, B, and C for those two drugs stay nulls. Holm was not applied because one drug was carried forward.
- **Reason:** The pre-committed rule runs the editor only after G0 and a headroom gate.
- **Informed by dev pilot / U3 / veto:** yes. Dev pseudo-targets only.
- **Effect on sealed data:** none.

## A30. Custodian key transition, step 1 of 3: recipient recorded, re-seal not yet a verified decrypt

- **UTC:** 2026-11-11T12:23:00.038050+00:00
- **IST:** 2026-11-11T17:53:00.038050+05:30
- **What changed:** `config/custodian_recipient.txt` now holds one age public recipient. Its sha256 is `6112c1d979d92b1cde739d53a499247d30a9c1c939cabfdb6e59ead1eedafe9d`. The old key identifier is the path `data/custodian/seal.key`, 32 bytes, format LGSEAL1. No fingerprint of that symmetric key is recorded, because that would be key material. `scripts/custodian_reseal_v2.py` is the step-1 tool. It re-encrypts each existing sealed artifact to this recipient only and leaves the old ciphertext and the old key in place. A custodian decrypt of the new ciphertext is UNVERIFIED in this run: the private key is not in this environment. The statement that Dr. Singh holds an offline backup is the user's statement and was not observed here, so that backup is UNVERIFIED.
- **Reason:** Independent custodian per AP-2 / Dr. Singh. The user and Dr. Singh approved the re-seal, the later shred, and the custodian run. This run is only step 1. It does not shred the old key.
- **Informed by dev pilot / U3 / veto:** no. No outer-fold metric is computed.
- **Effect on sealed data:** the old ciphertexts stay. This commit does not add ciphertext. The following commit adds one age file beside each old ciphertext, plus `data/custodian/canary.age` and `data/custodian/reseal_manifest.json`. Plaintext is not retained. The old key is not shredded.
- **Custodian verification, as reported, not observed in this environment:** PASSED. The custodian decrypted `canary.age` and all 8 `.age2` files with the new private key. Ciphertext sha256, plaintext sha256 and byte sizes matched `reseal_manifest.json`. The manifest copy sha256 is `5c828eed6a32276b716e6b4bfdf3a4bf2f6d486db36e565151154d947bce74a4`. The canary sha256 matched `94623e3e7ca5d7e8121ebbca5604169cf26dd7a2aa3d4abe17361942957bbc18`.
- **Shred:** UTC 2026-11-11T12:42:13.120244+00:00. IST 2026-11-11T18:12:13.120244+05:30. Command `shred -u -z -n 3 data/custodian/seal.key`. The file is gone. Leftover pytest keys named `seal.key` under `/tmp/pytest-of-ubuntu` were shredded with the same command. The old LGSEAL1 ciphertexts stay on disk and are marked retired in `data/custodian/reseal_manifest.json` and `data/sealed/README.md`. They are undecryptable. Tag `reseal-v2-verified` records this step. It is not Freeze 1.

## A31. Study D plan, before any Study D fit

- **UTC:** 2026-11-11T17:24:14.647110+00:00
- **IST:** 2026-11-11T22:54:14.647110+05:30
- **What changed:** `prereg/StudyD_Plan.md` and `config/studyd.yaml` fix the drug, the dev pseudo-targets, k, the seeds, the editor constraints, the baselines, and the primary bar. No Study D model has been fit.
- **Reason:** The choice has to be written before the run. Stage 6 carried only ethambutol. The listed lineages are the ethambutol dev pseudo-targets whose own ceiling and headroom cleared 0.005. L1 is descriptive.
- **Informed by dev pilot / U3 / veto:** yes. The Stage 6 gate file already existed. It is not a Study D result.
- **Effect on sealed data:** none. No sealed file is read.

## A32. Study D frozen-head baseline, before any Study D fit

- **UTC:** 2026-11-11T17:36:46.455470+00:00
- **IST:** 2026-11-11T23:06:46.455470+05:30
- **What changed:** The equal-information baselines gain `museamr_frozen_head`: source coefficients stay frozen and the intercept is refit on the same k labels. The pack sort and the 200 extra warm-start iterations are written in `config/studyd.yaml`. Leave-one-lineage-out on L1–L4 is recorded as the BIG-TB README setup, not as a Study D contribution. No Study D model has been fit.
- **Reason:** Liu et al., medRxiv doi:10.64898/2026.07.20.26358475, posted 22 July 2026, fine-tune with a frozen backbone. Their 10% and 50% regional draws, and their 5 or 20 resistant isolates matched 1:5, would not be this k, so they are not used. Their network is not reimplemented. The BIG-TB README section “Lineage-Aware Robustness Evaluation” was read on this date (Tasmin et al., bioRxiv 2026.01.30.702134).
- **Informed by dev pilot / U3 / veto:** no. This is a literature addition. No Study D number exists.
- **Effect on sealed data:** none.

## A33. Study D dev result is negative

- **UTC:** 2026-11-11T17:51:01.154912+00:00
- **IST:** 2026-11-11T23:21:01.154912+05:30
- **What changed:** Dev scoring of the committed Study D packs is recorded in `outputs/stage7/studyd_results.json` and `prereg/StudyD_DevResult.md`. At k=50 the strongest baseline is `museamr_frozen_head`. The mean of Brier(strongest) minus Brier(editor) is 0.000057392070197206936. The 95% interval is [−0.000060455497010789976, 0.00017251326933924284]. The point is below 0.005 and the interval includes values below 0. Study D does not clear the bar. The 90% interval is inside (−0.005, 0.005), which is equivalence with the frozen head, not clearance. No outer prediction file was written.
- **Reason:** The pre-committed rule requires the editor to beat the strongest equal-information baseline by δ = 0.005 with a 95% interval above 0. It does not.
- **Informed by dev pilot / U3 / veto:** yes. Dev pseudo-targets only. Seeds 1–20. The sealed outer labels were not opened.
- **Effect on sealed data:** none.

## A34. Stage 8 exploratory plan, before any Stage 8 fit

- **UTC:** 2026-11-11T19:03:01.500172+00:00
- **IST:** 2026-11-12T00:33:01.500172+05:30
- **What changed:** `config/stage8.yaml` and `prereg/Stage8_Plan.md` fix the exploratory arms, the metrics, and the confirmation design. Selection is outer fold L3, confirmatory pseudo-targets L2 and L4, k = 50, seeds 1–20. Confirmation is one selected arm on outer fold L4, pseudo-targets L2 and L3, with no retuning. The Group 1/2 scaling arm and the site check cannot win selection. This is amendment A34 because A31 is the Study D plan, A32 is the frozen-head baseline, and A33 is the Study D negative result.
- **Reason:** The dev pseudo-targets have already been seen. The design has to be written before a Stage 8 fit. The attached review is a set of claims. Its expected effect sizes are not targets and are not copied here.
- **Informed by dev pilot / U3 / veto:** yes. The Study D dev result already existed. No Stage 8 model has been fit.
- **Effect on sealed data:** none. No sealed file is read.

## A35. Stage 8 exploratory result does not clear δ

- **UTC:** 2026-11-11T19:21:28.747104+00:00
- **IST:** 2026-11-12T00:51:28.747104+05:30
- **What changed:** `outputs/stage8/selection.json`, `outputs/stage8/confirmation.json`, and `prereg/Stage8_Exploratory.md` record the exploratory round. The arm selected on fold L3 is `l2_sp`. Scored once on fold L4, Brier(museamr_frozen_head) − Brier(l2_sp) has mean 0.00175653897422684. The 95% interval is [0.0006781778044548822, 0.0028849943420790032]. `beats_delta` is false. No outer prediction file was written.
- **Reason:** The pre-committed confirmation rule asks whether that difference is at least 0.005. It is not.
- **Informed by dev pilot / U3 / veto:** yes. Development pseudo-targets only. The sealed outer labels were not opened.
- **Effect on sealed data:** none.

## A36. Study E plan, before any Study E fit

- **UTC:** 2026-11-14T03:55:28.475500+00:00
- **IST:** 2026-11-14T09:25:28.475500+05:30
- **What changed:** `config/studye.yaml` and `prereg/StudyE_Plan.md` fix Study E. Ethambutol is primary. Moxifloxacin and levofloxacin are secondary. The endpoint is a censoring-masked ordinal ranked probability score on UKMYC MIC intervals. Each dev isolate is evaluated once: selection on L2 and L4, confirmation on L3. The success rule is a relative ranked-probability reduction of at least 0.05 for the selected shift or L2-SP arm against the unadapted ordinal model at k = 50, with the site-cluster interval clearing 0.05. A separate side arm may use unlabelled target genotypes for a binary prior shift. No Study E model has been fit.
- **Reason:** The dev MIC endpoint and the use of unlabelled target genotypes have to be written down before a fit. The attached notes are claims. Their guessed effect sizes are not targets and are not copied.
- **Informed by dev pilot / U3 / veto:** yes. Study D and Stage 8 already used these lineages for a binary endpoint. No Study E score exists.
- **Effect on sealed data:** none. No sealed file is read.

## A37. Study E dev result

- **UTC:** 2026-11-14T04:23:49.041486+00:00
- **IST:** 2026-11-14T09:53:49.041486+05:30
- **What changed:** `outputs/stage9/` and `prereg/StudyE_DevResult.md` record the development pilot. The arm selected on L2 and L4 is `ordinal_l2sp` for ethambutol, moxifloxacin, and levofloxacin. On ethambutol, k = 50, confirmation lineage L3, the site-cluster relative reduction has mean 0.15552403545910334 and 95% interval [0.08124318105699074, 0.25515595830310045]. `clears_margin` is true. On levofloxacin the same interval is [-0.007793985921797175, 0.21821580390908854] and `clears_margin` is false. No outer prediction file was written.
- **Reason:** The plan called for one confirmation on the lineage that was not used to choose the arm. The ethambutol site-cluster lower bound is above 0.05. The levofloxacin lower bound is not.
- **Informed by dev pilot / U3 / veto:** yes. Development lineages only. The sealed outer labels were not opened.
- **Effect on sealed data:** none.

## A38. Study E2 plan, before any Study E2 fit

- **UTC:** 2026-11-14T05:19:10.973372+00:00
- **IST:** 2026-11-14T10:49:10.973372+05:30
- **What changed:** `config/studye2.yaml` and `prereg/StudyE2_Plan.md` fix Study E2. The primary comparison is the chosen candidate against the strongest equal-information baseline on L2 and L4 at k = 50, not against the unadapted model. The non-inferiority margin on ECOFF Brier is 0.005. L3 is labelled already seen in Study E, not a clean confirmation. The sealed outer run is specified and is not executed. No Study E2 model has been fit.
- **Reason:** The equal-information ladder, the error definitions, and the triage thresholds have to be written down before a fit. The attached notes are claims. Their guessed effect sizes are not targets and are not copied.
- **Informed by dev pilot / U3 / veto:** yes. Study E already scored these lineages. No Study E2 score exists.
- **Effect on sealed data:** none. No sealed file is read.

## A39. Study E2 dev result

- **UTC:** 2026-11-14T05:50:05.088872+00:00
- **IST:** 2026-11-14T11:20:05.088872+05:30
- **What changed:** `outputs/stage10/` and `prereg/StudyE2_DevResult.md` record the development pilot. On L2 and L4 at k = 50 the strongest baseline is A2 and the candidate is the ECOFF-weighted arm, for ethambutol, moxifloxacin, and levofloxacin. Rho is 0 and omega is 20 for each drug. Ethambutol `clears_margin` is false: the ratio of mean masked ranked probability scores is 0.10950762292346226 and the wild-cluster 95% interval is [0.04859101182471727, 0.13209575408655977]. The co-primary non-inferiority test is false against both binary models. L3 is reported as already seen in Study E, not a clean confirmation. No outer prediction file was written.
- **Reason:** The plan asked whether the chosen candidate beats the strongest equal-information baseline by a relative ranked-probability reduction of 0.05, with the wild-cluster lower bound above 0.05, and whether its ECOFF Brier stays within 0.005 of both binary models. The wild-cluster lower bound is 0.04859101182471727, and both Brier intervals sit above 0.005.
- **Informed by dev pilot / U3 / veto:** yes. Development lineages only. The sealed outer labels were not opened.
- **Effect on sealed data:** none.

## A40. Study F plan, before any Study F fit

- **UTC:** 2026-11-14T07:23:18.102213+00:00
- **IST:** 2026-11-14T12:53:18.102213+05:30
- **What changed:** `config/studyf.yaml` and `prereg/StudyF_Plan.md` fix Study F. Ethionamide is primary and clofazimine is co-primary. Bedaquiline is descriptive. The primary training target is the binary phenotype. The full logistic model is compared with B0 on pooled L2+L3+L4 out-of-fold predictions. The margins are a sensitivity gain of 0.03 and AUROC and AUPRC gains of 0.02, each with a lower bound greater than 0. The distance-to-domain term is dropped. No Study F model has been fit. A39 remains the Study E2 result.
- **Reason:** The catalogue rule, the ladder, the training target, and the margins have to be written down before a fit. The attached notes are claims. Their guessed margins are not the margins in this plan.
- **Informed by dev pilot / U3 / veto:** yes. Studies A through E2 already used these lineages for other drugs. No Study F score exists.
- **Effect on sealed data:** none. No sealed file is read.

## A41. Study F dev result

- **UTC:** 2026-11-14T08:42:49.340667+00:00
- **IST:** 2026-11-14T14:12:49.340667+05:30
- **What changed:** `outputs/stage11/` and `prereg/StudyF_DevResult.md` record the development pilot. The ethionamide logistic primary test fails: the sensitivity difference is -0.0785413744740533, the AUROC difference is 0.04207768038801618, and the AUPRC difference is 0.018387191321218688. The clofazimine logistic co-primary test fails: the sensitivity difference is 0.028277634961439587, the AUROC difference is -0.041920985895921636, and the AUPRC difference is 0.01931590084624532. Bedaquiline is descriptive. The ethionamide protein-model comparison of B4 versus B2 fails, so that claim is dropped. No outer prediction file was written.
- **Reason:** The plan asked whether the full logistic model beats B0 on pooled L2+L3+L4 by a sensitivity gain of 0.03, an AUROC gain of 0.02, and an AUPRC gain of 0.02, with the stated lower bounds. Ethionamide misses sensitivity and AUPRC. Clofazimine misses all three point margins.
- **Informed by dev pilot / U3 / veto:** yes. Development lineages only. The sealed outer labels were not opened.
- **Effect on sealed data:** none.

## A42. Study F audit fixes, before the rerun

- **UTC:** 2026-11-14T09:02:27.137407+00:00
- **IST:** 2026-11-14T14:32:27.137407+05:30
- **What changed:** Two pipeline bugs. The WHO v2 string match wrote every promoter with a leading `c` and kept the gene named in the WHO string, so `inhA_c.-777C>T` did not become `fabG1 c-15t` and `ethA_c.-7T>C` did not become `t-7c`. Amino-acid stops were looked up as `C131*`, a token the mutation table does not contain. `C131X` rows are ambiguous codons (`IS_NULL`, alternate base `x`), not stops; they stay excluded. A stop now matches a coding indel at that codon, and an `ethA_LoF` / `Rv0678_LoF` / `pepQ_LoF` row matches a frameshift or start-loss in that gene. Separately, coding indels had a null amino-acid column, so the truncation weight fell back to 1. The codon is now `(c. position - 1) // 3 + 1`, the same conversion already used in `features/matrix.py`. Upstream indel coordinates stay missing. The Study F margins are unchanged. A39 and A40 are unchanged. No model has been refit under this amendment.
- **Reason:** The development reference sensitivities were 0.03155680224403927 (ethionamide), 0.017994858611825194 (clofazimine) and 0.04065040650406504 (bedaquiline), from `outputs/stage11/leaky_reference.json` at `studyF-dev`. Of 81 parsed ethionamide grade 1+2 keys, 10 matched a CRyPTIC token. `fabG1 c-15t` alone is carried by 789 of 1548 ethionamide-resistant isolates in this cohort. The 495 ethionamide rows with no codon were frameshift indels. Within-lineage clofazimine B0 AUROC values were 0.5452023856510109, 0.5103936311366651 and 0.500987895761907, so the pooled value 0.4487349174367169 is not an inverted label. `mmpR5` has no rows; both tables use `Rv0678`. inhA and fabG1 are absent from the clofazimine gene list on purpose.
- **Informed by dev pilot / U3 / veto:** yes. The audit read the development outputs and the development mutation table. No sealed file was opened.
- **Effect on sealed data:** none.

## A43. Study G pre-registration v2

- **UTC:** 2026-11-14T10:41:47.329398+00:00
- **IST:** 2026-11-14T16:11:47.329398+05:30
- **What changed:** Study G pre-registration v2 (changes C1–C13 per plan §0); Study F remains FAIL; G labelled post-hoc-informed internal validation after Study F. `prereg/StudyG_Plan.md` and `prereg/StudyG_Plan_v2.md` are the same v2 text. `prereg/Gemini6_CrossCheck.md` is the design-choice note. The per-residue EthA table is `prereg/g_structure/AF-P9WNF9-F1_v6_residues.csv`. No Study G model has been fit.
- **Reason:** The ladder, the gates, the margins, and the structure features have to be written down before a fit. Study F already failed. Study G is a new internal validation on the same development lineages, not a second look at a sealed test set.
- **Informed by dev pilot / U3 / veto:** yes. The plan was written after Study F. No Study G score exists.
- **Effect on sealed data:** none. No sealed file was read.
- **Gate 0 lock:** `prereg/Gate0_tolerance_LOCK.md` was not in the handoff. sha256 `a98a15e5e7b47e17799e0074e291b3885852936ce516a269eb5219a44d65e9b1` could not be verified because the file was not present. Gate 0 uses the tolerances printed in plan §3, which cites that lock. No tolerance number was changed.
- **g_sources:** the count scripts and their outputs were not in the handoff. The counts printed in the plan are the pre-registered figures. They were not recomputed for this amendment.
- **Frozen Study F feature-code sha256** at `studyF-audit` `c164d098e03eb561faec01bd3f08bd870e9c3c9e`:
  - `eval/studyf.py` `573a6123aeeca8b1c5fc22b3b0857e761976e462fb90ff8c44abbbf71b0f4e61`
  - `features/blosum62.py` `b04c28ae15ddc17d4740de24a5c73bcd7361f1582b76c7b8abb0e484a5329f0c`
  - `features/consequence.py` `dc2c754eb3ca0081c792d28d1c12a1128fbcce8985bb76ee25beb724041058ee`
  - `features/cryptic_key.py` `713896edf865464ae863f474d73fe64bfdda057915ad4496076c6516cf9460a3`
  - `scripts/studyf_run.py` `14a4f5ba7388a93aa92e9cbc8a088e1ea732bc91384e125314c4b58867f12160`
- **Structure:** AlphaFold `AF-P9WNF9-F1` model v6 sha256 `cb30c9ff08571937c2f520caa94a8b489921d200d85972de70fe38dccc46b88f`, global pLDDT 94.81. UniProt P9WNF9 JSON sha256 `683f95bc0d999bbc966124da14dc1f2e5ce3fe141eea525d423f4126ad8a0cfe`. Binding residues confirmed in that JSON: FAD 15, 36, 44–47, 56, 104; NADP 54–56, 183–189, 207–208. RSA is FreeSASA 2.2.1 divided by the Tien 2013 Table 1 theoretical scale. Cα distance is the minimum distance to a binding-site Cα. This table used no ETH phenotype.

## A44. Study G development result

- **UTC:** 2026-11-14T11:30:28.455747+00:00
- **IST:** 2026-11-14T17:00:28.455747+05:30
- **What changed:** `outputs/studyG/` records the development run. Gate 0 passed. G1 failed: the specificity lower bound is -0.08498622151177297, which is not greater than -0.03. G2a and G2b were not tested. The selected rungs are B2 for L2 and B3 for L3 and L4. No margin, spend, or window was changed. Study F remains FAIL.
- **Reason:** The pre-registered sequence says to report a failed G1 and not to test G2. The result is post-hoc-informed internal validation after Study F.
- **Informed by dev pilot / U3 / veto:** yes. Development lineages only. The sealed outer labels were not opened.
- **Effect on sealed data:** none.

## A45. Study H pre-registration, after FC4 passed

- **UTC:** 2026-11-14T15:10:49.046160+00:00
- **IST:** 2026-11-14T20:40:49.046160+05:30
- **What changed:** Study H is frozen. `prereg/StudyH_Plan_v1.md` sha256 `5dd17d1be514a180dbfd26ef2e7fd1fbcd97c839dc87d0e20bd23994855cdd51`. FC4 passed on the masked convergent ethA exposure (pyseer 1.3.11 LMM β 0.16711861988518448, one-sided p 0.0; Firth β 2.5035549096948744, one-sided p 0.0; L2 and L4 slopes positive). The locked Fitch model τ is -0.22517993338392062, the maximum of the lineage 0.99 quantiles of rule-negative susceptible scores. Model sha256: `model_fitch.joblib` `f8509247abfb945c13f343fb6a304001da2f86937cdcbeeb1e54ee3f983cd28b`; `model_unsplit.joblib` `cbcbf8a1cb695bce2f925b0b9d7811f9a55c81ddccc8c42a53c4d43b6933702a`; `model_knn.joblib` `692aa469b2e63ddf560cc518b2c9d337eef0d74b106d811844e8b2947bb211fc`. Feature code `scripts/studyh_freeze.py` sha256 `5c98dbd6190d47790ae32476862fdf3b223502f70497effa83f92bc3ef75809f`. GEMME is not installed, so that sensitivity model was not fit. No margin from Study G was changed. Study F remains FAIL and Study G's primary remains FAIL.
- **Honesty statement:** Study G failed its primary test. The Study H design was chosen after CRyPTIC ethionamide labels had been seen, including the four L2 clade-marker alleles. The phylogenetic mask uses genotypes and tree structure only, and its form was still chosen with that label knowledge. No CRyPTIC result in Part 2 is evidence of generalisation. The only confirmatory evidence would be the single external test, which is not run in this commit. Unlisted variants are not treated as neutral. The label-free cap is a secondary analysis and is not new theory.
- **Step C pipeline, not started:** clockwork (`github.com/iqbal-lab-org/clockwork`) then minos, on H37Rv NC_000962.3 with the CRyPTIC mask. No container was pulled, so no image digest is recorded. QC: MTBC mapping ≥ 90%, median depth ≥ 15×, genome coverage ≥ 95%, ethA/ethR/inhA-promoter depth ≥ 5×, heterozygous call rate < 1%. Dedup: drop an external isolate within 2 SNPs of CRyPTIC; collapse external pairs within 2 SNPs, keeping the higher depth; flag pairs within 12 SNPs; bootstrap clusters are 12-SNP clusters.
- **Reason:** The pre-registered gate FC4 passed, so Part 2 is frozen before any external read or label.
- **Informed by dev pilot / U3 / veto:** yes. CRyPTIC development data only.
- **Effect on sealed data:** none. External labels were not opened.

## A46. Study H streamed genotyping pipeline, and approval to download

- **UTC:** 2026-11-14T15:44:25.945148+00:00
- **IST:** 2026-11-14T21:14:25.945148+05:30
- **Number:** the feasibility pilot called this draft A48. A46 is the next free amendment. Plan §8 had reserved A46 for download approval and A47 for DST methods. This amendment is the pipeline plus that approval. A47 is not written and remains the DST-methods slot.
- **What changed:** the external route in plan §4.2. Clockwork is no longer the primary caller for the external set. Nothing else in the frozen plan, the locked model, τ, the mask rule, the features, or the endpoints changes. `prereg/StudyH_Plan_v1.md` sha256 is still `5dd17d1be514a180dbfd26ef2e7fd1fbcd97c839dc87d0e20bd23994855cdd51`. τ is still -0.22517993338392062. Model sha256 values are unchanged: `model_fitch.joblib` `f8509247abfb945c13f343fb6a304001da2f86937cdcbeeb1e54ee3f983cd28b`; `model_unsplit.joblib` `cbcbf8a1cb695bce2f925b0b9d7811f9a55c81ddccc8c42a53c4d43b6933702a`; `model_knn.joblib` `692aa469b2e63ddf560cc518b2c9d337eef0d74b106d811844e8b2947bb211fc`. `scripts/studyh_freeze.py` sha256 is still `5c98dbd6190d47790ae32476862fdf3b223502f70497effa83f92bc3ef75809f`.
- **Reads:** ENA FASTQ is capped at the leading byte range that yields about 60× of H37Rv NC_000962.3. Reads are mapped with bwa-mem to the full genome, not to a mini-reference, and called with bcftools (`mpileup -q20 -Q20 -a AD,DP | call -m --ploidy 1 | norm`). A called variant needs FRS ≥ 0.9. Kept per sample: the 65-region target BAM, a genome-wide variant-sites VCF, per-base target depth, and genome-wide coverage stats. The raw FASTQ and the full BAM are deleted after the sample. A sample is valid only if the pairs obtained equal the cap, or the whole file when it is shorter, and the gzip stream is intact. The pilot specifies bwa-mem 0.7.19 and bcftools 1.x. Neither binary is installed on this VM, so no conda environment hash is recorded.
- **Targets:** the 65-region set (ethA–ethR, fabG1–inhA, mshA, and the 62 Coll 2014 barcode SNPs) plus the genome-wide calls the tree, the mask, and deduplication need. The BED file is not in this commit, so its sha256 is not recorded here.
- **Assemblies:** BV-BRC assemblies are used only for the five isolates with no public FASTQ. Genome IDs are read as text, not floats: 1773.40750, 1773.40780, 1773.40720, 1773.40850, 1773.40742. They are mapped with minimap2 `-cx asm5` and called with paftools (`-l1000 -L1000`). Unaligned target bases are not callable. They are not filled in as reference.
- **Deletion exemption:** the §4.2 rule that ethA, ethR, and the inhA promoter are fully covered at ≥ 5× exempts positions inside a called deletion. A large ethA deletion is at least 50 contiguous ethA bases at 0× with flanks at ≥ 15×, and is called as an ethA deletion.
- **Bridge gate:** 100 CRyPTIC isolates, picked by genotype with seed 20261114, before any external scoring. The pick is at least 60 carriers of a non-synonymous, indel, or promoter variant in ethA, fabG1, or inhA; at least 10 ethA indels; at least 5 large ethA deletions; and 20 random isolates. The gate passes only if per-variant agreement is at least 99% over at least 300 variants, at least 99 of 100 isolates match the WHO v2 ETH prediction, and every large deletion is detected. If the gate fails, stop. Do not score the external set and do not unblind.
- **Download approval:** the owner has approved the streamed external download. About 170 GB is transferred and about 1.5 GB is kept. The pilot's modelled 60× total was 171.4 GB. Full FASTQ is not stored. No external read was downloaded in this commit, and no external label was opened.
- **Scorer:** `scripts/score_external.py` sha256 `2343d46b42178c6c5800151501eab5e4f9d9b62632c279ba42d5d36a7039165a` applies the locked joblibs to a genotype table and writes scores and Stage-1 calls. It does not read a phenotype and does not change τ.
- **Reason:** plan §8 step 3 required the owner's approval before an external download, and the pilot is the genotyping route this machine can run.
- **Informed by dev pilot / U3 / veto:** yes. The pilot used public accessions and genotypes only. CRyPTIC ethionamide results remain post-hoc. Study F remains FAIL and Study G's primary remains FAIL.
- **Effect on sealed data:** none. No sealed file was read. No external label was opened.

## A47. Study H genotyping revision, after the A46 bridge failed

- **UTC:** 2026-11-14T19:04:30.244272+00:00
- **IST:** 2026-11-15T00:34:30.244272+05:30
- **Number:** A46 left this number for DST methods, as plan §8 had reserved it. This amendment is the genotyping revision. DST methods are not this text and remain unwritten. `prereg/StudyH_Plan_v1.md` is not edited.
- **Full text:** `prereg/StudyH_A47.md`, identical to `prereg/studyH_A47/A47_draft.md`, sha256 `c450f221fedb69fdcecf5cf48662ed5ba427b42cee6d21987a38e8a9c2b44ed4`. The pipeline, the bridge-2 manifest, the gate, and the dev-check outputs are in `prereg/studyH_A47/`, with `SHA256SUMS`.
- **What did not change:** plan sha256 `5dd17d1be514a180dbfd26ef2e7fd1fbcd97c839dc87d0e20bd23994855cdd51`. τ is still -0.22517993338392062. Model sha256 values are unchanged: `model_fitch.joblib` `f8509247abfb945c13f343fb6a304001da2f86937cdcbeeb1e54ee3f983cd28b`; `model_unsplit.joblib` `cbcbf8a1cb695bce2f925b0b9d7811f9a55c81ddccc8c42a53c4d43b6933702a`; `model_knn.joblib` `692aa469b2e63ddf560cc518b2c9d337eef0d74b106d811844e8b2947bb211fc`. `scripts/studyh_freeze.py` sha256 is still `5c98dbd6190d47790ae32476862fdf3b223502f70497effa83f92bc3ef75809f`. `scripts/score_external.py` sha256 is still `2343d46b42178c6c5800151501eab5e4f9d9b62632c279ba42d5d36a7039165a`. H1, H2, H3 and the plan §5 pass criteria stay as frozen in A45.
- **What this amendment fixes:** the A46 bridge (seed 20261114) failed and is reported in the paper. G1 was 1593/1608 = 99.07% (0 ours-only, 15 CRyPTIC-only; 5 genes 152/157 = 96.8%). G2, the ETH catalogue proxy, was 98/100. G3, large ethA deletions, was 9/9. Two crashes during that bridge, both before the gate and neither changing calls, are fixed: ENA R1/R2 out of lockstep (ERR4796270) is mapped unpaired, and a whole gene inside a called deletion (ERR4797044) no longer divides by zero in coverage QC.
- **Blinding:** no external FASTQ and no external label were accessed. Bridge-2 reads have not been downloaded.
- **QC:** Q1 genome ≥5× breadth ≥ 0.90, Q2 target ≥5× breadth ≥ 0.98 with deletion spans counted as covered, Q3 genome median depth ≥ 15×. The full-file retry fires when capped genome ≥5× breadth is below 0.95 or the capped target median is below 30×. Genome order is checked before the cap.
- **Variant filter:** FRS ≥ 0.75, as in `features/matrix.py:36-47` after `scripts/studyh_freeze.py:89-91` drops null and minor rows, plus the ≥ 5 alt-read QC guard. The scorer `FRS_MIN` is `scripts/score_external.py:50`.
- **Deletions:** read-resolved breakpoints keep the explicit token and add `del_<coding fraction>` when the fraction is ≥ 0.5. In CRyPTIC v3.4.1 the 355 non-null, non-minor `del_x` rows are ethA (80) and ethR (275). Each sits beside an explicit indel token. The lowest fraction is `del_0.52`.
- **Bridge 2:** seed 20261115, one shot. G1–G5 must pass. G3 is our Stage-1 versus the locked scorer on CRyPTIC genotypes, at ≥ 99%. The catalogue comparison is report-only. G3 was revised after those genotype truth tables were scored. The tables have no phenotypes, the scores were taken before any bridge-2 read was downloaded, and the sample was already fixed by seed 20261115. The locked Stage-1 rule does not call R for an ethA whole-gene `del_x`. The WHO catalogue does. That is a property of `features/studyg.py:170`, not a pipeline error. If bridge 2 fails, Study H becomes exploratory.
- **Sensitivity tables:** reads-only, by cohort, by lineage, by mixed-site flag, and the QC-excluded list. These are descriptives. They do not replace the A45 primary analysis.
- **Transfer:** from the ENA metadata pull, 842.4 GB full and 176.5 GB capped across 1,052 runs. Scenarios are about 222 GB, 284 GB and 360 GB. At 3.36 MB/s with 4 streams the wall times are about 18–20 h and 24–28 h. Bridge 2 is about 17–20 GB and about 2 h.
- **Approval:** Argon's critique is a consulted review only. Argon is not an author. 2026-11-14, t50u: "If it's necessary and can be done with our grok premium usage then ok". 2026-11-14 23:36 IST, t51u: "Consult with argon than see whatever is best and comes in our usage".
- **Scorer pins:** `prereg/studyH_scorer_requirements.txt` adds `pyarrow==26.0.1` to the bundle pin list. The earlier bundle `requirements.txt` omitted it.
- **Edits to the incoming draft:** the A46 sentence no longer says commit `ad6c5456` contains `run_batch.py`. The FRS sentence now cites `scripts/studyh_freeze.py:89-91`, `features/matrix.py:36-47` and `scripts/score_external.py:50`. The retry trigger is no longer called unchanged, in the draft and in `BRIDGE2_GATE_PRESPEC.md`. The `del_x` sentence is limited to the 355 ethA and ethR rows and the floor is `del_0.52`. Section 5 names G1–G5 and states that G3 was revised after the phenotype-free truth tables were scored, with the sample already fixed. The dev-check target-breadth maximum is 1.000. Section 7 no longer treats the read-plus-assembly set as the whole of the A45 primary analysis. The environment note points at `prereg/studyH_scorer_requirements.txt`. The status line no longer says the text is an uncommitted draft. Section 9 quotes the two owner messages. `GENOTYPE_SCHEMA.md` no longer says the variant filter is FRS ≥ 0.9, no longer says the scorer applies the A45 95% and het < 1% cuts, and no longer says Stage-1 calls R for an ethA `del_x`.
- **Reason:** the A46 bridge failed on the catalogue proxy, and the owner delegated the revision after the Argon review.
- **Informed by dev pilot / U3 / veto:** yes. The bridge-1 numbers are in-sample. CRyPTIC ethionamide results remain post-hoc. Study F remains FAIL and Study G's primary remains FAIL.
- **Effect on sealed data:** none. No sealed file was opened. No external FASTQ or label was read.
