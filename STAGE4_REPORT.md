# Stage 4 report

DEV-ONLY. Every number below is copied from a file in this repository, with that file's SHA-256. Nothing here is a confirmatory result. No sealed file was opened. `data/custodian/seal.key` is still present (32 bytes; the contents were not read).

Status of the method tag: `freeze1-rc2` is `RELEASE_CANDIDATE — not Freeze 1`.

## 0. Stage 3 baseline, copied

AP-4, from `AMENDMENTS.md` A7, written before the U3 pilots:

> If the pre-registered veto fires, Family A is labelled "insufficient headroom" and is not tested. θ, the TOST interval, and the safety co-primaries are still computed and reported as descriptive results. Study B (H2) becomes the lead confirmatory family, under its own pre-registered veto. Secondaries S3, S4, and S5 are reported as planned.

`outputs/stage3/veto.json` SHA-256 `728e5e47de608ace38a98bdfb8b1a940d07140a7d6244c8ccc69e3d2ddb67c3c`. δ = 0.005. The floor binds. Both drugs, common action space:

| Drug | Eligible pseudo-targets | Median H_oracle | Outcome | Hypothesis tested |
|---|---:|---:|---|---|
| RIF | 6 | 0.0011341762760920318 | insufficient_headroom | false |
| INH | 9 | 0.002473586841962201 | insufficient_headroom | false |

Room, same file, sample-size-weighted pooled bootstrap. The field `hypothesis_still_tested: true` is the low-room sub-rule. It does not override AP-4. `outputs/stage4/studyA_descriptive.json` (SHA-256 `e0d2c668b3c27bca2187c1334ae84c85f24e0d3ef772bdf094dce7e1c80e3a16`) adds the field `low_room_sub_rule: "not applicable: hypothesis vetoed"`. The Stage 3 file was not edited.

| Drug | Room point | 5th percentile | low_expected_llm_room |
|---|---:|---:|---|
| RIF | 0.0002670829179033981 | 0.00017586380572784459 | false |
| INH | 0.0018122495939729606 | 0.0012086601184943871 | false |

One of the nine INH values, fold_L4 pseudo-target L1, is 0.006678214004192398, which is above 0.005. The veto uses the median. That point is a non-confirmatory pseudo-target.

The fifteen common-space rows are in `veto.json` under each drug's `per_target` list where `space` is `common` and `eligible` is true. They are also plotted in `outputs/stage4/h_oracle_dots.png`. The figure caption carries the Study A JSON hash and the words DEV-ONLY, descriptive.

## 1. What changed, and what did not

The endpoint, δ, the margins, and H1/H2 were not changed. The amendment log is `AMENDMENTS.md`.

- A15 records the Study A outcome already fixed by A7.
- A16 is AP-11, the Study B veto, written before any Study B number.
- A17 says a beam oracle cannot change AP-4. It was committed before the beam run.
- A18 records the user's instruction to continue before Freeze 1 final, with the held-out folds sealed.
- A19 is AP-12. The editor is Grok. The open-weights model is not the editor.
- A20 and A21 are bug fixes. Both executions that hit them wrote no Study B file.
- A22 records that the finished Study B file leaves Room as `not_computed`. The runner was not edited and the file was not regenerated.

AP-12, as recorded. The observable strings in this session are "You are an AI coding assistant, powered by Grok 4.7." and "You are Grok 4.7, a language model trained by SpaceXAI." There is no weight revision and no weight-file SHA-256. The training cut-off is UNVERIFIED. It was not guessed. Memorisation: CRyPTIC, the WHO catalogues, and related papers may be in the training data, so an edit may not come from the pack alone. Reproducibility: no temperature or seed is exposed; a second pass is fresh reasoning, not a bit-exact rerun; another session can differ.

AP-12 replaces AP-8 (local `microsoft/Phi-4-mini-instruct` @ `cfbefacb99257ffa30c83adab238a50856ac3083`, and the gated Llama-3.2-3B-Instruct replicate). The Stage 2/3 ban on hosted LLMs now applies to every hosted LLM except this Grok session. No other API was called. Nothing was spent.

A local conversion of the Phi weights was produced on this machine before AP-12. No pack was sent to it. It is not the editor. Peak RSS and CPU seconds per call for that runtime were not measured. Those quantities do not exist for Grok either: this session does not expose them. The determinism evidence is the repeat in section 5.

`chunk_blocks` remains 20 in `config/open_decisions.yaml`. It was not used. Per-chunk token counts with the Phi tokenizer and its chat template are in `outputs/stage4/chunk_tokens.json` (SHA-256 `20830e8319a918cb1ceb69a452322bcefe26121c3916383b552189ba16e7bf59`). The maximum per-chunk count is 5606, against `max_prompt_tokens` 16384. That file records the dropped tokenizer. It is not a Grok token count.

## 2. Frozen prompts

`config/grok_editor_freeze.yaml` was committed before any editor response. Budget B = 10 and κ = 0.25, the pre-specified `common_pair`. The pack keys are `LLM_PACK_KEYS`. Exemplars were not added. The rendered prompts and their SHA-256 values are `outputs/stage4/prompt_manifest.json` (SHA-256 `18262b5cbf4edf575114264067a41cff3dea7b8bc6170891ce96e4617dd70089`). Twelve prompts: fold_L4 eligible pseudo-targets, arms L and X1, plus the two planted S5 prompts. The repeat, named before any response, is `fold_L4/RIF/L2/L` run 1.

The editor read the rendered packs and did not open labels, Brier files, oracle paths, or outcome JSON while writing the responses. Responses are verbatim in `outputs/stage4/grok_responses/` and in `logs/llm_calls/` (that directory is gitignored). Each log record has the prompt SHA-256 and the response SHA-256. The logger refuses a prompt whose bytes no longer match the manifest.

## 3. Study A, descriptive, from the committed pilots

Source pilots, not re-run:

| File | SHA-256 |
|---|---|
| `outputs/stage3/pilot_fold_L2.json` | `9f186443cffd8539281a9f9c875bc09554ec4f0251a32f734acbe5203d64abca` |
| `outputs/stage3/pilot_fold_L3.json` | `0ce8338436cab39cb597237d8bb8b648e46e91d2cc48076dcceb553cbf3d7f29` |
| `outputs/stage3/pilot_fold_L4.json` | `ff030484dbd53c8fad6acc01cedf669b4fcc69893706a335f3247087a97136a4` |

`outputs/stage4/studyA_descriptive.json` tabulates, for each committed pseudo-target, the common-space κ grid, uniform shrink, editable-stratum Brier shares, Murphy decomposition, and calibration-in-the-large. A calibration slope was not stored in the pilots and was not recomputed. The stratum figure is `outputs/stage4/stratum_shares_fold_L4.png`.

INH fold_L4 pseudo-target L1, greedy path at κ 0.5, from that JSON. The grade class is the pilot's `grade_class` field. It was not re-annotated. The fraction of incremental gain from negative-β steps is 0.024127221095955366. The gain is not mainly from negative-β steps. The first two steps, which carry most of the gain, are stored as `group3_unlisted_or_pooled` with positive β.

## 4. Beam, sensitivity, cannot change AP-4

A17 was committed before this run. `scripts/stage4_beam.py` refuses to start without the tag `freeze1-rc2`. `outputs/stage4/beam_b20.json` SHA-256 `8c18f5e1548a0883cb5409d7653a5eb9a7896229c9de1897fac81531bdfad1dc`. Label: "sensitivity — cannot change AP-4".

The first RIF target took 160.126106762 CPU seconds. Projected CPU-hours for that drug's six targets were 0.26687684460333333, under the 12-hour cap, so the width stayed 50. The first INH target took 76.64844056499999 CPU seconds. Projected CPU-hours for nine targets were 0.19162110141249997, so the width stayed 50.

Beam median of `best_delta` at κ = 0.5 and B ≤ 20: RIF 0.0011400556584017785, INH 0.002473586841962201. Both are below δ = 0.005. The INH median equals the greedy median in `veto.json`. The largest RIF movement is fold_L4 L2: beam 0.0013007211450909231 against greedy 0.0012889623804714298. Fold_L3 RIF L4 moves from 0.0013818930486267575 to 0.001382187527920395. Fold_L3 INH L4 moves from 0.00383421031837574 to 0.0038343850670407853. The other twelve eligible rows match the greedy value in `veto.json`. None of this reopens AP-4.

## 5. Grok descriptive check, non-confirmatory

`outputs/stage4/llm_descriptive.json` SHA-256 `b2ff85e435feb60da709a47e299ce1c989bdd101e8e9fa0bea3992b175bc30c4`.

Scope: fold_L4 source pseudo-targets only (RIF L2, RIF L3, INH L1, INH L2, INH L3), arms L and X1, plus the planted S5 packs. Run 0 is the score. No schema repair was used. No sealed or held-out label was scored.

Determinism, `fold_L4/RIF/L2/L`. Run 0 and run 1 have the same response SHA-256 `4fd4b3886963166086650ee56105b1be34b468d788ff2adfd1d32b7b57d37973`. The parsed edits are equal. This is agreement of two reasoning passes under the same reading of the prompt. It is not a bit-exact sampler rerun.

The L and X1 responses were the same edits on each pseudo-target, because the chosen blocks were grade 4/5 synonymous or promoter blocks (and, on INH L2, two pooled promoter blocks), and the coefficient values were not used to pick them. X1 therefore matches L on these five targets. That is a description of these responses, not a general claim about annotation-only editing.

Deltas are Brier(reference) − Brier(Grok) on the pseudo-target, source-intercept scoring. Positive means Grok has the lower Brier. All of them are non-confirmatory.

| Drug | Lineage | Arm | vs identity | vs E3 | vs R1 | vs oracle | Accepted | Rejected | κ used |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| RIF | L2 | L and X1 | 0.0005280809329805888 | −0.0004203634102836751 | −8.056885571000594e-05 | −0.000760881447490841 | 7 | 0 | 0.1295109742086608 |
| RIF | L3 | L and X1 | 1.833364690623923e-05 | −0.0005674798065412115 | 0.0004906135242212922 | −0.0009610565248063946 | 7 | 1 (κ) | 0.002979883880288417 |
| INH | L1 | L and X1 | −3.962311482336167e-06 | −3.962311482336167e-06 | −0.0039519205527147674 | −0.006682176315674734 | 6 | 0 | 0.0035358438693617973 |
| INH | L2 | L and X1 | 0.000125694919707299 | 0.000125694919707299 | 0.00033406996461366606 | −0.0002737466665549415 | 8 | 0 | 0.03411066616745577 |
| INH | L3 | L and X1 | −3.195758669948673e-05 | −3.195758669948673e-05 | 0.0012742042904271625 | −0.00024060825173231187 | 7 | 0 | 0.006954079050450429 |

Identity Brier for RIF L2 is 0.03330923938352329, the same value as in `veto.json`. On INH, E3's Brier equals the identity Brier on these three pseudo-targets, which is why the two deltas match. The selected INH E3 point does not move the coefficients here.

Audit. Accepted changes are `group45_or_silent` except INH L2, where two accepted blocks are classed `group3_unlisted_or_pooled` (pooled promoter, scale 0.5, which that row allows). No protected coefficient was changed. No Group 3 or unlisted block was set to 0. One proposal, RIF L3 block B0029 at scale 0.5, was rejected for `budget_kappa` and was not rewritten. The oracle's Brier is lower than Grok's on every one of these five targets. Equivalence is not a benefit, and a lower Brier than identity on a dev pseudo-target is not evidence that the editor works.

## 6. S5 and S4

S5, planted, same JSON. One neutral proxy (B2, grade 4, synonymous) was attenuated. The genuine unlisted missense (B3) was not. The protected block was not. `selectivity` returns recall 1, false-flag rate 0, precision 1, selectivity 1, for both L and X1. That is one planted block, not a rate estimated from many. The Brier difference versus identity on the held-in synthetic target is 0. The proxy coefficient in the source fit was 0, so scaling it does not move the score.

S4 was not run. The protocol's validity condition is a model cut-off before 30 Oct 2026. The Grok cut-off is UNVERIFIED, so that condition cannot be met. The 2nd-edition catalogue file was not fetched.

## 7. Study B dev veto

AP-11 was committed, and `freeze1-rc2` was tagged, before any Study B Brier was written. Two earlier executions raised `KeyError: 'grade_points'` and `FileNotFoundError` for the missing fold_L2 count file. Neither wrote `outputs/stage4/studyB_veto.json`.

The file from the run after A21 is `outputs/stage4/studyB_veto.json`, SHA-256 `e80723ff949b8ae8c2c0153e62cdadb28987635bbe56640ed5f6e60024e7f946`. `sealed_files_opened` is false. `lk_ran` is false. The string stored from `git rev-parse freeze1-rc2` is the annotated tag object `c11657184005da2c7c1296335037383b8f6e1b9f`. The tagged commit is `17786c830f8418146d793ee6fe4d49845fbc0a84`. The manifest field `tag_commit` is still null. The tag was not moved.

The probe is one draw, and the seed count follows that probe only. RIF: 0.5202904030000006 process-seconds, 6 targets, projected 0.08671506716666676 CPU-hours at 50 seeds and both support sizes, `seeds_used` 50. INH: 1.5460612879996916 process-seconds, 9 targets, projected 0.3865153219999229 CPU-hours, `seeds_used` 50. Both projections are under the 24 CPU-hour cap, so the pre-declared fallback to the first 10 seeds was not used. Later draws took longer than the probe. The seed count was not changed after that.

Every logged draw is valid. There are 1500 draw-log rows, 50 per pseudo-target per support size. `protected_unchanged` is true on every serialised target. That flag is the oracle replay compared with the source coefficients on the protected columns. No draw recorded an error. Four draws needed a second attempt. None were dropped.

AP-11 uses the n=50 means. The median is over eligible pseudo-targets in folds L2, L3, and L4. δ = 0.005. H_oracle is the query Brier of P_50(B0) minus the query Brier of P_50(oracle). Positive means the oracle has the lower Brier.

| Drug | Pseudo-targets | Median H_oracle | Outcome | Hypothesis tested | Label |
|---|---:|---:|---|---|---|
| RIF | 6 | 0.0008958454699072931 | insufficient_headroom | false | H2-d: insufficient headroom |
| INH | 9 | 0.002645683528951527 | insufficient_headroom | false | H2-d: insufficient headroom |

Neither drug survives AP-11. No sealed Study B run is required for either drug. Family B has no hypothesis left for Holm on this dev veto.

The n=50 per-pseudo-target means that enter the median:

| Drug | Fold | Lineage | Mean H_oracle | Draws |
|---|---|---|---:|---:|
| RIF | L4 | L2 | 0.0009052543793399564 | 50 |
| RIF | L4 | L3 | 0.0008864365604746299 | 50 |
| RIF | L2 | L3 | 0.00016074965092798793 | 50 |
| RIF | L2 | L4 | 0.0012823784749713357 | 50 |
| RIF | L3 | L2 | 0.00021543621612725924 | 50 |
| RIF | L3 | L4 | 0.0012184426612636282 | 50 |
| INH | L4 | L1 | 0.006556253334903808 | 50 |
| INH | L4 | L2 | 0.0005164272608645152 | 50 |
| INH | L4 | L3 | 0.0002075713266167345 | 50 |
| INH | L2 | L1 | 0.0031647418357261354 | 50 |
| INH | L2 | L3 | 0.0004066901519118489 | 50 |
| INH | L2 | L4 | 0.002645683528951527 | 50 |
| INH | L3 | L1 | 0.0036242896359539515 | 50 |
| INH | L3 | L2 | 0.00048278655161208855 | 50 |
| INH | L3 | L4 | 0.004203489006759728 | 50 |

One of the nine INH means, fold_L4 L1, is 0.006556253334903808, which is above 0.005. The veto uses the median. That point is non-confirmatory.

λ is one value per fold and drug, the grid point with the lowest mean F2 query Brier on the same draws that are scored. That choice is optimistic for F2. F3 and F4 use that λ. The n=50 and n=20 choices are separate.

| Drug | Fold | λ at n=50 | λ at n=20 |
|---|---|---:|---:|
| RIF | L4 | 100.0 | 10.0 |
| RIF | L2 | 100.0 | 100.0 |
| RIF | L3 | 100.0 | 100.0 |
| INH | L4 | 1.0 | 1.0 |
| INH | L2 | 100.0 | 100.0 |
| INH | L3 | 10.0 | 10.0 |

Across-draw SD of Δ for F1, F2, and F4. The script pools every eligible pseudo-target in the fold and then takes the sample SD with divisor n−1. It does not store a separate SD per pseudo-target. Δ is the query Brier of P_50(B0) minus the query Brier of the arm. Positive means the arm has the lower Brier. F3 is scored inside each draw and is not in these stored summaries.

| Drug | Fold | Size | Arm | Draws | Mean Δ | SD |
|---|---|---|---|---:|---:|---:|
| RIF | L4 | n50 | f1 | 100 | -0.001572031089687611 | 0.005062149544011495 |
| RIF | L4 | n50 | f2 | 100 | 3.1310777949164135e-06 | 3.1642884848407015e-05 |
| RIF | L4 | n50 | f4 | 100 | 3.1310777905187506e-06 | 3.164288485304472e-05 |
| RIF | L4 | n20 | f1 | 100 | -0.0031869367422342402 | 0.006745345623367654 |
| RIF | L4 | n20 | f2 | 100 | 1.4888411387279157e-05 | 0.00011405863131931594 |
| RIF | L4 | n20 | f4 | 100 | 1.4888411499935847e-05 | 0.00011405863120889467 |
| RIF | L2 | n50 | f1 | 100 | -0.0017303918168246146 | 0.00568431035456518 |
| RIF | L2 | n50 | f2 | 100 | -0.00010650582622107621 | 0.00012155854703929851 |
| RIF | L2 | n50 | f4 | 100 | -0.00010650582622107615 | 0.00012155854703929847 |
| RIF | L2 | n20 | f1 | 100 | -0.005404314983489418 | 0.011198325916253395 |
| RIF | L2 | n20 | f2 | 100 | -4.9431782062282144e-05 | 5.4125797743938265e-05 |
| RIF | L2 | n20 | f4 | 100 | -4.9431782062282144e-05 | 5.4125797743938265e-05 |
| RIF | L3 | n50 | f1 | 100 | -0.0015211556407091762 | 0.0039387938907760045 |
| RIF | L3 | n50 | f2 | 100 | -6.319256864254101e-05 | 6.586703149995738e-05 |
| RIF | L3 | n50 | f4 | 100 | -6.319256864254101e-05 | 6.586703149995738e-05 |
| RIF | L3 | n20 | f1 | 100 | -0.003308229931846171 | 0.006492009959718182 |
| RIF | L3 | n20 | f2 | 100 | -2.2388492554556403e-05 | 2.4307138216548476e-05 |
| RIF | L3 | n20 | f4 | 100 | -2.2388492554556403e-05 | 2.4307138216548476e-05 |
| INH | L4 | n50 | f1 | 150 | -0.0013767689418776783 | 0.004554738328100292 |
| INH | L4 | n50 | f2 | 150 | 0.0006574840236994836 | 0.0013911230897232856 |
| INH | L4 | n50 | f4 | 150 | 0.0006574840236994836 | 0.0013911230897232856 |
| INH | L4 | n20 | f1 | 150 | -0.0048422242285180075 | 0.009095923189476877 |
| INH | L4 | n20 | f2 | 150 | 0.00033638503999658387 | 0.0008732371335011 |
| INH | L4 | n20 | f4 | 150 | 0.00033638503999658387 | 0.0008732371335011 |
| INH | L2 | n50 | f1 | 150 | -0.002283927556086763 | 0.00769120222847717 |
| INH | L2 | n50 | f2 | 150 | 7.920582374268376e-05 | 0.0002928001833542636 |
| INH | L2 | n50 | f4 | 150 | 7.920582374268384e-05 | 0.00029280018335426354 |
| INH | L2 | n20 | f1 | 150 | -0.005968866767456937 | 0.010459504501444878 |
| INH | L2 | n20 | f2 | 150 | 3.3394077687239575e-05 | 0.00011605079830643998 |
| INH | L2 | n20 | f4 | 150 | 3.339407768723953e-05 | 0.00011605079830644 |
| INH | L3 | n50 | f1 | 150 | -0.0002863569404595506 | 0.005526508093705418 |
| INH | L3 | n50 | f2 | 150 | 0.0003747256615671393 | 0.0015087866171092613 |
| INH | L3 | n50 | f4 | 150 | 0.0003747256615671393 | 0.0015087866171092613 |
| INH | L3 | n20 | f1 | 150 | -0.004174440926895227 | 0.010478666324802528 |
| INH | L3 | n20 | f2 | 150 | 0.00031552483244728127 | 0.000826693977709359 |
| INH | L3 | n20 | f4 | 150 | 0.00031552483244728127 | 0.000826693977709359 |

Room is not computed. Every fold's `room.status` is `not_computed`, with the note that the low-room sub-rule is not an override of the median comparison. `room_draws` is created inside the support-size loop. The n=20 pass starts that list empty and does not fill it, and `room_for_targets` runs after that pass. `pooled_room_bound` returns `not_computed` on an empty list. The squared-error vectors are not in the JSON, so the bound is not recoverable from the file. The file was not regenerated. A22 records this. AP-11 does not read Room.

F1 is an intercept fit on the support only. It is not P_k. B0 and the edited arms are scored after P_k. The greedy oracle searches with the source intercept and is then rescored under P_k. L_k was not run. The frozen prompt list did not include support-count packs, and adding them after the editor responses would have been a new prompt. The custodian runner still defaults L_k to off. A custodian who runs L_k would be a separate consent item, not a change to AP-9. The dev veto fired for both drugs, so that consent item is not required for a confirmatory Study B run of either drug.

## 8. Study C

`prereg/StudyC_Preregistration_DRAFT.md` is a draft. It is not registered. No Study C estimate was computed. The cell shares it quotes are the Stage 3 fold_L4 figures already in the Study A JSON.

## 9. Tests

`PYTHONPATH=. python3 -m pytest -q` collected 73 tests, failed 0, and exited 0. The per-file collection counts are 24, 8, 3, 4, 3, 2, 1, 3, 3, 1, 4, 1, 9, 2, and 5, which sum to 73. Stage 3 ended at 66 passed. The seven added tests are `tests/test_stage4_grok_freeze.py` (2) and `tests/test_stage4_studyb.py` (5). They cover the support/query split, the L_k count-only pack, protected invariance, the custodian runner's refusal, the seed-count rule, the AP-11 median call, the UNVERIFIED cut-off, and the logger's refusal of a changed prompt.

## 10. What remains for the custodian

Dr. A Robert Singh is still `PROPOSED_PENDING_CONSENT_AND_PUBLIC_KEY`. There is no age1 recipient file.

Deferred, and not done here:

- Commit the recipient and the canary. Re-seal. Publish the ciphertext hashes of that re-seal. Shred `seal.key` and log it.
- Freeze 1 final, then Freeze 2.
- Guide sign-off on the margins (m_se 0.02, m_sp 0.01), on AP-2, AP-3, AP-4, AP-11, and AP-12. Registry choice is null. The primary SNP-mask path is null.
- The outer Study A run: descriptive θ, TOST, and the safety co-primaries, labelled "descriptive; hypothesis not tested". Placeholders for those numbers are in `results_draft.md`.
- A Study B confirmatory run only for a drug whose AP-11 veto does not fire. Both drugs fired. The recorded label is "H2-d: insufficient headroom". Neither drug needs a sealed Study B run.
- Study C confirmatory estimates only if the draft is registered.
- L_k on a sealed support, only with separate custodian consent. AP-9 is unchanged: the custodian does not run an LLM for Study A.

Family A is empty for Holm. Family B Holm runs only over H2 hypotheses that survive AP-11.

## 11. Wording

Insufficient headroom is insufficient headroom for attenuation-only coefficient editing under protection of Group 1 and Group 2 variants, with κ ≤ 0.5 logit. It is not a finding of "no lineage effect". An oracle gap is an opportunity under that constraint, not evidence that an editor helped. Lineage-associated is not causal. Nothing here is a clinical claim.
