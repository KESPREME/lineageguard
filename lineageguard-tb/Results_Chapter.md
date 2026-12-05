# Results and Discussion

**Project:** LineageGuard-AMR — Testing LLM-guided post-hoc coefficient editing for out-of-lineage *M. tuberculosis* drug-resistance prediction

**Students:** Nipun Gupta and Moksh Maheshwari  **Guide:** Dr. A Robert Singh

**Status of every result in this chapter:** development-only (DEV-ONLY) and exploratory. No sealed outer fold has been opened. No result in this chapter is confirmatory, and no result is a clinical claim.

## 1. Status, scope and reading guide

### 1.1 What this chapter reports

This chapter reports the development-stage results of the pre-registered LineageGuard-AMR protocol (draft protocol v2, with amendments A1–A24). It covers five things. Section 4 reports the Study A (H1) headroom veto. Section 5 reports the Study B (H2) headroom veto. Section 6 reports a descriptive, non-confirmatory check of Grok as the frozen LLM editor. Section 7 reports the Stage 5 target-trained ceiling (gate G0) for the exploratory Study C. Section 8 reports how the catalogue-based penalised logistic regression behaves across lineages. Section 9 is a placeholder for Stage 6, which is still running. Section 10 is a short discussion, including limitations.

### 1.2 Status of the evidence

- **Development-only.** Every number comes from source-side data of the development folds fold_L2, fold_L3 and fold_L4. Within each fold, one source lineage at a time is held out as a *pseudo-target*. Fold_L1 source labels were never used; the loader refuses them.
- **No sealed reads.** No sealed file was decrypted. The `unseal` and `read_sealed` functions were not called, and no outer (custodian) evaluation was run. Every output file used here records `sealed_files_opened: false`.
- **Release candidates, not final freezes.** The method tags are `freeze1-rc1` and `freeze1-rc2`, and the Study C null plan is tagged `freeze-studyC-rc1`. Freeze 1 final and Freeze 2 have not been made. Guide sign-off is still pending for the margins (m_Se 0.02, m_Sp 0.01) and for amendments AP-2, AP-3, AP-4, AP-11 and AP-12. The registry choice and the primary SNP-mask path are still unset (`config/open_decisions.yaml`).
- **A recorded deviation.** Amendment A18 records that the development LLM runs and the Study B development pilot were carried out before Freeze 1 final, on the user's instruction of 11 Nov 2026, with the held-out folds kept sealed.
- **Fixed rules.** The primary endpoint, the minimum effect of interest δ, the safety margins and H1/H2 were not changed at any stage. Two possible changes were considered and rejected: switching the primary drug to INH (A9/AP-6) and changing δ (A10/AP-7).

### 1.3 Key terms

| Term | Meaning in this chapter |
|---|---|
| B0 | Unedited elastic-net (penalised) logistic regression fitted on the source lineages. Its features are catalogue-annotated variants. WHO Group 1/2 variants and rule-derived aggregates are protected from editing. |
| Pseudo-target | A source lineage held out inside a development fold, used in place of a sealed lineage. Eligible if it has ≥ 100 resistant 12-SNP blocks (AP-2). |
| δ | Minimum effect of interest on the Brier scale: max(0.005, 0.05 × median unedited pseudo-target Brier). The 0.005 floor binds for both drugs, so δ = 0.005 (`veto.json`, `floor_binds: true`). |
| H_oracle | Greedy oracle gain, Brier(B0) − Brier(best edit). The oracle searches the allowed edit grid using the pseudo-target's own labels. It measures the opportunity under the editing constraint, not what an editor achieves. |
| Headroom veto | The pre-registered rule: if the median H_oracle over eligible pseudo-targets is below δ, the hypothesis is labelled "insufficient headroom" and is not tested (AP-2, AP-4; AP-11 for Study B). |
| E3 (D\*) | The pre-registered grade- and annotation-aware deterministic editor. It is the primary comparator for the LLM. |
| Common action space (AP-3) | Group 4/5 and silent blocks may use multipliers {1, 0.75, 0.5, 0}. Group 3, unlisted and pooled non-silent blocks may use {1, 0.75, 0.5} and may never be set to 0. Protected blocks are fixed at 1. |
| Ceiling (G0) | An elastic-net logistic model of the same family and feature space, trained on the pseudo-target itself by 5-fold 12-SNP-cluster cross-fitting. Gain = Brier(B0) − Brier(ceiling). |

A positive Brier difference always means the second-named model has the lower (better) Brier score.

## 2. Provenance of the numbers

### 2.1 Source files

Every number in Sections 3–8 was copied from, or computed directly from, the files below. They were read from repository `nipun-gupta/tmp-7983f18cbb93bd4d`, branch `main`, through the read-only Cursor Origin connector. Where this chapter computes a value that is not stored in a file (a median, a percentage, or a rounded figure), it says so. Values are rounded to six decimal places; full precision is in the files.

| File | SHA-256 (of the decoded file, checked for this chapter) | Content used |
|---|---|---|
| `outputs/stage3/veto.json` | `728e5e47…67c3c` | Study A veto, per-pseudo-target H_oracle, Room bootstrap |
| `outputs/stage4/studyA_descriptive.json` | `e0d2c668…80e3a16` | Murphy decomposition, C1 arm, cell shares, greedy path |
| `outputs/stage4/beam_b20.json` | `8c18f5e1…fadd1dc` | Beam-oracle sensitivity |
| `outputs/stage4/studyB_veto.json` | `e80723ff…024e7f946` | Study B veto, per-pseudo-target means, arm summaries |
| `outputs/stage4/llm_descriptive.json` | `b2ff85e4…5bc30c4` | Grok editor descriptive check, S5, S4 status |
| `outputs/stage4/prompt_manifest.json` | `18262b5c…dd70089` | Frozen prompt hashes |
| `outputs/stage4/chunk_tokens.json` | `20830e83…a16e7bf59` | Token counts for the dropped local tokenizer |
| `outputs/stage5/ceiling.json` | `de681861…c3dcfe4` | G0 ceiling, reliability, slope, CITL, addressable share |
| `STAGE3_REPORT.md`, `STAGE4_REPORT.md`, `STAGE5_REPORT.md`, `results_draft.md`, `AMENDMENTS.md`, `config/open_decisions.yaml`, `prereg/StudyC_Preregistration_DRAFT.md` | — | Context, definitions, amendment log |

Each JSON hash above matches the hash recorded in the stage reports. `studyB_veto.json` (346,759 bytes) exceeds the connector's per-read limit. It was read in line ranges and reassembled, and the reassembled file reproduces the recorded SHA-256 exactly. The tag `freeze-studyC-rc1` resolves to commit `25436708` ("Record the Study C ceiling gate. Both drugs fail G0.").

### 2.2 Tools and agents used (disclosure)

- **Who wrote and ran the code.** The analysis code was written and run by an AI coding agent working in the project repository. Commits are authored "Cursor Agent" and co-authored by the student account.
- **The LLM editor.** The editor evaluated in Section 6 is a Grok session, as recorded under AP-12 (amendment A19). The snapshot identifier and identity strings are recorded in `config/open_decisions.yaml`. No weight revision or weight-file hash is available.
- **The review panels.** The Stage 3 and Stage 4 gap panels, which motivated some later design choices, were each written by a single AI assistant playing several reviewer roles. They are not independent reviews.
- **This chapter.** It was drafted with AI assistance from the files listed in Section 2.1. No new model was fitted and no label was read in drafting it.
- **Test suite.** The repository's test suite collected 86 tests at the end of Stage 5, with 0 failures (`STAGE5_REPORT.md` §5).

## 3. Data and development folds

### 3.1 Cohort

The cohort is drawn from the CRyPTIC dataset as specified in the protocol (§4). After subject de-duplication, the Stage 1 summary records the following (copied in amendment A1; development-side count, not a sealed-lineage result):

| Drug | Isolates after de-duplication | Resistant, L1 | Resistant, L2 | Resistant, L3 | Resistant, L4 |
|---|---:|---:|---:|---:|---:|
| RIF | 11,203 | 119 | 1,847 | 370 | 1,939 |
| INH | 11,517 | 163 | 2,289 | 405 | 2,635 |

Thirty-six cohort accessions are missing from the 12-SNP block table. They are excluded from the eligibility counts (`STAGE3_REPORT.md`).

### 3.2 Eligible pseudo-targets

| Drug | Eligible pseudo-targets (folds L2–L4) | Note |
|---|---:|---|
| RIF | 6 | RIF L1 has 87 resistant 12-SNP blocks, below the ≥ 100 rule, so it is never an eligible RIF pseudo-target. RIF evidence therefore covers L2, L3 and L4 only. |
| INH | 9 | INH L1 (131 resistant 12-SNP blocks) is eligible as a pseudo-target. L1 is never a confirmatory outer target (protocol §5.1). |

Pseudo-target sizes (isolates) are 843 (L3), 4,069 (L2) and 5,729 (L4) for RIF, and 572 (L1), 868 (L3), 4,103 (L2) and 5,974 (L4) for INH (`ceiling.json`).

### 3.3 Mapping and coordinate audit (summary)

- **Codon-verified matches.** 43 protein-level catalogue rows that previously matched on amino-acid name alone are now codon-verified (AP-1).
- **Group 1/2 rows.** All seven Group 1/2 rpoB rows matched on grade and class. No Group 1/2 row was both unmapped and observed.
- **Grade collisions.** Five grade collisions were split. Where the allele was unresolved, the more severe grade was kept.
- **Coordinates.** Across rpoB, fabG1 and katG, 131,610 SNV rows showed 0 coordinate mismatches.
- **FASTA cross-check.** 994 of 1,000 sampled FASTA pairs agreed. The six disagreements lie outside the study-drug genes and were not patched.
- **Block table provenance.** The local Marin block file could not be compared with a journal copy, so whether it matches the published file is unknown (`STAGE3_REPORT.md`).

## 4. Study A (H1, zero target labels): the headroom veto fired

### 4.1 Pre-registered consequence

AP-4 was written and committed before any cross-fold headroom number existed (A7). It states:

> If the pre-registered veto fires, Family A is labelled "insufficient headroom" and is not tested. θ, the TOST interval, and the safety co-primaries are still computed and reported as descriptive results. Study B (H2) becomes the lead confirmatory family, under its own pre-registered veto.

### 4.2 Outcome

**Table 4.1. Study A veto, common action space (`veto.json`).**

| Drug | Eligible pseudo-targets | Median H_oracle | δ | Outcome | Hypothesis tested |
|---|---:|---:|---:|---|---|
| RIF | 6 | 0.001134 | 0.005 | insufficient headroom | no |
| INH | 9 | 0.002474 | 0.005 | insufficient headroom | no |

The full-precision medians are 0.0011341762760920318 (RIF) and 0.002473586841962201 (INH). Both lie below δ = 0.005. **H1-RIF and H1-INH are therefore labelled "insufficient headroom; hypothesis not tested."** Family A is empty for Holm correction.

The descriptive outer-fold quantities that AP-4 still requires (θ, the TOST interval and the safety co-primaries) have **not** been computed. They depend on the deferred custodian run and are marked "pending custodian run" in `results_draft.md`.

**Table 4.2. Per-pseudo-target headroom, common action space.** H_oracle (greedy) is the maximum over B ∈ {5, 10, 20} and κ ∈ {0.1, 0.25, 0.5} (`veto.json`). The beam column is a width-50 beam at κ = 0.5 and B ≤ 20 (`beam_b20.json`). H_E3 is Brier(B0) − Brier(E3) (`studyA_descriptive.json`).

| Drug | Source fold | Pseudo-target | n | Resistant 12-SNP blocks | B0 Brier | H_oracle (greedy) | H_oracle (beam-50) | H_E3 | H_oracle ≥ δ? |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| RIF | fold_L2 | L3 | 843 | 310 | 0.036744 | 0.000211 | 0.000211 | −0.000200 | no |
| RIF | fold_L2 | L4 | 5,729 | 864 | 0.039496 | 0.001503 | 0.001503 | 0.001026 | no |
| RIF | fold_L3 | L2 | 4,069 | 850 | 0.030176 | 0.000113 | 0.000113 | −0.000045 | no |
| RIF | fold_L3 | L4 | 5,729 | 864 | 0.036283 | 0.001382 | 0.001382 | 0.001341 | no |
| RIF | fold_L4 | L2 | 4,069 | 850 | 0.033309 | 0.001289 | 0.001301 | 0.000948 | no |
| RIF | fold_L4 | L3 | 843 | 310 | 0.040078 | 0.000979 | 0.000979 | 0.000586 | no |
| INH | fold_L2 | L1 | 572 | 131 | 0.050257 | 0.003294 | 0.003294 | −0.000014 | no |
| INH | fold_L2 | L3 | 868 | 349 | 0.037453 | 0.000424 | 0.000424 | −0.000172 | no |
| INH | fold_L2 | L4 | 5,974 | 1,196 | 0.036230 | 0.002474 | 0.002474 | 0.000717 | no |
| INH | fold_L3 | L1 | 572 | 131 | 0.045721 | 0.003714 | 0.003714 | 0.000017 | no |
| INH | fold_L3 | L2 | 4,103 | 1,049 | 0.028296 | 0.000464 | 0.000464 | −0.000135 | no |
| INH | fold_L3 | L4 | 5,974 | 1,196 | 0.035723 | 0.003834 | 0.003834 | 0.000578 | no |
| INH | fold_L4 | L1 | 572 | 131 | 0.053511 | 0.006678 | 0.006678 | 0.000000 | yes (non-confirmatory) |
| INH | fold_L4 | L2 | 4,103 | 1,049 | 0.029773 | 0.000399 | 0.000399 | 0.000000 | no |
| INH | fold_L4 | L3 | 868 | 349 | 0.034401 | 0.000209 | 0.000209 | 0.000000 | no |

### 4.3 Sensitivity and robustness of the veto call

- **Stage 2 action space.** The earlier Group 4/5-only space gives the same call. Its medians are 0.001052 (RIF) and 0.000530 (INH) (`veto.json`).
- **Beam oracle.** A17 committed before the run that the beam could not change AP-4. The width-50 beam gives medians of 0.001140 (RIF) and 0.002474 (INH). Only three of the fifteen rows moved, and by at most 0.000012 (RIF fold_L4, L2). The greedy oracle is therefore not visibly understating the in-grid headroom on these targets.
- **Room.** Room is H_oracle − H_E3, pooled and summarised by the 5th percentile of 2,000 block-bootstrap draws. It is 0.000267 (lower bound 0.000176) for RIF and 0.001812 (lower bound 0.001209) for INH. Both lower bounds are above 0, so the "low expected LLM room" sub-rule does not apply. That sub-rule cannot override AP-4, and the hypothesis remains untested.
- **The one INH pseudo-target above δ.** INH fold_L4 pseudo-target L1 has H_oracle 0.006678, above δ. The veto uses the median, and L1 is not a confirmatory outer target. This point is reported as non-confirmatory and was not used to change any rule (A9). On its greedy path, the fraction of the gain coming from negative-β steps is 0.024. The gain therefore does not come mainly from attenuating negative coefficients.
- **E3 on INH.** For INH, the deterministic editor's gains were small or negative: median H_E3 0.000000, range −0.000172 to 0.000717. On fold_L4 the selected INH E3 point was the identity edit.

### 4.4 Interpretation

The result means **insufficient headroom for attenuation-only coefficient editing, with Group 1 and Group 2 variants protected and κ ≤ 0.5 logit**. It is not a finding of "no lineage effect". An oracle gap is an opportunity under that constraint, not evidence that any editor helps.

## 5. Study B (H2, few target labels): the headroom veto fired

### 5.1 Outcome

AP-11 defined the Study B veto quantity. It was committed, and `freeze1-rc2` was tagged, before any Study B number was written. Two earlier executions failed on bugs (A20, A21) and wrote no Study B output.

**Table 5.1. Study B veto at n = 50 support isolates (`studyB_veto.json`).**

| Drug | Pseudo-targets | Median of per-target mean H_oracle | δ | Outcome | Label |
|---|---:|---:|---:|---|---|
| RIF | 6 | 0.000896 | 0.005 | insufficient headroom | H2-d: insufficient headroom |
| INH | 9 | 0.002646 | 0.005 | insufficient headroom | H2-d: insufficient headroom |

The full-precision medians are 0.0008958454699072931 (RIF) and 0.002645683528951527 (INH). Neither drug survives AP-11, so no sealed Study B run is required and Family B has no hypothesis left for Holm correction. Run details:

- The seed-count probe projected 0.087 CPU-hours for RIF and 0.387 CPU-hours for INH, under the 24-hour cap, so all 50 pre-registered seeds were used.
- There are 1,500 draw-log rows. None recorded an error and none were dropped.
- `protected_unchanged` is true on every serialised target.

**Table 5.2. Per-pseudo-target mean H_oracle over 50 support draws.** n = 50 is the veto quantity; n = 20 is descriptive.

| Drug | Source fold | Pseudo-target | n (pseudo-target) | λ (n = 50) | Mean H_oracle, n = 50 (50 draws) | Mean H_oracle, n = 20 (descriptive) |
|---|---|---|---:|---:|---:|---:|
| RIF | fold_L2 | L3 | 843 | 100.0 | 0.000161 | 0.000194 |
| RIF | fold_L2 | L4 | 5,729 | 100.0 | 0.001282 | 0.001406 |
| RIF | fold_L3 | L2 | 4,069 | 100.0 | 0.000215 | 0.000208 |
| RIF | fold_L3 | L4 | 5,729 | 100.0 | 0.001218 | 0.001309 |
| RIF | fold_L4 | L2 | 4,069 | 100.0 | 0.000905 | 0.000907 |
| RIF | fold_L4 | L3 | 843 | 100.0 | 0.000886 | 0.000945 |
| INH | fold_L2 | L1 | 572 | 100.0 | 0.003165 | 0.003235 |
| INH | fold_L2 | L3 | 868 | 100.0 | 0.000407 | 0.000416 |
| INH | fold_L2 | L4 | 5,974 | 100.0 | 0.002646 | 0.002576 |
| INH | fold_L3 | L1 | 572 | 10.0 | 0.003624 | 0.003641 |
| INH | fold_L3 | L2 | 4,103 | 10.0 | 0.000483 | 0.000453 |
| INH | fold_L3 | L4 | 5,974 | 10.0 | 0.004203 | 0.004022 |
| INH | fold_L4 | L1 | 572 | 1.0 | 0.006556 | 0.006590 |
| INH | fold_L4 | L2 | 4,103 | 1.0 | 0.000516 | 0.000478 |
| INH | fold_L4 | L3 | 868 | 1.0 | 0.000208 | 0.000209 |

One INH mean, fold_L4 pseudo-target L1 (0.006556), exceeds δ. As in Study A, it is non-confirmatory and does not change the median call.

### 5.2 Label-update arms (descriptive)

**Table 5.3. Mean Δ = Brier(P_50(B0)) − Brier(arm) on the query sets, n = 50.** Pseudo-targets are pooled within each fold, and the SD uses divisor n − 1 (`studyB_veto.json`). F1 is an intercept fit on the support; F2 is a ridge warm-start update; F4 (B\*) is E3 edits followed by an F2-style update.

| Drug | Source fold | Pooled draws | F1 mean Δ (SD) | F2 mean Δ (SD) | F4 = B* mean Δ (SD) |
|---|---|---:|---:|---:|---:|
| RIF | fold_L2 | 100 | −0.001730 (0.005684) | −0.000107 (0.000122) | −0.000107 (0.000122) |
| RIF | fold_L3 | 100 | −0.001521 (0.003939) | −0.000063 (0.000066) | −0.000063 (0.000066) |
| RIF | fold_L4 | 100 | −0.001572 (0.005062) | 0.000003 (0.000032) | 0.000003 (0.000032) |
| INH | fold_L2 | 150 | −0.002284 (0.007691) | 0.000079 (0.000293) | 0.000079 (0.000293) |
| INH | fold_L3 | 150 | −0.000286 (0.005527) | 0.000375 (0.001509) | 0.000375 (0.001509) |
| INH | fold_L4 | 150 | −0.001377 (0.004555) | 0.000657 (0.001391) | 0.000657 (0.001391) |

The arms show three things:

- Intercept-only recalibration on 50 labels (F1) increased the Brier score on average in every fold.
- The ridge update (F2) changed the Brier score by less than 0.001 on average.
- F4 is numerically indistinguishable from F2, so adding E3 edits contributed nothing beyond the label update on these draws.

These numbers are also optimistic for F2 and F4. λ was chosen on the same draws that were scored (`STAGE4_REPORT.md` §7).

Two parts of Study B were not run:

- **Room.** Room was not computed for Study B. A loop-scoping defect left the list empty (A22). The file was not regenerated, and AP-11 does not read Room.
- **L_k.** The LLM editor given support-set counts (L_k) was not run.

## 6. Grok as the frozen editor (AP-12): descriptive check, non-confirmatory

### 6.1 Set-up

AP-12 (A19) made Grok the only LLM editor and dropped the earlier pinned open-weights model (AP-8). It was written before any editor response. The set-up was as follows:

- **Prompts.** The prompts were frozen and hashed before the first call (`prompt_manifest.json`).
- **Budget.** B = 10 and κ = 0.25 (the pre-specified common pair).
- **Calls.** One whole pack per eligible fold_L4 pseudo-target, for arm L (weights-aware) and arm X1 (annotation-only), plus two planted S5 packs. Run 0 is the score, and no schema repair was used.
- **Scope.** The check is restricted to the five fold_L4 pseudo-targets: RIF L2, RIF L3, INH L1, INH L2 and INH L3. Under the U3 conditions, fold_L4 is the only source on which an LLM may be used.

### 6.2 Results

**Table 6.1. Brier scores on the fold_L4 dev pseudo-targets (`llm_descriptive.json`).** The oracle is the greedy oracle over the full grid (B up to 20, κ up to 0.5), so it is not budget-matched to the Grok call (B = 10, κ = 0.25).

| Drug | Pseudo-target | Identity (B0) | E3 (selected deterministic editor) | R1 (matched-budget random) | Grok edit (arms L and X1) | Greedy oracle (best in grid) | Brier(identity) − Brier(Grok) | Brier(E3) − Brier(Grok) | Edits accepted / rejected |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| RIF | L2 | 0.033309 | 0.032361 | 0.032701 | 0.032781 | 0.032020 | 0.000528 | −0.000420 | 7 / 0 |
| RIF | L3 | 0.040078 | 0.039492 | 0.040550 | 0.040059 | 0.039098 | 0.000018 | −0.000567 | 7 / 1 |
| INH | L1 | 0.053511 | 0.053511 | 0.049563 | 0.053515 | 0.046833 | −0.000004 | −0.000004 | 6 / 0 |
| INH | L2 | 0.029773 | 0.029773 | 0.029981 | 0.029647 | 0.029374 | 0.000126 | 0.000126 | 8 / 0 |
| INH | L3 | 0.034401 | 0.034401 | 0.035707 | 0.034433 | 0.034192 | −0.000032 | −0.000032 | 7 / 0 |

What the table shows:

- **Against identity.** Grok's Brier was lower on three targets and higher on two. Every difference was below 0.001, and the largest was 0.000528 on RIF L2. Each was at most about a tenth of δ.
- **Against E3.** E3 had a lower Brier than Grok on both RIF targets, by 0.000420 and 0.000567. On INH, the selected E3 point did not move the coefficients, so the E3 and identity comparisons coincide.
- **Against R1.** Matched-budget random edits (R1) had a lower Brier than Grok on RIF L2 and on INH L1.
- **Against the oracle.** The oracle had a lower Brier than Grok on every target.
- **L versus X1.** Arms L and X1 returned identical responses and identical edits on all five targets. There is therefore no evidence on these packs that the editor used the coefficient information it was shown.

These are five development pseudo-targets with no interval estimates. **A lower Brier than identity on a development pseudo-target is not evidence that the editor helps.**

### 6.3 Safety, reproducibility and secondaries

- **Protected rows.** No protected coefficient was changed, and no Group 3 or unlisted block was set to 0. Accepted changes were Group 4/5 or silent blocks, except on INH L2: there, two pooled promoter blocks were attenuated to 0.5, which the action space allows.
- **Rejected proposal.** One proposal (RIF L3, block B0029, scale 0.5) was rejected by the validator for exceeding the κ budget. It was recorded, and the response was not rewritten.
- **Determinism.** The pre-declared repeat of `fold_L4/RIF/L2/L` returned a byte-identical response (SHA-256 `4fd4b388…7d37973`) with equal parsed edits. This shows agreement between two reasoning passes in one setting. It is not a bit-exact sampler rerun, because no temperature or seed is exposed, and another session could differ.
- **S5 (planted-confound recovery).** The neutral proxy (grade 4, synonymous) was attenuated. The genuine unlisted missense block and the protected block were not. Selectivity was 1 for both L and X1. This rests on one planted block and is not an estimated rate. The Brier score did not change, because the proxy's source coefficient was 0.
- **S4 (temporal regrading audit).** S4 was not run. It is valid only if the editor's training cut-off precedes 30 Oct 2026, and Grok's cut-off is UNVERIFIED.

## 7. Stage 5: the target-trained ceiling (G0) failed for both drugs

### 7.1 Gate rule and outcome

The Study C exploration plan was committed and tagged `studyC-explore-plan` (commit `4d814d57`) before any Stage 5 fit (A23). It fixed an ordered gate. G0 asks whether a model trained on the pseudo-target itself, in the same feature space, beats B0 by at least δ on the median. Only if G0 passes may any candidate method (SSX, KEB, HTM, LFR, E8) be run.

**Table 7.1. G0 outcome (`ceiling.json`).**

| Drug | Pseudo-targets | Median ceiling gain | δ | G0 |
|---|---:|---:|---:|---|
| RIF | 6 | 0.000682 | 0.005 | fail |
| INH | 9 | 0.003584 | 0.005 | fail |

The full-precision medians are 0.0006823120147411311 (RIF) and 0.003583794022500579 (INH). G0 failed for both drugs, so **no Study C method was run**: SSX, KEB, HTM, LFR and E8 were not started, and Grok was called 0 times. The draft Study C stays unregistered and estimation-only. The null plan is tagged `freeze-studyC-rc1`, and no `studyC-freeze` tag exists.

**Table 7.2. Per-pseudo-target ceiling gain (`ceiling.json`).** "Gain as % of B0" was computed for this chapter.

| Drug | Source fold | Pseudo-target | n | B0 Brier | Ceiling Brier | Gain (B0 − ceiling) | Gain as % of B0 | Gain ≥ δ? |
|---|---|---|---:|---:|---:|---:|---:|---|
| RIF | fold_L2 | L3 | 843 | 0.036744 | 0.040780 | −0.004035 | −11.0% | no |
| RIF | fold_L2 | L4 | 5,729 | 0.039496 | 0.037482 | 0.002014 | 5.1% | no |
| RIF | fold_L3 | L2 | 4,069 | 0.030176 | 0.030825 | −0.000649 | −2.2% | no |
| RIF | fold_L3 | L4 | 5,729 | 0.036283 | 0.033675 | 0.002608 | 7.2% | no |
| RIF | fold_L4 | L2 | 4,069 | 0.033309 | 0.031193 | 0.002116 | 6.4% | no |
| RIF | fold_L4 | L3 | 843 | 0.040078 | 0.040769 | −0.000692 | −1.7% | no |
| INH | fold_L2 | L1 | 572 | 0.050257 | 0.046632 | 0.003624 | 7.2% | no |
| INH | fold_L2 | L3 | 868 | 0.037453 | 0.033869 | 0.003584 | 9.6% | no |
| INH | fold_L2 | L4 | 5,974 | 0.036230 | 0.028887 | 0.007343 | 20.3% | yes |
| INH | fold_L3 | L1 | 572 | 0.045721 | 0.046632 | −0.000912 | −2.0% | no |
| INH | fold_L3 | L2 | 4,103 | 0.028296 | 0.028961 | −0.000665 | −2.3% | no |
| INH | fold_L3 | L4 | 5,974 | 0.035723 | 0.028876 | 0.006847 | 19.2% | yes |
| INH | fold_L4 | L1 | 572 | 0.053511 | 0.047620 | 0.005891 | 11.0% | yes |
| INH | fold_L4 | L2 | 4,103 | 0.029773 | 0.028896 | 0.000877 | 2.9% | no |
| INH | fold_L4 | L3 | 868 | 0.034401 | 0.032816 | 0.001585 | 4.6% | no |

### 7.2 Observations

- **Three INH pseudo-targets individually exceed δ:**
  - fold_L2 L4: 0.007343;
  - fold_L3 L4: 0.006847;
  - fold_L4 L1: 0.005891.

  No confidence interval exists for these gains: a bootstrap of the ceiling was not in the frozen plan, so the interval is UNKNOWN. Fold_L4 L1 is non-confirmatory. None of the three changes the median gate.
- **The ceiling is a reference, not a strict upper bound.** On 5 of 15 rows (3 RIF, 2 INH) the target-trained cross-fit had a *higher* Brier than B0. The ceiling is trained on fewer isolates than B0, and on its own cross-fitted folds.
- **Addressable share.** The median addressable share of resistant isolates without a protected feature is 0.171 for RIF and 1.0 for INH. Even with an addressable column present for INH, the cross-fitted gain did not reach δ on the median.

## 8. Robustness of the catalogue-based model across lineages (descriptive)

This section reports the one positive pattern in the development data, and its limits. It is a **predictive-performance** observation on development pseudo-targets inside an internal benchmark. It is **not** clinical validation, it is not evidence that the model generalises to lineages or settings outside this cohort, and it says nothing causal about any variant.

### 8.1 Little loss relative to a target-trained model

The comparison is between B0, which never sees the pseudo-target's labels, and a model trained on the pseudo-target (Table 7.2):

- **RIF.** The median ceiling gain is 0.000682, about 1.7% of the median B0 Brier (0.0365; percentage computed for this chapter). Three of the six RIF pseudo-targets were predicted *better* by the source-trained B0 than by the target-trained cross-fit.
- **INH.** The median gain is 0.003584, below δ, which is about 7.2% of the median B0 Brier (0.0362). The gap is not uniform. When L4 is the pseudo-target, the target-trained model gains 0.007343 and 0.006847 (about 20.3% and 19.2% of B0). For fold_L4 L1 the gain is 0.005891 (about 11.0%).

For RIF across L2–L4, the source-trained, catalogue-based model therefore performs close to what a target-trained model of the same family achieves. For INH it does so on most pseudo-targets, with a clear exception when L4 is held out. RIF L1 could not be assessed (Section 3.2).

### 8.2 Little recalibration headroom

**Table 8.1. Calibration of B0 on the pseudo-targets.** The first three columns are from `ceiling.json`. The last two are from `studyA_descriptive.json` (10-bin Murphy reliability, and the C1 calibration-only arm); their medians were computed for this chapter.

| Drug | Source fold | Pseudo-target | REL of B0 (G0 run) | Calibration slope of B0 | CITL of B0 | REL of B0 (10-bin, Stage 4) | C1 calibration-only gain (B0 − C1) |
|---|---|---|---:|---:|---:|---:|---:|
| RIF | fold_L2 | L3 | 0.000956 | 1.0278 | −0.008754 | 0.002043 | −0.000002 |
| RIF | fold_L2 | L4 | 0.001860 | 1.0568 | 0.041899 | 0.003563 | 0.000064 |
| RIF | fold_L3 | L2 | 0.000249 | 1.0491 | 0.008586 | 0.000911 | 0.000005 |
| RIF | fold_L3 | L4 | 0.001718 | 0.9918 | 0.038848 | 0.003535 | 0.000096 |
| RIF | fold_L4 | L2 | 0.001739 | 1.1019 | 0.037480 | 0.003727 | 0.000083 |
| RIF | fold_L4 | L3 | 0.001934 | 1.0304 | −0.021521 | 0.008145 | −0.000081 |
| INH | fold_L2 | L1 | 0.001084 | 0.9625 | 0.013526 | 0.008226 | −0.000117 |
| INH | fold_L2 | L3 | 0.001890 | 0.9271 | −0.008305 | 0.004189 | 0.000561 |
| INH | fold_L2 | L4 | 0.004695 | 1.4809 | 0.047158 | 0.006002 | 0.001568 |
| INH | fold_L3 | L1 | 0.002382 | 0.9502 | 0.018990 | 0.005662 | −0.000159 |
| INH | fold_L3 | L2 | 0.001280 | 0.9228 | −0.002288 | 0.002030 | 0.000433 |
| INH | fold_L3 | L4 | 0.003903 | 1.2417 | 0.047352 | 0.005344 | 0.000536 |
| INH | fold_L4 | L1 | 0.001443 | 0.9668 | 0.018918 | 0.009251 | −0.000145 |
| INH | fold_L4 | L2 | 0.002054 | 1.2068 | −0.004097 | 0.003465 | 0.001561 |
| INH | fold_L4 | L3 | 0.000756 | 1.0788 | −0.004147 | 0.002752 | 0.000412 |
| **RIF median** | | | **0.001729** | 1.0398 | 0.023033 | **0.003549** | **0.000034** |
| **INH median** | | | **0.001890** | 0.9668 | 0.013526 | **0.005344** | **0.000433** |

- **Reliability (REL).** REL approximates the Brier reduction available to a perfect monotone recalibration. In the G0 run its median is 0.001729 for RIF and 0.001890 for INH, both well below δ.
- **The 10-bin estimates.** The Stage 4 10-bin estimates are larger: medians of 0.003549 (RIF) and 0.005344 (INH). **The INH 10-bin median slightly exceeds δ.** `STAGE5_REPORT.md` describes it as "only just at δ". Binned reliability on small targets (n = 572 to 868) is expected to be biased upward. The Stage 4 panel records this as gap C4-8, and the size of the bias was not quantified here. The two estimates use different binning and are not interchangeable.
- **Realised recalibration.** The C1 calibration-only arm realised a median Brier gain of 0.000034 (RIF) and 0.000433 (INH). On five of the fifteen pseudo-targets it slightly worsened the Brier score.
- **Slope and CITL.** Calibration slopes of B0 are finite and lie between 0.92 and 1.48 (median 1.04 for RIF and 0.97 for INH). The largest calibration-in-the-large offsets (0.039 to 0.047) occur when L4 is the pseudo-target. RIF fold_L4 L2 is next, at 0.037.

Taken together, these figures indicate that, on these development pseudo-targets, the catalogue-based penalised LR is approximately calibrated across lineages, and that recalibration offers little additional Brier improvement. INH with L4 held out is the main exception, both for calibration-in-the-large and for the ceiling gap.

### 8.3 Where the remaining error sits (copied from the Study C draft)

These figures are B0 cell shares on fold_L4 (`studyA_descriptive.json`, quoted in `prereg/StudyC_Preregistration_DRAFT.md`):

- **RIF, pseudo-target L2.** Susceptible isolates carrying a protected feature (158 isolates) hold 0.663 of the Brier sum.
- **INH, pseudo-target L1.** Resistant isolates without a protected feature (13 isolates) hold 0.387 of the Brier sum.

These are small cells, they are not tests, and they do not establish why the predictions disagree with the phenotype.

## 9. Stage 6: other-drug screen (pending)

> **PLACEHOLDER — no results.** The headroom screen for other drugs (ethambutol, pyrazinamide and the fluoroquinolones) is running as Stage 6. No Stage 6 output has been read for this chapter and no Stage 6 number is reported. This section will be completed from the committed Stage 6 output files once they exist, under the same rules: development-only, the pre-registered veto before any editor, and no sealed reads.

## 10. Discussion

### 10.1 Principal findings

1. **Study A (H1) was not tested.** The pre-registered headroom veto fired for both drugs. The median oracle gain was 0.001134 for RIF and 0.002474 for INH, against δ = 0.005. The label is "insufficient headroom", which is not the same as a negative test of the hypothesis.
2. **Study B (H2) was not tested either.** Its own veto fired, with median oracle gains of 0.000896 (RIF) and 0.002646 (INH). The label is "H2-d: insufficient headroom".
3. **The Grok editor showed no meaningful benefit on the five fold_L4 development targets.** Its differences from identity were very small or negative, E3 beat it on both RIF targets, and arms L and X1 produced identical edits. Its edits respected every protection rule, and the one pre-declared repeat was identical.
4. **Stage 5 G0 failed for both drugs.** Even a target-trained model in the same feature space did not beat B0 by δ on the median (RIF 0.000682, INH 0.003584), so no Study C method was run.
5. **These nulls are reported as nulls.** None of them is presented as a gain.

### 10.2 Positive contribution 1: robustness of the catalogue-based model

The consistent pattern across Sections 4, 7 and 8 is that the source-trained, catalogue-based penalised LR transfers between lineages with little loss on these development pseudo-targets. The gap to a target-trained model is small on the median, the reliability component is small, and calibration-only adjustment recovers almost nothing. This is the main reason the editing hypotheses had too little headroom: little transfer error remained in the parts of the model an editor is allowed to change. The exceptions are INH with L4 held out and INH fold_L4 L1, which are stated in Sections 7 and 8. The finding concerns predictive performance against the binary phenotypic reference within one internal benchmark. It is not clinical validation and does not imply generalisation beyond this cohort.

### 10.3 Positive contribution 2: a gated framework for LLM-guided model editing

The project's second contribution is methodological. It is a pre-registered, ordered set of gates that an LLM editor must pass before any benefit can be claimed:

1. an oracle headroom veto (AP-2/AP-4; AP-11 for Study B), with its consequence fixed before the numbers existed;
2. a target-trained ceiling (G0), which separates "the method is weak" from "the features cannot do it";
3. only then, the editor, compared with a deterministic editor given identical information (E3) and with matched random edits (R1).

The framework adds several safeguards. Protected catalogue rows are enforced by the validator. Group 3 and unlisted variants can never be set to 0, so they are never treated as neutral. The rules forbid suppressing every lineage-associated feature. Prompts are frozen and hashed before any response, and evaluation is sealed and single-shot. Every change is logged with a statement of whether it was informed by the pilot.

In this project the framework prevented a false-positive claim. Without the gates, several development results could have been reported selectively as evidence for LLM editing:

- Grok's lower Brier than identity on three of five targets;
- INH L1's above-δ oracle gain;
- the three INH ceiling gains above δ.

Under the gates, each is placed in context: below the median rule, non-confirmatory, beaten by E3 or R1, or without an interval. The editor's edits were also safe (no protected change, no forbidden zeroing, one budget rejection handled by the validator) and reproducible in the one pre-declared repeat. These are properties of the framework and of this run. They are not evidence that LLM editing improves prediction.

### 10.4 Limitations

1. **The outer lineages are not independent.** Each outer target lineage (L2, L3, L4) has already served as a development pseudo-target in two other folds, on the same isolates. Any later outer run would therefore be a pre-registered re-estimation with a different training set, not independent validation. No outer result is confirmed.
2. **The custodian is not independent.** The age recipient key recorded on 11 Nov 2026 is held by the students' assistant, acting on the guide's instruction as relayed by the student. It is therefore not independent of the analysts. The key has not been used. The folds remain under the original symmetric seal, whose key (`seal.key`) is still on the analysis machine. The separation of the held-out data is procedural, not cryptographic. An independent custodian, a re-seal and the key transition remain outstanding.
3. **WHO and CRyPTIC circularity.** CRyPTIC data contributed to the WHO catalogue grades that define the protected and editable features. Absolute performance of any grade-using model, including B0's robustness in Section 8, is therefore optimistic. The circularity cannot be removed within this cohort.
4. **The editor's training cut-off is unverified.** Grok's training cut-off is UNVERIFIED. CRyPTIC, the WHO catalogues and related papers may be in its training data, so its edits may not come from the pack alone. For the same reason, S4 could not be run.
5. **The editor is not pinned.** The editor is a hosted session with no weight revision, no weight hash, and no exposed temperature or seed. Another session could behave differently.
6. **The oracle is greedy.** Headroom is estimated by a greedy oracle. A width-50 beam moved only three of the fifteen rows, by at most 0.000012, but a beam is still not an exhaustive search.
7. **Internal benchmark only.** There is no external cohort. The project is an internal lineage-transfer benchmark on one dataset, and site and lineage are partly confounded (protocol §4.5).
8. **No clinical validation.** No clinical evaluation was performed. The endpoint is a research ECOFF-based binary phenotype, not clinical resistance.
9. **Possible label noise.** Part of the residual error, especially among RIF-susceptible isolates carrying protected rpoB variants, may reflect reference-standard noise from borderline rpoB mutations rather than model error. This was not tested here and is stated as a possibility only.
10. **Smaller issues.**
    - The Grok check covers five pseudo-targets and has no intervals.
    - In Study B, λ selection is optimistic for F2/F4, and Room was not computed.
    - The three INH ceiling gains above δ have no confidence intervals.
    - A calibration slope was not stored in the Stage 3 pilots.
    - Several amendments still await guide sign-off.

### 10.5 What this chapter does not claim

- It does not claim that any editor, LLM or deterministic, improves lineage transfer.
- It does not claim that there is no lineage effect. "Insufficient headroom" refers only to the constrained edit space.
- It does not claim that any variant causes or does not cause resistance. All statements are about predictive association.
- It does not claim clinical validity or clinical usefulness.
- It does not claim that any outer-fold result is confirmed. No outer fold has been opened.

The project did not tune on test data, did not suppress all lineage-associated features, and did not treat unlisted variants as neutral, and none of these is recommended.

## 11. Summary

All results are development-only and exploratory. The pre-registered headroom veto fired for Study A (median oracle gain RIF 0.001134, INH 0.002474) and for Study B (RIF 0.000896, INH 0.002646), against δ = 0.005, so neither family was tested. Grok, as the frozen editor, made safe and repeatable edits on five fold_L4 development targets, but its Brier differences from identity were negligible, and E3 outperformed it on RIF. The target-trained ceiling did not clear δ on the median (RIF 0.000682, INH 0.003584), so no Study C method was run. The defensible positive findings are two. First, within this internal benchmark, the catalogue-based penalised logistic regression transfers across lineages with little loss and little recalibration headroom; INH with L4 held out is the main exception. Second, the gated, pre-registered framework stopped the project from reporting a false-positive editing result. The Stage 6 other-drug screen is pending.
