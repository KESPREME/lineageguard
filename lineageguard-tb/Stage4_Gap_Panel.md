# LineageGuard-AMR: Stage 4 Gap Panel and the Study C method shortlist

Project: LineageGuard-AMR. Major Project by Nipun Gupta with Moksh Maheshwari. Guide: Dr. A Robert Singh.
Date: 11 Nov 2026 (IST). Status: internal review document. No one was contacted.

## 0. Method note (read first)

- **One agent wrote every reviewer role.** This panel was written by a single agent (Grok Bot). It wrote all five roles: TB microbiology/AMR genomics, ML methods/domain adaptation, statistics/pre-registration integrity, LLM editing/novelty, and devil's-advocate examiner. It also wrote the cross-critique and the convergence. No subagents, no outside reviewers and no other models were used. The roles are a structured way to argue with ourselves. They are not independent opinions.
- **What was read.**
  - Local `/workspace/lineageguard/`: `LineageGuard_Protocol_v2.md` (§5–§7, §12.5), `AMENDMENTS.md`, `STAGE4_BRIEF.md`.
  - From repo `nipun-gupta/tmp-7983f18cbb93bd4d` (`main`, tag `freeze1-rc2`, commit `17786c83`), read through the read-only Cursor Origin connector and decoded into `stage4_repo_copies/`: `STAGE4_REPORT.md`, `results_draft.md`, `AMENDMENTS.md`, `config/open_decisions.yaml`, `prereg/StudyC_Preregistration_DRAFT.md`, `outputs/stage3/veto.json`, `outputs/stage4/studyA_descriptive.json`, `beam_b20.json` and `llm_descriptive.json`.
  - `outputs/stage4/studyB_veto.json` (346 KB) was **not** fetched. Its numbers are quoted from `STAGE4_REPORT.md`.
- **No new model runs.** No new model was run and no labels were touched. The panel arithmetic in §2 is computed only from the committed `studyA_descriptive.json` (SHA-256 in §11). The script output is saved at `/workspace/lineageguard/stage5_panel_arith.txt`.
- **Sources.** Every literature claim is tied to a source opened or found by search in this session (§10). Anything not checked is marked **UNVERIFIED**.
- **Rules followed.** We do not tune on test data. We do not suppress every lineage-associated feature. We do not treat unlisted variants as neutral. We do not use causal wording. We make no clinical claim. The Study A and Study B nulls stay reported as nulls. Study C is a **new, separately pre-registered study**. It is not a rescue of A or B.

## 1. Baseline facts (as committed)

- **Study A (AP-4 veto).** Median H_oracle was 0.001134 for RIF (6 pseudo-targets) and 0.002474 for INH (9), both below δ = 0.005. Outcome: insufficient headroom, not tested. INH L1 in fold_L4 (0.006678) is above δ, but it is a non-confirmatory pseudo-target.
- **Study B veto.** Medians were 0.000896 for RIF and 0.002646 for INH, so the outcome was H2-d for both drugs. Room was not computed in Study B (A22).
- **Grok editor (AP-12, fold_L4; Brier values for Grok / identity / E3 / oracle):**

  | Drug and target | Grok | Identity | E3 | Oracle |
  |---|---|---|---|---|
  | RIF L2 | 0.032781 | 0.033309 | 0.032361 | 0.032020 |
  | RIF L3 | 0.040059 | 0.040078 | 0.039492 | 0.039098 |
  | INH L1 | 0.053515 | 0.053511 | 0.053511 | 0.046833 |
  | INH L2 | 0.029647 | 0.029773 | 0.029773 | 0.029374 |
  | INH L3 | 0.034433 | 0.034401 | 0.034401 | 0.034192 |

  No protected coefficient changed. The repeat run gave an identical hash. S5 passed. S4 was not run because the cut-off is unverified and there is no weight hash.
- **The draft Study C** (`StudyC_Preregistration_DRAFT.md`, "DRAFT — not registered") is estimation-only. It says a different edit space (upweighting, larger κ, protected edits) is future work. This panel is that future-work discussion.

## 2. Where the error lives: panel arithmetic from committed JSON

Cell values are `sum_brier / n` from `editable_stratum_brier_b0`. "REL" is the 10-bin Murphy reliability of B0. δ = max(0.005, 5% × B0) = 0.005 for every row, because the 0.005 floor binds.

| Fold | Drug | Target | n | B0 | REL | R_notprot bound | S_prot bound | Obs. R rate among protected carriers | Uniform-shrink 0.5 gain | C1 gain |
|---|---|---|---|---|---|---|---|---|---|---|
| L2 | RIF | L3 | 843 | 0.03674 | 0.00204 | 0.01232 | 0.01494 | 0.928 | −0.00151 | −0.00000 |
| L2 | RIF | L4 | 5729 | 0.03950 | 0.00356 | 0.01021 | 0.02329 | 0.865 | 0.00090 | 0.00006 |
| L3 | RIF | L2 | 4069 | 0.03018 | 0.00091 | 0.00465 | 0.01896 | 0.919 | −0.00047 | 0.00000 |
| L3 | RIF | L4 | 5729 | 0.03628 | 0.00354 | 0.00541 | 0.02556 | 0.864 | 0.00113 | 0.00010 |
| L4 | RIF | L2 | 4069 | 0.03331 | 0.00373 | 0.00552 | 0.02208 | 0.920 | 0.00067 | 0.00008 |
| L4 | RIF | L3 | 843 | 0.04008 | 0.00814 | 0.01242 | 0.01512 | 0.928 | −0.00035 | −0.00008 |
| L2 | INH | L1 | 572 | 0.05026 | 0.00823 | 0.02102 | 0.01551 | 0.754 | 0.00239 | −0.00012 |
| L2 | INH | L3 | 868 | 0.03745 | 0.00419 | 0.02057 | 0.01119 | 0.936 | −0.00407 | 0.00056 |
| L2 | INH | L4 | 5974 | 0.03623 | 0.00600 | 0.01298 | 0.00695 | 0.958 | 0.00091 | 0.00157 |
| L3 | INH | L1 | 572 | 0.04572 | 0.00566 | 0.02120 | 0.01474 | 0.754 | 0.00211 | −0.00016 |
| L3 | INH | L2 | 4103 | 0.02830 | 0.00203 | 0.01410 | 0.00963 | 0.974 | −0.00268 | 0.00043 |
| L3 | INH | L4 | 5974 | 0.03572 | 0.00534 | 0.01216 | 0.00859 | 0.958 | 0.00293 | 0.00054 |
| L4 | INH | L1 | 572 | 0.05351 | 0.00925 | 0.02070 | 0.01447 | 0.754 | 0.00484 | −0.00014 |
| L4 | INH | L2 | 4103 | 0.02977 | 0.00346 | 0.01372 | 0.00898 | 0.974 | −0.00229 | 0.00156 |
| L4 | INH | L3 | 868 | 0.03440 | 0.00275 | 0.01888 | 0.01074 | 0.936 | −0.00538 | 0.00041 |

**Medians.**

| Drug | REL | R_notprot bound | S_prot bound | Uniform-shrink 0.5 gain | C1 gain |
|---|---|---|---|---|---|
| RIF (6 targets) | 0.00355 | 0.00787 | 0.02052 | 0.00016 | 0.00003 |
| INH (9 targets) | 0.00534 | 0.01888 | 0.01074 | 0.00091 | 0.00043 |

How to read these numbers:

1. **Recalibration cannot carry RIF.**
   - REL is roughly the most a monotone recalibration could recover. For RIF the median is 0.00355, below δ, and only 1 of the 6 targets has REL above δ.
   - The binned in-sample REL is optimistic, so the true cap is lower.
   - For INH the median REL (0.00534) barely touches δ. Any label-free recalibration would also have to *estimate* the target prevalence, so it would realise less than REL.
   - Consequence: a method that only recalibrates cannot reach δ for RIF, and is unlikely to for INH. Real gains must come from **resolution**, meaning better ranking of isolates.
2. **The R_notprot and S_prot bounds are loose ceilings, not forecasts.** They show the gain if every isolate in that cell were predicted perfectly, with no collateral damage. They show that δ is *not ruled out by arithmetic*, but nothing more.
   - **RIF:** most of the error sits in susceptible isolates that carry a protected variant (S_prot).
   - **INH:** much of the error sits in resistant isolates with no protected feature (R_notprot), i.e. missed resistance. For INH this cell alone holds more than δ in every target.
3. **The protected pool is already roughly calibrated "in the large".**
   - Example, fold_L4 RIF L2: the observed resistance rate among protected carriers is 0.920. From the cell Brier values, the mean predicted p is about 0.90. That rough figure ignores Jensen's inequality, so it is a sanity check only.
   - So simply tempering protected predictions would not help. A gain in S_prot needs *variant-level* discrimination, meaning some protected variants have much lower penetrance in the target lineage.
   - The INH L1 protected-carrier R rate is 0.754. That is the one place where a protected-variant penetrance shift is visible, and it is the non-confirmatory lineage.
4. **Global attenuation is the wrong lever.** Uniform shrink 0.5 has a median gain of 0.00016 (RIF) and 0.00091 (INH). It helps INH L1 and INH L4 but hurts INH L2 and L3. C1 is roughly zero. The Study A/B action space (attenuation of non-protected blocks only) cannot reach R_notprot isolates, because their non-protected coefficients would need to go **up**. Many of the coefficients that would have to change are exactly zero after elastic net, so a multiplier cannot move them at all. (The Stage 4 S5 proxy had β = 0 for the same reason.)

## 3. Gap list (current results and design)

| ID | Gap | Severity | Evidence |
|---|---|---|---|
| C4-1 | The action space (attenuation of non-protected blocks, multipliers ≤ 1) cannot move the error cells that matter: S_prot for RIF, and R_notprot for INH, where upweighting or additive moves are needed. | High | §2; protocol §7.1 |
| C4-2 | Recalibration has a structural cap below δ for RIF (median REL 0.00355). | High | §2 |
| C4-3 | No **ceiling diagnostic** exists. We do not know what a target-trained model in the same feature space would achieve, so we cannot tell "the method is weak" apart from "the features cannot do it". | High | absent from repo outputs |
| C4-4 | **Leakage, §12.5.** Each outer-target lineage (L2, L3, L4) has already been a dev pseudo-target in two other folds, on the same isolates. Any Study C method chosen after dev exploration therefore sees a preview of its outer result. The outer evaluation is a pre-registered re-estimate with a different training set, **not** an independent replication. | High | protocol §5.2, §12.5; veto.json rows |
| C4-5 | Grok editor: the training cut-off is unverified and there is no weight hash, so S4 could not run. Memorisation of WHO/CRyPTIC content cannot be excluded. L and X1 produced identical edits, so there is no evidence the editor used the weights it was shown. Grok was worse than E3 on both RIF targets. | Medium–High | STAGE4_REPORT; llm_descriptive.json |
| C4-6 | The LLM was evaluated on 5 pseudo-targets (fold_L4 only, by rule), so n is small. | Medium | protocol U3 |
| C4-7 | Study B: λ was picked on the same draws that were scored (F2 is optimistic), Room was not computed (A22), and F2 ≈ F4. Editing adds nothing over a label update. | Medium | STAGE4_REPORT |
| C4-8 | The calibration slope is not stored. The 10-bin Murphy decomposition on small targets (n = 572 to 868) is biased upward. | Medium | studyA_descriptive.json |
| C4-9 | **Reference-standard noise.** The binary phenotype comes from ECOFF-based MIC binarisation. Borderline rpoB mutations can be missed by MGIT. Part of the S_prot "error" may be label noise, not model error. | High (interpretation) | Van Deun 2013; Rigouts 2013; CRyPTIC 2022 |
| C4-10 | Site–lineage confounding: 70% of L3 RIF-R isolates come from one site, and 57% of L4 RIF-R from another. A "lineage" gain may be a site gain. | Medium | protocol §4.5 |
| C4-11 | A single internal benchmark with no external cohort. WHO catalogue / CRyPTIC overlap creates circularity in the "protected" knowledge. | Medium | CRyPTIC 2022; protocol |
| C4-12 | The custodian is not appointed. `seal.key` is on the analysis machine, and the tag is `freeze1-rc2` (not final). Claims that the data is sealed are therefore procedural, not cryptographic. | Medium | open_decisions.yaml |
| C4-13 | The Tier-2 arms E6/E7/E8 were pre-specified but never run. They are the natural home for several candidates below. | Low–Medium | protocol §6 |
| C4-14 | INH L1 clears δ only on a non-confirmatory target. Choosing a method because of it would be cherry-picking. | Medium | veto.json |
| C4-15 | The metric is dominated by the large susceptible majority. There is no pre-registered secondary for missed resistance among isolates without a protected feature, which is where the INH error sits. | Medium | §2 |

## 4. Reviewer roles (all written by one agent; see §0)

### 4.1 TB microbiology / AMR genomics

- **RIF.** The S_prot cell is the classic "disputed / borderline rpoB" problem. Van Deun et al. (2013) showed that some rpoB mutations give low-level resistance that automated MGIT misses but that matters clinically. Rigouts et al. (2013) reported the same pattern. CRyPTIC binarises MICs at ECOFFs and warns its sample is not suited to measuring prevalence. So a model that predicts "resistant" for these carriers may be *right biologically and wrong against the label*.
  - **I object to any method whose Brier gain comes from pushing Group 1/2 carriers below the call threshold.** Any such method needs a classification-preserving floor.
  - Also add a sensitivity analysis that drops carriers of WHO borderline mutations.
- **INH.** Missed resistance without a protected feature is biologically plausible from rare or uncatalogued katG changes, other ahpC/inhA region changes, and mechanisms outside the loci in the feature set.
  - Upweighting *non-silent, rare, pooled* katG/inhA/ahpC variants in the resistance direction is defensible. It is the opposite of treating unlisted variants as neutral.
  - Upweighting synonymous changes or Group 4/5 "not associated" variants is **not** defensible.
- **Lineage markers.** Some variants inside resistance genes are phylogenetic markers. Billows et al. (2023, *Bioinformatics*) showed that feature weighting and selection reduce lineage dependency in TB resistance models with comparable performance. That is prior art for "lineage-aware weighting". Our novelty must sit elsewhere.
- **Request.** Stage 5 must report the share of R_notprot isolates that carry **at least one** non-protected, non-silent variant in the feature set (the "addressable" share). If that share is small, no feature-reweighting method can recover the INH error, and we should say so.

### 4.2 ML methods / domain adaptation

- **Label shift.** EM prior-shift adaptation (Saerens et al. 2002) and bias-corrected calibration plus EM (Alexandari et al.) are strong, cheap baselines. BBSE (Lipton et al. 2018) is the moment-based alternative. All assume p(x|y) is unchanged across lineages. Lineage-marker variants break that assumption.
  - Even if the assumption held, §2 shows the gain is capped near REL.
  - They belong in Study C as **add-ons and baselines**, not as the main hope.
- **Robust training.** Group DRO (Sagawa et al., ICLR 2020) over lineage × phenotype groups is pre-specified as E8. It targets worst-group loss, not average Brier. For a sparse linear model on 2–3 source lineages, its average-case gain is expected to be small. Keep it as a comparator.
- **The useful lever is resolution in the right cells.** Two families can move it:
  - (i) **expanding the edit space** so non-protected resistance-direction coefficients can go *up*, including additive moves for coefficients that elastic net set to zero;
  - (ii) **re-fitting with informative priors or penalty factors.** xtune (Zeng et al. 2021) does this with meta-features and empirical Bayes; LLM-Lasso (Zhang et al. 2025) with LLM penalty factors guarded by CV; AutoElicit (Capstick et al.) with LLM-elicited Gaussian priors.
  - The second family uses information *across* all coefficients jointly. The first is more interpretable and closer to the project's "LLM editor" identity.
- **Heterogeneity-aware prediction.** A random-effects view treats each variant's effect as varying by lineage with variance τ_v². Averaging over that variation for an unseen lineage pulls predictions toward 0.5 only for carriers of heterogeneous variants. It is principled, but §2.3 suggests limited headroom on RIF. Rank it below the first two.
- **Ceiling gate.** Before any method work, fit a cross-fitted, target-trained model in the **same feature space** on each pseudo-target, using 5-fold isolate-cluster CV inside the pseudo-target, dev only.
  - Its gain over B0 approximately bounds what any source-side reweighting can achieve in these features.
  - If its median gain is below δ for a drug, stop method work for that drug.

### 4.3 Statistics / pre-registration integrity

- **§12.5 binds Study C.** The committed mitigation says pooled pilot results **may only veto**, and tuning stays fold-local.
  - Choosing "the best of five methods" from pooled dev results is more than a veto.
  - **Fix:** pre-register the candidate list *in rank order* and a fixed gate *before* Stage 5 compute. Evaluate the candidates in that order. The **first** one that passes the gate is carried to confirmation. Pooled dev results then act only as pass/fail vetoes, which stays inside §12.5.
  - Hyperparameters inside a method are chosen per fold, using source data only (inner leave-one-source-lineage-out).
- **Disclose C4-4 prominently.** The outer target isolates were already pseudo-target isolates. Call the outer analysis "pre-registered, sealed-label re-estimation within the internal benchmark", not independent validation.
- **Endpoints for Study C:**
  - **Primary:** a one-sided test that Δ = Brier(B0) − Brier(method) > 0, using equal-lineage macro-Brier on outer folds L2–L4, Holm across drugs. This is new and pre-registered, so it is not a moved goalpost: A/B were equivalence/headroom designs and stay null.
  - **Material-gain secondary:** whether the point estimate of Δ ≥ δ = 0.005 and the lower bound > 0. "Real gains" may only be claimed if this holds.
  - **Safety co-primaries:** the protocol's sensitivity/specificity non-inferiority margins.
  - **Pre-registered secondaries:** worst-lineage Brier; Brier and sensitivity on R isolates without a protected feature; calibration slope and CITL; a drop-site sensitivity analysis (S9).
- **Metric choice.** A different *primary* (worst-lineage Brier, or sensitivity in R_notprot) is defensible clinically. But we have already seen the dev cell shares, so promoting it to primary now looks like metric shopping. **Recommendation:** keep macro-Brier as primary, and pre-register those two as key secondaries with their own Holm family.
- **Budget.** A fixed CPU and Grok-call budget. Every dev run is logged, including failures. Report the number of candidates explored (forking-paths disclosure).

### 4.4 LLM editing / novelty

- **Prior art we must cite and stay distinct from (all verified, §10):**
  - LLM-Select (Jeong, Lipton, Ravikumar, TMLR 2025): LLM feature selection from feature names.
  - LLM-Lasso (Zhang et al., arXiv 2502.10648): LLM-derived penalty factors.
  - AutoElicit (Capstick et al., arXiv 2411.17284): LLM-elicited priors for linear models.
  - xtune (Zeng et al., *Bioinformatics* 2021): empirical-Bayes feature-specific penalties.
  - Billows et al. 2023: feature weighting for lineage dependency in TB.
- **Novelty claim we *can* defend** (subject to the UNVERIFIED caveat that no exhaustive search was done). An LLM proposes **sign-safe, catalogue-constrained** changes, including *upweights and additive resistance-direction moves*, to a frozen TB resistance model. The goal is **cross-lineage transfer**. The model is evaluated under leave-one-lineage-out with sealed outer labels and a pre-specified oracle headroom gate.
  - We found no paper in this search doing that combination.
  - Absence from a search is not proof of absence, so mark it "**not found in a limited search**".
- **Controls the LLM arm needs.** These separate knowledge from memorisation and weight-reading:
  - a deterministic comparator using the same annotations (pack-only rules);
  - a masked-name arm (feature identities hidden);
  - a shuffled-annotation arm;
  - the identity editor.
  - Freeze prompts and pack *before* outputs. Iterating on prompts is forbidden.
  - Hash the responses. Three repeat sessions, with agreement reported.
- **Grok's pre-training date is unverified.** That must appear in every LLM result. "The LLM helped" is only claimable if Grok beats the deterministic comparator on dev and outer.

### 4.5 Devil's-advocate examiner

1. "After two nulls you are searching for a positive. Any dev 'win' is a forking-paths artefact." → This is answered only by the ordered gate, the fixed budget, logging every attempt, and outer confirmation. Even then, C4-4 means the outer confirmation is not independent.
2. "δ = 0.005 is 10–17% of B0. A linear model under protection may simply not have that much to give." → §2 agrees for RIF. **I predict RIF fails the ceiling or headroom gate.** The plan must accept that, not work around it.
3. "Your RIF 'error' is partly label noise from borderline mutations. Improving Brier there means agreeing more with an imperfect reference." → Accepted. Hence the classification-preserving floor, the borderline-exclusion sensitivity analysis, and no clinical wording.
4. "Upweighting unlisted variants is the mirror image of treating them as neutral. You will raise false positives." → Specificity non-inferiority is a co-primary. The κ cap applies to the upweights too. Upweights are restricted to non-silent variants in drug-target/activator genes, and never to Group 4/5 variants.
5. "Grok's edits matched X1, so your 'LLM editor' does not read the weights." → Then the novelty must rest on the *knowledge* channel (which variants plausibly confer resistance), tested against the masked and shuffled controls. If Grok does not beat the pack-only comparator, report the deterministic method as the result and the LLM as null.
6. "INH L1 is the only place anything works." → INH L1 stays non-confirmatory. A method is not selected because of it: the gate uses medians over pseudo-targets.

## 5. Cross-critique

- **Statistics → ML.** The ceiling model uses pseudo-target labels. It is a *diagnostic veto*, never a selector of hyperparameters. Agreed.
- **Microbiology → ML.** The heterogeneity-averaging and EM methods can lower p for Group 1 carriers. Without the floor they violate the clinical-safety intent of the protected set. Agreed: the floor is mandatory for any method that can move protected carriers' p.
- **ML → microbiology.** Restricting upweights to "non-silent in target genes" may miss mechanisms outside the loci. Accepted: those are out of the feature space anyway, and the addressable-share diagnostic will quantify them.
- **LLM → statistics.** An ordered gate may carry forward a weaker method if it comes first. Response: the order is fixed by this panel's ranking, written before any compute, and the panel accepts the loss of power for the integrity gain.
- **Devil → all.** Why not simply pre-register the material-gain threshold as the primary? Statistics replies: a superiority primary with a material-gain secondary is standard and honest. The final claim language is tied to the secondary ("material" only if Δ ≥ δ).

## 6. Convergence: ranked Study C shortlist

The ranking is by realistic chance of clearing δ on dev (median over pseudo-targets, per drug), then by safety, then by novelty. **None of the methods below has been run yet.** Every "headroom" statement is a plan, not a result.

### Rank 1: SSX. Sign-safe expanded editing with Grok as the knowledge editor

- **What it is.** Keep the frozen source model and its protected set untouched. Expand the edit space for **non-protected** blocks:
  - multipliers {0, 0.5, 0.75, 1, 1.25, 1.5, 2};
  - **plus an additive resistance-direction move** a ∈ {+0.25, +0.5, +1.0} logit. The additive move is allowed only for non-silent, rare/pooled or Group 3/unlisted variants in the drug's target/activator genes (RIF: rpoB; INH: katG, inhA and its promoter, ahpC region; the exact list is to be frozen from the pack). It is never allowed for Group 4/5 or synonymous variants.
  - Budget: B ≤ 20 blocks. κ ≤ 1.0 on the change in mean source logit contribution (the cap applies to upweights too).
  - No sign flips, no intercept edits. P (the source-only intercept refit) is applied afterwards as before.
  - Grok proposes the edits from frozen prompts with evidence IDs. A deterministic pack-rule editor (E-SSX) is the comparator.
- **Mechanism for gain.** It addresses the cell attenuation cannot reach, **R_notprot**, which holds a median 0.0189 of Brier for INH (§2). Rare, uncatalogued katG/inhA/ahpC non-silent changes are plausible resistance markers. Raising them (or giving zeroed pooled aggregates a positive weight) improves *resolution*, not just calibration.
- **Novelty (against the verified literature).** LLM-Lasso and AutoElicit use LLMs to set penalties or priors *before fitting* for in-distribution accuracy. Billows 2023 weights features to reduce lineage dependency. We found no work where an LLM makes **post-hoc, sign-safe, catalogue-constrained upweight/additive edits** to a frozen AMR model for **unseen-lineage transfer**, with a headroom oracle and sealed outer labels. (Search was limited: claim marked "not found in a limited search".)
- **Dev headroom check (required first).** Run the greedy and beam oracle **in the SSX action space** on all dev pseudo-targets (folds L2–L4, the ≥ 100 rule), using pseudo-target labels as the oracle only.
  - Gate G1: median H_oracle(SSX) ≥ δ for that drug.
  - Also report the addressable share of R_notprot and the false-positive cost on S_notprot.
- **Expected outcome (honest).** INH has a realistic chance of passing G1. RIF probably does not, because its R_notprot median bound is only 0.0079 and that is a loose ceiling.
- **Risks.**
  - Specificity loss.
  - Overfitting to source-site artefacts (C4-10).
  - Grok may add nothing over the pack rules.
  - Additive moves on very rare blocks are noisy.
- **Guardrails.**
  - κ cap and B cap.
  - Upweights only within the eligibility list.
  - Specificity co-primary.
  - The drop-site sensitivity analysis.
  - Masked-name, shuffled-annotation and identity controls.
  - No prompt iteration.
  - Protected coefficients are never edited.

### Rank 2: KEB. Knowledge-anchored empirical-Bayes refit (the E6/E7 family, made transfer-aware)

- **What it is.** Refit the source elastic-net/logistic model with feature-specific penalty factors and prior means. The prior mean for a non-protected non-silent target-gene variant is ≥ 0 (never forced to 0). Protected coefficients are constrained to be ≥ their Study A sign and ≥ a floor that keeps lone carriers above the call threshold.
- **Where the factors come from.** The penalty factors come from (a) pack annotations (deterministic, E6-like) or (b) frozen Grok scores (E7, LLM-Lasso-style). One global strength is chosen by **inner leave-one-source-lineage-out** CV, so the model is rewarded for transferring across lineages, not for fitting a pooled source.
- **Mechanism.** The joint refit can upweight, downweight and redistribute signal between correlated blocks, which multiplicative edits cannot. Leave-one-lineage-out tuning directly targets cross-lineage transfer.
- **Novelty.** Low to moderate. xtune and LLM-Lasso are close prior art. The new parts are lineage-held-out tuning of LLM-derived factors under catalogue sign constraints for TB. Billows 2023 is near prior art for lineage-aware weighting.
- **Dev headroom check.** An oracle over the pre-declared grid (global strength × factor-family), using pseudo-target labels. Gate G1 as for SSX. Plus the ceiling gate.
- **Risks.** It changes the whole model, so the edit-attribution story weakens. Protected magnitudes may shift. There are more degrees of freedom, and so more forking paths.
- **Guardrails.** Protected sign and floor constraints. Grid fixed in advance. Factors frozen before fitting. Report coefficient drift for every protected feature.

### Rank 3: HTM. Heterogeneity-aware predictive marginalisation with Grok-elicited transferability priors

- **What it is.** Each feature gets a between-lineage effect variance τ_v². τ_v² is estimated by empirical Bayes from the 2–3 source lineages and shrunk toward a prior. The prior comes from Grok's frozen rating of how lineage-stable that variant's association is expected to be (or from pack rules, as the comparator). Prediction for an unseen lineage averages σ(η + x·u) over u ~ N(0, diag τ²), computed by quadrature. Group 1/2 carriers keep a **classification-preserving floor**.
- **Mechanism.** It makes predictions less extreme exactly for carriers of lineage-unstable variants. It also covers lineage-marker interactions without having to estimate them for the unseen lineage.
- **Novelty.** Moderate: LLM-elicited *transferability variances* for random-effects marginalisation. We found nothing identical in a limited search, so that claim is UNVERIFIED as to completeness.
- **Headroom.** §2.3 suggests the protected pool is already calibrated in the large, so gains need variant-specific heterogeneity. Its expected chance is lower than ranks 1–2. The oracle runs over a global τ-scale grid.
- **Risks.** Only 2–3 source lineages, so τ is weakly identified. Lowering confident Group 1 predictions conflicts with the clinical-safety intent (§4.1). Hence the floor.

### Rank 4: LFR. Label-free target recalibration (EM prior-shift with bias-corrected calibration)

- **What it is.** Before predicting, estimate the target lineage's resistance prevalence from the unlabelled target features by EM (Saerens 2002; Alexandari et al.). Then adjust the intercept, applied **after** the chosen method. It is pre-declared as an optional add-on, tested as a separate pre-registered composite.
- **Mechanism.** It fixes calibration-in-the-large. **Cap:** REL, which is below δ for RIF (§2). It is a support act, not a lead.
- **Risks.** The label-shift assumption is broken by lineage-marker covariates. Its errors on small targets.
- **Guardrails.** The protected floor. EM convergence and prior-estimate CIs reported.

### Rank 5 (comparator only): E8, lineage Group DRO

Pre-specified in the protocol. Low expected average-Brier gain and low novelty. Run it as a comparator so reviewers see it was tried.

### Not shortlisted

- **Changing the primary metric.** Keep worst-lineage Brier and R_notprot sensitivity as pre-registered key secondaries (§4.3).
- **Suppressing lineage-associated features.** Prohibited.
- **Editing protected coefficients downward.** Unsafe (§4.1).

### Pre-declared order and gate (to be frozen in the Study C pre-registration *before* Stage 5 compute)

Order: SSX → KEB → HTM. LFR is an add-on to the selected method. E8 is a comparator. For each drug separately, carry forward the **first** method passing all four gates:

- **G0 (ceiling).** Median gain of the cross-fitted target-trained model ≥ δ. If G0 fails, stop for that drug and report the null.
- **G1 (headroom).** Median H_oracle in the method's own action space ≥ δ.
- **G2 (realised dev gain).** The method as it would run on an outer fold (fold-local, source-only selection, no pseudo-target labels) has median Δ ≥ δ/2 and Δ > 0 on at least ⅔ of pseudo-targets.
- **G3 (safety on dev).** No worse than the protocol's sensitivity/specificity margins.

Then freeze the method, its code hash and its prompts, register Study C, and tag. Only after that is there one sealed outer run.

## 7. What if no candidate clears δ

Report it plainly:

- **The null.** "Under a pre-registered ordered gate, no source-only method in these feature spaces reached δ for RIF/INH." Give each candidate's G0–G3 values.
- **The structural finding as a contribution.** For RIF, the reliability cap (median REL 0.00355 < δ) together with the dominance of the S_prot cell shows that recalibration and non-protected attenuation cannot reach δ. Most remaining RIF error is in protected-variant carriers whose phenotype disagrees. This is consistent with borderline-mutation reference noise, but it is an *association*, not a demonstrated cause.
- **The strongest secondary gains,** each labelled with its CI and "secondary":
  - Δ > 0 superiority if it holds;
  - R_notprot sensitivity gains for INH;
  - worst-lineage Brier;
  - calibration slope and CITL.
- **INH L1** stays non-confirmatory.
- **Studies A and B** stay nulls. No re-labelling as successes.

## 8. Items to settle before Stage 5

1. Appoint the custodian, or record why not (C4-12).
2. Choose between option A (§12.5 mitigation, as here) and option B (sacrificial lineage). This panel recommends **A plus the ordered gate**, because B would cost one of only three outer lineages.
3. Confirm the eligibility gene lists for additive SSX moves from the frozen pack.
4. Check whether per-isolate MICs exist in the frozen cohort. If they do, an MIC-aware sensitivity analysis of S_prot is possible as descriptive work only. Status: UNKNOWN.

## 9. Write-up wording (safe phrasing)

- **Allowed:**
  - "Pre-registered internal lineage-transfer benchmark."
  - "Predictive association."
  - "Agreement with the binary phenotypic reference."
- **Not allowed:**
  - "Validated."
  - "Clinically useful."
  - "Causes resistance."
  - "Generalises to new lineages" (unless an external cohort is tested).

## 10. Sources (opened or found by search this session)

**Verified (opened, or bibliographic details confirmed by search):**

1. Lipton, Wang, Smola. *Detecting and Correcting for Label Shift with Black Box Predictors.* ICML 2018. arXiv:1802.03916.
2. Alexandari, Kundaje, Shrikumar. *Maximum Likelihood with Bias-Corrected Calibration is Hard-To-Beat at Label Shift Adaptation.* arXiv:1901.06852 (ICML 2020).
3. Saerens, Latinne, Decaestecker. *Adjusting the outputs of a classifier to new a priori probabilities.* Neural Computation 14(1):21–41, 2002. **Secondary-verified:** confirmed through the reference lists of sources 1–2. The paper itself was not opened.
4. Zhang et al. *LLM-Lasso.* arXiv:2502.10648 (v3).
5. Capstick, Krishnan, Barnaghi. *AutoElicit.* arXiv:2411.17284.
6. Jeong, Lipton, Ravikumar. *LLM-Select: Feature Selection with Large Language Models.* TMLR 2025. arXiv:2407.02694.
7. Zeng, Thomas, Lewinger. *Incorporating prior knowledge into regularized regression (xtune).* Bioinformatics 37(4):514–521, 2021. doi:10.1093/bioinformatics/btaa776.
8. Sagawa, Koh, Hashimoto, Liang. *Distributionally Robust Neural Networks for Group Shifts.* ICLR 2020. arXiv:1911.08731.
9. Tibshirani, Barber, Candès, Ramdas. *Conformal Prediction Under Covariate Shift.* arXiv:1904.06019. Background only; not shortlisted.
10. Van Deun et al. *Rifampin drug resistance tests for tuberculosis: challenging the gold standard.* J Clin Microbiol 51(8):2633–2640, 2013. doi:10.1128/JCM.00553-13.
11. Rigouts et al. *Rifampin resistance missed in automated liquid culture system for Mycobacterium tuberculosis isolates with specific rpoB mutations.* J Clin Microbiol 2013. doi:10.1128/JCM.02741-12. Found by search; full text not opened.
12. CRyPTIC Consortium. *A data compendium associating the genomes of 12,289 Mycobacterium tuberculosis isolates with quantitative resistance phenotypes to 13 antibiotics.* PLoS Biol 20(8):e3001721, 2022.
13. Billows, Phelan, Xia, Peng, Clark, Chang. *Feature weighted models to address lineage dependency in drug-resistance prediction from Mycobacterium tuberculosis genome sequences.* Bioinformatics 2023. doi:10.1093/bioinformatics/btad428. PMC10351970 (abstract and results text seen through search).

**UNVERIFIED or not checked:**

- Krueger et al., V-REx (arXiv:2003.00688). Not opened; not relied on.
- MacKay's probit approximation for Bayesian logistic prediction. Not cited; HTM uses numerical quadrature instead.
- Any conformal-prediction work specific to TB genomic AMR. A limited search found none. That is not evidence of absence.
- The completeness of every "not found in a limited search" novelty statement in §6.
- The WHO catalogue's grading of specific borderline rpoB mutations. Search summary only; the WHO document was not opened this session.
- Grok's training cut-off (also unverified in the repo, A19).

## 11. Hashes (SHA-256 of repo files as decoded this session)

- `STAGE4_REPORT.md`: 6cd1ba2aac3148c45d1be49777be2e17b81c2ec3a4fc29168fe3721e78164249
- `results_draft.md`: 4ed70bc1a52e5a25234e1913b202353a5c493b85cd037ce4405dee3404a506c1
- `config/open_decisions.yaml`: 5ba8b61479705144f4a3b1ab9cb6183872f1be435de35ac3ac95b8c42bc3f275
- `AMENDMENTS.md` (repo): edd5e44f82b41f5bae3682946c5b85d59ede0608da58baf676851f76b9dc3e4a
- `prereg/StudyC_Preregistration_DRAFT.md`: 46a725ce62b590984ea0e9df190c49bffc2cf55087b9b52f472ea8b10eb3b362
- `outputs/stage4/studyA_descriptive.json`: e0d2c668b3c27bca2187c1334ae84c85f24e0d3ef772bdf094dce7e1c80e3a16
- `outputs/stage3/veto.json`: 728e5e47de608ace38a98bdfb8b1a940d07140a7d6244c8ccc69e3d2ddb67c3c
- `outputs/stage4/beam_b20.json`: 8c18f5e1548a0883cb5409d7653a5eb9a7896229c9de1897fac81531bdfad1dc
- `outputs/stage4/llm_descriptive.json`: b2ff85e435feb60da709a47e299ce1c989bdd101e8e9fa0bea3992b175bc30c4
- `outputs/stage4/studyB_veto.json`: e80723ff949b8ae8c2c0153e62cdadb28987635bbe56640ed5f6e60024e7f946 (from STAGE4_REPORT; file not fetched)
