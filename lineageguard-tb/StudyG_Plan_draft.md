# LineageGuard-AMR Study G: draft pre-registration (ethionamide, CRyPTIC v3.4.1, LOLO)

Status: DRAFT for Argon critique and cross-check. Not locked. Written 14 Nov 2026, Asia/Kolkata (IST).
Project: SRM Institute of Science and Technology, Kattankulathur, Major Project (Nipun Gupta, Moksh Maheshwari; guide Dr. A. Robert Singh). Coding agent: Grok. No AI author.
Builds on Study F (A39) and the Stage 11b parser audit (tag `studyF-audit`, amendment A42, dev data).

**What was done to write this draft.** Six project notes were read (`FailureAnalysis_AtoF.md`, `Gemini5_CrossCheck.md`, `gemini_ask/prompt5.txt`, `gemini_ask/gemini_response4_notes.md`, `LitReview_ML.md`, `LitReview_Biology.md`). The official CRyPTIC v3.4.1 genetics tables `PREDICTIONS`, `EFFECTS`, `MUTATIONS` and `WGS_SAMPLES` were downloaded from Zenodo record 22128395 (DataCite DOI 10.5281/zenodo.22128395, resolved) to `data_g/`, and their MD5 checksums matched. Descriptive genotype × phenotype counts were computed (`g_sources/g_counts.py`, `g_counts_out.txt`, `g_power.py`, `power_calc_out.txt`). **No model was fitted and no model metric was computed. No sealed file was opened. Nobody was contacted.**

**Rules carried forward.** No tuning on any evaluation fold. Unlisted variants are never treated as neutral: they enter their own feature or burden term, and in the rule they are "not called R", which is the catalogue's actual behaviour and is reported as such. No causal claim and no clinical claim. Sealed INH/RIF labels are not touched; Study G uses none of them.

---

## 1. Study F, reported in full (provisional numbers superseded by A42 where marked)

### 1.1 Original A39 run (before the audit)

- **Cohort:** ETH pooled L2+L3+L4, n = 10,444, R = 1,426. Primary model: logistic. Source inner CV chose B4 (+ESM-2 LLR).
- **Primary legs against B0** (de-leaked catalogue one-hots). The pass rule required all three legs.

  | Leg | Result | Outcome |
  |---|---|---|
  | ΔAUROC | +0.042 [0.017, 0.089] | pass (margin 0.02) |
  | ΔAUPRC | +0.018 [−0.018, 0.080] | fail |
  | Δsensitivity at the de-leaked rule's specificity (0.931) | −0.079 | fail |

  **Overall: FAIL.**
- **Ladder AUROC:**

  | Rung | Added feature | AUROC |
  |---|---|---|
  | B0 | — | 0.842 |
  | B1 | truncating LoF | 0.842 |
  | B2 | naive rare missense count | 0.901 |
  | B3 | BLOSUM | 0.899 |
  | B4 | ESM-2 LLR | 0.884 |
  | B5 | allele frequency | 0.884 |
- **Secondaries:**
  - inhA/fabG1-wild-type stratum: ΔAUROC +0.129 [0.069, 0.230].
  - Uncatalogued non-truncating stratum: B5 vs B1 +0.183 [0.104, 0.315]. **This number is degenerate.** The stratum is defined by B0/B1 features being 0, so the B1 score is constant there and its AUROC is 0.5 by construction. The meaningful number is the absolute stratum AUROC of about 0.68.
  - B4 vs B2: −0.031, so the PLM claim is **dropped** (A39 pre-commitment triggered).
- **MIC supervision:** ordinal MIC training lost to binary training (AUROC 0.788 vs 0.884).
- **CFZ:** B0 AUROC 0.449.
- **WHO string-match ETH sensitivity:** 0.03. This was the parser bug.

### 1.2 Stage 11b audit (A42)

**Fixed:**
- promoter reference bases
- inhA vs fabG1 c-15 naming
- stop notation (X vs *)
- LoF rows now match frameshifts and start-loss

**ETH codon-less rows:** of the 495 rows, the frameshifts now parse. 125 remain, and all are upstream ethA indels.

**Leaky WHO v2 in-sample results after the fix:**
- ETH: sensitivity 0.811, specificity 0.923. 35 of 84 Group 1+2 rows were matched.
- CFZ: sensitivity 0.075.
- BDQ: sensitivity 0.260.

### 1.3 Post-audit Study F rerun (ETH)

| Metric | Result |
|---|---|
| ΔAUROC | +0.0457 |
| ΔAUPRC | +0.0299 |
| Δsensitivity at specificity 0.931 | −0.0238 |

- **Still FAIL** under the A39 conjunction rule.
- **Not pre-registered and post hoc:** full-model sensitivity is 0.804 at specificity 0.90. It is reported here only as context, and **no G margin is set from it**.

### 1.4 CFZ (A42)

- **Catalogue gate:** on the L2 source, the de-leaked Fisher/OR gate catalogues only 3 of 1,264 alleles. 297 alleles with ≥ 5 carriers fail it.
- **Below-chance AUROC explained:** the pooled B0 AUROC of 0.449 is an artefact of concatenating uncalibrated fold scores. Within-lineage B0 AUROCs are 0.545, 0.510 and 0.501.
- **G consequence:** every pooled ranking metric in Study G is lineage-stratified (§6.4).

---

## 2. Lessons and the fix each one gets

| # | Failure in F | Fix in G |
|---|---|---|
| 1 | Conjunction of three legs, judged at one extreme ROC point (0.931) where the curves cross | G1 cannot lose rule-positive calls by construction (catalogue-anchored rescue). G2 summarises the whole high-specificity region [0.859, 1] instead of a knife-edge point. AUPRC is secondary only. |
| 2 | Pooled source inner CV picked B4 over B2 | Rung chosen by leave-one-source-lineage-out pAUC plus the 1-SE simplest-rung rule, over a reduced ladder (§5) |
| 3 | Degenerate +0.183 against a constant baseline | Uncatalogued stratum reported as absolute AUROC/AUPRC vs prevalence, and compared against B2 and B2_syn only (§8) |
| 4 | Parser bug | Gate 0 (§3), with a written tolerance and routing tests, before any fit |
| 5 | No untouched ETH labels in CRyPTIC (L1 already reported in F) | All CRyPTIC G results are labelled post-hoc-informed internal validation after Study F. Confirmation requires external data (§10). |
| 6 | Small counts, 7 to 11 sites, heavy clustering | Pooled L2+L3+L4 primary. Margins come from a design-effect-aware power calculation on real counts (§4). L3 is never judged alone. |
| 7 | (new, A42) Pooled AUROC over uncalibrated fold scores | Lineage-stratified pooled ranking metrics (§6.4) |

---

## 3. Gate 0: parser validation, before any model fit (blinded to LOLO scores)

The tolerance below was written and hashed **before** any in-sample ETH rule cross-tabulation was run: `g_sources/Gate0_tolerance_LOCK.md`, sha256 `a98a15e5e7b47e17799e0074e291b3885852936ce516a269eb5219a44d65e9b1`, 14 Nov 2026 15:30 IST. The routing items G0-c1 to G0-c4 below were added afterwards, from what EFFECTS showed. They add tests and loosen nothing.

### G0-a. Reference concordance

Our pipeline's per-isolate WHO v2 (WHO-UCN-GTB-PCI-2023.5) Group 1+2 ETH call must agree with the official CRyPTIC gnomonicus call in `PREDICTIONS.parquet` (R vs not-R):
- on ≥ 99.0% of isolates, and
- on ≥ 97.0% of the PREDICTIONS R calls.

### G0-b. Phenotype consistency

- **Cohort:** in-sample, CRyPTIC HIGH-quality, reading day 14, binary ETH R/S, lineages 1–4, with U treated as not-R.
- **Tolerance:** sensitivity in [0.65, 0.85] and specificity in [0.80, 0.97].
- **Anchor:** WHO v2 ALL-dataset ETO performance, sensitivity 74.8% (73.6–76.0) and specificity 85.9%.
- **Why the band is wide:**
  - WHO's ALL dataset is wider than CRyPTIC: it pools many studies, pDST methods and critical concentrations.
  - WHO graded the catalogue on data that overlaps CRyPTIC, so in-sample agreement is expected to be optimistic.
  - CRyPTIC phenotypes are a UKMYC-plate ECOFF binary, not a critical-concentration DST.
  - We therefore require broad consistency, not equality.
- **Discrepancy noted:** `LitReview_Biology.md` quotes 73.8 / 90.2 for ETH, a different WHO table or dataset. The ML review's 74.8 / 85.9 was read directly from WHO v2 Table 3, and is the anchor used.

### G0-c. Routing

- **G0-c1.** ethA frameshift, premature stop and start-loss calls route to the truncating feature (B1), and 0% to the missense count (B2).
- **G0-c2.** In-frame coding indels are not truncating. They route to the non-truncating non-synonymous class, and never to B1.
- **G0-c3.** Whole- or partial-gene deletion records (`del_<fraction>`, 97 isolates in EFFECTS, graded U or S by WHO) route to B1.
- **G0-c4.** Every truncating row carries a parsed position or an explicit `position_unknown` flag. Nothing is silently dropped. The 125 remaining upstream ethA indels are promoter-class and must be counted in a promoter feature, not dropped.

### G0-d. Floor

Our parser's in-sample ETH sensitivity must be ≥ 0.20. Study F's string match gave 0.03.

**If G0-a to G0-d is not all satisfied, stop. No Study G model is fitted, and the bug is reported.**

### Gate 0 evidence available now (descriptive)

- **Official gnomonicus PREDICTIONS, computed for this draft after the lock** (pooled L2+L3+L4: n = 10,716, R = 1,458):

  | Cohort | Sensitivity | Specificity |
  |---|---|---|
  | L1–L4 | 0.806 | 0.925 |
  | Pooled L2+L3+L4 | 0.810 | 0.923 |

- **Audit pipeline (A42):** sensitivity 0.811, specificity 0.923. That matches the official calls to the third decimal and sits inside the G0-b band.
- **Still to do:** G0-a (per-isolate concordance) and G0-c must still be run by the coding agent and reported before the lock. Until then Gate 0 is *provisionally passed on G0-b and G0-d only*.

---

## 4. Real counts and power

### 4.1 Counts

**Source:** `g_counts_out.txt`.
- **Cohort:** HIGH-quality, reading day 14, R/S, lineages 1–4, before genome QC.
- **Rule:** the official (leaky) WHO v2 call. The per-fold de-leaked rule will differ. Study F's de-leaked rule had sensitivity 0.749, which would leave about 358 rule-negative R.
- **Study F's cohort after QC** had n = 10,444, R = 1,426.

| Stratum | n | R | S | sites | rule-R: R / S | rule-neg R | rule-neg S | sens | spec |
|---|---|---|---|---|---|---|---|---|---|
| L1 | 598 | 127 | 471 | 9 | 97 / 13 | 30 | 458 | 0.764 | 0.972 |
| L2 | 4,112 | 627 | 3,485 | 11 | 476 / 371 | 151 | 3,114 | 0.759 | 0.894 |
| L3 | 836 | 52 | 784 | 7 | 30 / 50 | 22 | 734 | 0.577 | 0.936 |
| L4 | 5,768 | 779 | 4,989 | 11 | 675 / 296 | 104 | 4,693 | 0.867 | 0.941 |
| **L2+L3+L4** | **10,716** | **1,458** | **9,258** | 11 | 1,181 / 717 | **277** | **8,541** | 0.810 | 0.923 |
| L2–4 inhA/fabG1-wt* | 9,282 | 483 | 8,799 | 11 | 219 / 333 | 264 | 8,466 | 0.453 | 0.962 |
| L2–4 RIF-R | 3,780 | 1,095 | 2,685 | 11 | 886 / 488 | 209 | 2,197 | 0.809 | 0.818 |
| L2–4 RIF-R and inhA-wt | 2,788 | 378 | 2,410 | 11 | 178 / 251 | 200 | 2,159 | 0.471 | 0.896 |

\* inhA/fabG1-wt means no inhA or fabG1 variant graded R or U.

**Other descriptive facts:**

- **Rule-negative isolates in L2–4, by carrier class:**

  | Carrier class | R | S |
  |---|---|---|
  | ≥ 1 uncatalogued (U) ethA missense variant | 125 | 895 |
  | ethA synonymous variant | 2 | 135 |

  ethA synonymous carriers are strongly lineage-structured (L1 105, L4 102, L2 23, L3 12 rule-negative carriers). That makes B2_syn a good lineage-shortcut control, but a low-count one.
- **Rule-negative R per site (L2–4):** 2, 26, 39, 51, 57, 29, 27, 39, 4 and 3 across 10 sites.
- **Rule calls in the cohort:** 1,451 U and 25 F (failed). F isolates are excluded from G and counted.
- **CFZ, descriptive only.** R by lineage L1–L4 is 15 / 208 / 35 / 156. Official rule-positive R by lineage is 2 / 23 / 2 / 6.

### 4.2 Design effects

**Method:** lineage-stratified site-cluster bootstrap, B = 2,000 (`g_power_out.txt`).

| Proportion | Point estimate | DEFF |
|---|---|---|
| Rule miss rate among R | 0.190 | 8.6 |
| Rule FPR among S | 0.077 | 25.7 |
| Random label-free 5% subset of R (floor) | 0.051 | 2.9 |

Study F's ΔAUROC CI implies an SE of about 0.018. All three facts point the same way: clustering is heavy and margins must allow for it.

### 4.3 G1 margins (`power_calc_out.txt`)

**Specificity budget: NI margin 0.03 on overall specificity.**
- **External anchors, not our data:**
  - Kulkarni 2025 reports ETH −3.7 pp specificity for +9.4 pp sensitivity, in-sample, against SOLO.
  - Rule specificity 0.923 − 0.03 = 0.893 stays above WHO's published 0.859.
- **Operating spend:** the source-set threshold targets a loss of s = 0.015, half the budget, leaving room for source-to-target transfer error.
- **Why s = 0.015:**
  - At s = 0.015, the power for LB(Δspec) > −0.03 is 0.98 at DEFF 8.6 and 0.65 at the worst-case DEFF 25.7.
  - At s = 0.02 it falls to 0.65 and 0.27, so s = 0.02 was rejected.

**Sensitivity margin: δ = 0.01. LB95(Δsens) must exceed 0.01.**
- **Why δ > 0:** Δsens ≥ 0 holds by construction, so a zero margin would be vacuous.
- **Size of δ:**
  - Spending s = 0.015 at random among rule-negatives would buy only Δsens ≈ 0.003. δ = 0.01 is therefore about 3× the random yield, a positive likelihood ratio of about 3 or more for the rescue.
  - δ = 0.01 is 15 rescued R out of 277.
- **Power, 80% to reach LB > 0.01:**

  | DEFF | True Δsens needed | Rescued R needed (of 277) |
  |---|---|---|
  | 2.9 | 0.032 | 47 (17%) |
  | 8.6 | 0.062 | 90 (33%) |

  With δ = 0.02 the requirement rises to 0.047–0.078, so δ = 0.02 was rejected as underpowered.
- **Honest expectation:**
  - Study F's uncatalogued-stratum AUROC of about 0.68 implies, under a binormal equal-variance assumption, a TPR of about 0.07 at the within-rule-negative FPR of about 1.6%. That is only about 19 rescued R (Δsens ≈ 0.013), *below* the 80%-power requirement.
  - **G1 is more likely than not to fail. We register it anyway, because it is the right question.**
  - Gemini's suggested +5 pp / LB +2.5 pp margins were not used.

**Test:** the intersection-union test. Success requires LB95(Δsens) > 0.01 **and** LB95(Δspec) > −0.03. Under IUT each leg is tested at full α, with no adjustment. These two legs are one benefit/harm decision, not the three correlated accuracy legs of F.

### 4.4 G2 margin

- **Test:** superiority, LB of the one-sided 97.5% CI of ΔpAUC_McClish > 0.
- **Power proxy:** Study F's ΔAUROC SE of 0.018 gives an MDE of about 0.05 on the McClish scale. pAUC can be less variable than full AUC (Ma 2013), but that is unverified for our data.
- **Expectation:** borderline.

---

## 5. Models and rung selection (fixed)

**Feature definitions.** These are Study F's frozen definitions, after the A42 parser fixes and the Gate 0 routing (§3, G0-c). The coding agent records the commit hash. G does not redefine "rare". Redefining it after seeing F would be a fork in the analysis.

**Bans:**
- katG, rpoB, INH or RIF phenotypes, and any lineage label are banned as model features.
- The de-leaked catalogue is rebuilt per fold from source lineages only, exactly as in F.

**Reduced ladder** (B0 is the rule; the PLM rung B4 is dropped, A39 pre-commitment):

| Rung | Features |
|---|---|
| B1 | ethA truncating-LoF (frameshift, stop, start-loss, gene deletion) + promoter-class indicator |
| B2 | B1 + rare non-synonymous ethA count (missense + in-frame indels), as in F |
| B3 | B2 + BLOSUM62-weighted missense sum |
| B5 | B3 + allele-frequency dosage |

**Learner:**
- L2-penalised logistic regression with a fixed C = 1.0 on standardised features. There is no penalty tuning, which removes the instability seen in Stage 8.
- One model per outer fold, fit on source isolates only.

**Rung selection, inside each outer fold** (target Lt ∈ {L2, L3, L4}; source = the other three lineages of L1–L4):
1. Run leave-one-source-lineage-out to get out-of-fold stage-2 scores on source rule-negatives.
2. Compute the lineage-stratified McClish pAUC over specificity [0.859, 1] within source rule-negatives.
3. Estimate its SE by source site-cluster bootstrap (B = 500, seed 20261114).
4. **1-SE rule:** choose the simplest rung (B1 < B2 < B3 < B5) whose pAUC is within one SE of the best.

The outer target is never used to choose anything.

---

## 6. Primary analyses

### 6.1 G1: catalogue-anchored two-stage rescue (primary)

1. **Stage 1.** Call R every target isolate that the per-fold de-leaked rule calls R. The rule is Group 1+2 rebuilt from source lineages, plus the ethA truncating-LoF expert rule.
2. **Stage 2.**
   - Fit the selected rung on **source rule-negatives only**.
   - **Threshold:** fixed on source data by leave-one-source-lineage-out. Pool the source OOF rule-negative scores, and set the threshold at the score where the source overall-specificity loss equals s = 0.015. That is a within-rule-negative FPR of s × S_src / S_src,rule-neg.
   - **Application:** apply the threshold unchanged to target rule-negatives. Target labels are never used to set or adjust it.
3. **Endpoint:** pooled L2+L3+L4 Δsensitivity and Δspecificity of rule+rescue vs the rule alone, computed from per-fold binary calls. Binary calls per fold avoid the score-pooling artefact.
4. **Inference:**
   - **Bootstrap:** lineage-stratified site-cluster bootstrap with B = 5,000 and seed 20261114. Sites are resampled within each lineage, and the whole two-stage pipeline (rule rebuild and threshold) is refit inside each resample.
   - **Wild cluster bootstrap:** reported as a sensitivity analysis, because there are few clusters (Cameron, Gelbach and Miller 2008).
5. **Success:** LB95(Δsens) > 0.01 **and** LB95(Δspec) > −0.03.

### 6.2 G2: high-specificity partial AUC (co-primary)

- **Score:** the composite G1 score. Rule-positives rank above all rule-negatives; rule-negatives are ordered by the stage-2 score.
- **Metric:** McClish-standardised pAUC over specificity [0.859, 1]. The lower limit is WHO's published ETO specificity, an external anchor fixed before looking.
- **G2a (co-primary):** composite vs the de-leaked rule's ROC. The rule is one point per fold, joined linearly to (0,0) and (1,1).
- **G2b (key secondary, hierarchical after G2a):** composite vs the B1-rung composite.

### 6.3 Multiplicity

- **Holm** across G1 and G2a, with family-wise one-sided α = 0.025.
- **p-values:** one-sided bootstrap p-values (the proportion of replicates at or below the margin). G1's p-value is the larger of its two legs' p-values (IUT).
- **G2b:** tested at α = 0.025 only if G2a is rejected.
- **Everything else** is secondary or descriptive, with 95% CIs and no claims of significance.

### 6.4 Pooled ranking metrics (A42 pooling fix)

- **Lineage-stratified pooled metric.** Every pooled AUROC, pAUC or AUPRC is computed so that R–S pairs are formed only within the same target lineage, and per-lineage ROC contributions are weighted by n_R × n_S (for AUPRC, the R-weighted mean of per-lineage AUPRC, each shown with its prevalence).
- **Raw concatenation:** reported once, labelled "unstratified, artefact-prone".
- **Per-lineage forest plot:** for every endpoint.

---

## 7. Falsification checks (pre-specified; run on the selected rung's features)

Each check runs within target rule-negatives, under the same LOLO and bootstrap as above, with lineage-stratified metrics.

| Check | What it guards against | Pass criterion |
|---|---|---|
| **FC1 B2_syn negative control** | B2 count acting as a lineage/clade hash or depth artefact | Replace the rare non-synonymous count with the rare **synonymous** ethA count, built the same way. Pass if ΔpAUC (B2 − B2_syn) has LB > 0 **and** the B2_syn within-rule-negative AUROC 95% CI includes 0.5 (or the point estimate is ≤ 0.55). Low-count caveat: only 137 L2–4 rule-negative synonymous carriers. |
| **FC2 RIF-R-only restriction** | MDR co-selection, where B2 only marks MDR backgrounds | Restrict target and source to RIF-R isolates (L2–4 rule-negatives: 209 R, 2,197 S). Pass if the within-rule-negative AUROC has LB > 0.5 **and** the point estimate is within 0.05 of the all-isolate value. |
| **FC3 Singletons-only** | Memorised recurrent alleles or clade markers | Count only alleles with zero source carriers, or ≤ 2 target carriers. Pass if the within-rule-negative AUROC has LB > 0.5. |
| **FC4 Kinship/lineage-adjusted association** | Population structure | Not a predictor. Applied to inhA/fabG1-wt rule-negatives, all of L1–L4 (292 R, 8,910 S). **Primary model:** pyseer LMM (Lees 2018), with kinship from pairwise SNP distance. **Fallback** if pyseer cannot run: logistic regression with lineage and sublineage fixed effects plus the first 10 genotype PCs (Earle 2016). Outcome: binary ETH; secondary outcome: interval-censored log2 MIC. Pass if burden OR > 1 with a 95% CI excluding 1, **and** the same sign in ≥ 2 of L2–L4 fitted separately. Stated as **association conditional on structure, not causation.** |

**Required before any claim of a real ranking signal:** FC1, FC2 and FC4 must all pass. FC3 is additionally required for any "generalises to unseen alleles" wording.

**If FC1 fails:** the B2 gain is reported as consistent with a lineage or technical artefact, whatever G1 and G2 show.

---

## 8. Uncatalogued-stratum reporting (fixes lesson 3)

- **Stratum:** target isolates with no de-leaked-rule feature and no truncating call.
- **Report:** n, R, prevalence, and the **absolute** lineage-stratified AUROC and AUPRC of B2, B3/B5 and B2_syn. AUPRC is always shown beside its prevalence baseline.
- **Comparisons:** only B2 vs B2_syn and B3/B5 vs B2. **Never against B0/B1**, which are constant here.
- **Descriptive context (official rule, L2–4):** 125 rule-negative R and 895 rule-negative S carry ≥ 1 uncatalogued ethA missense variant.

---

## 9. Secondary and descriptive analyses

**Secondary analyses (95% CIs, no claims):**
- ΔAUROC.
- Δsensitivity at specificity 0.931 and at 0.859.
- Rule+rescue in inhA/fabG1-wt isolates.
- G1 at s = 0.01 and s = 0.02 as sensitivity analyses.
- Per-site results.
- Calibration within rule-negatives.

**CFZ:** held until the parser audit, and descriptive only.
- Report per-lineage (not pooled) B0 and rule sensitivity and specificity, and the 3/1,264 de-leaked catalogue fact.
- No CFZ endpoint, margin or claim. Any CFZ modelling needs its own registration after Gate 0 for CFZ passes.

**BDQ:** descriptive only (rule sensitivity 0.260 in-sample, A42).

---

## 10. Honesty labels and the external confirmation spec

**Label for every CRyPTIC Study G result:** "post-hoc-informed internal validation after Study F (dev data, ETH labels previously viewed)". It is not confirmatory. L1 is not a hold-out: its ETH results were reported in F.

**Confirmation requires external data, frozen model, one run:**
- **Candidate sources (Crossref-verified):**
  - GenTB (Gröschel 2021, doi:10.1186/s13073-021-00953-4)
  - TB Portals (Rosenthal 2017, doi:10.1128/JCM.01013-17)
  - BV-BRC (Olson 2022, doi:10.1093/nar/gkac1003)
- **Dataset sizes** for these sources are **unverified**.
- **Eligibility:** ETH phenotype available, and a WGS run accession available.
- **De-duplication against CRyPTIC:**
  - Match on ENA/SRA sample and run accession, using the CRyPTIC reuse table and WGS_SAMPLES.
  - Also apply a ≤ 5 SNP whole-genome distance check to catch re-submitted isolates.
  - Report the counts removed.
  - GenTB pools public data and is expected to overlap heavily with CRyPTIC.
- **Frozen analysis:**
  - The full G pipeline is refit on all of CRyPTIC L1–L4. The threshold comes from source-only leave-one-lineage-out spend s = 0.015, then frozen with a hash before any external label is read.
  - Same endpoints and margins, with a cluster bootstrap by study or site.
  - The ETH phenotype method is mapped to binary as published. CC-vs-ECOFF heterogeneity is reported, not tuned.
- **Access: needs the user's approval.** TB Portals may require registration and a data-use agreement, and no sign-up or download of restricted data happens without it. BV-BRC and GenTB public downloads still need an OK before use as confirmation data.

---

## 11. Pre-commitment table (what claim follows from each outcome)

| Gate 0 | G1 | G2a | FC1, FC2, FC4 | FC3 | Claim allowed |
|---|---|---|---|---|---|
| Fail | — | — | — | — | None. Report the parser bug; stop. |
| Pass | Pass | any | all pass | pass | "On CRyPTIC LOLO (internal, post-hoc-informed), adding a burden-based rescue to the de-leaked WHO rule raised sensitivity by X [CI] at a specificity cost within 0.03, including for alleles unseen in training; the signal survives synonymous, MDR-restricted and structure-adjusted checks." External confirmation still required. |
| Pass | Pass | any | all pass | fail | Same, but without the unseen-allele wording; "driven by recurrent alleles". |
| Pass | Fail | Pass | all pass | any | "Better ranking in the high-specificity region than the rule (pAUC), but no rescue gain at the pre-set budget." |
| Pass | Pass or fail | Pass or fail | FC1 fails | any | "Gain not distinguishable from a lineage/technical artefact." No signal claim. |
| Pass | Pass or fail | Pass or fail | FC2 or FC4 fails | any | "Association may reflect MDR co-selection or population structure." No signal claim. |
| Pass | Fail | Fail | any | any | Null: "A burden rescue did not beat the de-leaked WHO rule for ETH under LOLO at the pre-set margins." Report in full; no new margins. |
| External run done | Pass | — | — | — | Only here: "externally validated improvement over the catalogue rule (research setting)". Still no clinical claim. |

**Always:** no causal or clinical claim, and no post-hoc margin. Study F's 0.804 at specificity 0.90 is never used as evidence.

---

## 12. Sources (Crossref checks in `g_sources/crossref_checks.tsv` and `*.json`)

All resolved on Crossref on 14 Nov 2026:
- McClish 1989, MDM, doi:10.1177/0272989X8900900307
- Dodd & Pepe 2003, Biometrics, doi:10.1111/1541-0420.00071
- Ma et al. 2013, Stat Med, doi:10.1002/sim.5777
- Demler et al. 2012, doi:10.1002/sim.5328
- Pepe et al. 2013, doi:10.1002/sim.5727
- Varma & Simon 2006, doi:10.1186/1471-2105-7-91
- Roberts et al. 2017, doi:10.1111/ecog.02881
- Hastie, Tibshirani & Friedman 2009, *Elements of Statistical Learning* (1-SE rule), doi:10.1007/978-0-387-84858-7
- Cameron, Gelbach & Miller 2008, doi:10.1162/rest.90.3.414
- Lees et al. 2018, pyseer, doi:10.1093/bioinformatics/bty539
- Earle et al. 2016, doi:10.1038/nmicrobiol.2016.41
- Kulkarni et al. 2025, doi:10.1038/s41467-025-57174-1
- Walker et al. 2022, doi:10.1016/S2666-5247(21)00301-3
- CRyPTIC 2022, PLOS Biol, doi:10.1371/journal.pbio.3001721
- CRyPTIC 2024, Nat Commun, doi:10.1038/s41467-023-44325-5
- Gröschel 2021, Rosenthal 2017 and Olson 2022 (DOIs above)
- Nosek et al. 2018, doi:10.1073/pnas.1708274114

Other sources:
- CRyPTIC dataset v3.4.1: DataCite doi:10.5281/zenodo.22128395, resolved.
- WHO catalogue 2nd ed. 2023: ISBN 9789240082410, figures read from the PDF in `litml_sources/who2.pdf` (prior session).
- **UNVERIFIED on Crossref:** Holm 1979, *Scand J Stat* 6:65–70 (JSTOR 4615733; no Crossref DOI found). It is a standard reference, cited from the bibliographic record only.

**Not opened this session:** full texts. Claims about sources are limited to titles and to what earlier project notes recorded.
