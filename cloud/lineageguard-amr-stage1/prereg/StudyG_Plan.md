# LineageGuard-AMR Study G: pre-registration v2 (ethionamide, CRyPTIC v3.4.1, LOLO)

**Status:** v2, ready for the pre-registration commit (tag `studyG-plan`, amendment A43). Written 14 Nov 2026 (IST).

**Supersedes:** `StudyG_Plan_draft.md` (v1). Every change from v1 is listed in §0 with its reason; the Gemini point numbers refer to `Gemini6_CrossCheck.md`.

**Project:** SRM IST Kattankulathur Major Project (Nipun Gupta, Moksh Maheshwari; guide Dr. A. Robert Singh). The coding agent is Grok. No AI is an author.

**Label for every CRyPTIC result:** **post-hoc-informed internal validation after Study F** (dev data; ETH labels were already viewed in earlier studies). No CRyPTIC ETH result is confirmatory. L1 is not a hold-out.

**Rules:**
- No tuning on any evaluation fold.
- Unlisted variants are never treated as neutral. They enter their own feature terms, and the rule's "not called R" is reported as the catalogue's behaviour, not as a neutrality claim.
- No causal claims. No clinical claims.
- Sealed INH/RIF outer labels stay closed. Study G uses none of them.
- Nobody is contacted.
- External data access requires the user's approval.

**Descriptive work behind this version:** no outcome model was fitted.
- CRyPTIC Zenodo 22128395 tables, MD5-verified, in `data_g/`.
- Count scripts: `g_sources/g_counts.py` and `g_sources/g6/g6_counts.py`.
- Power scripts: `g_sources/g_power.py` and `g_sources/g6/power_v2_out.txt`.

---

## 0. Changes from v1 (traceability)

| ID | Change | Reason | Source |
|---|---|---|---|
| C1 | Stage-2 threshold set as the (1 − q) quantile of the **outer** model's scores on source rule-negative S isolates. Ties at the threshold are split by a seeded randomised call, with expected-value reporting as a check. | v1 moved a raw threshold from inner-fold models to a different outer model, and had no tie rule. 979 of 1,018 rule-negative ethA U-missense carriers have count 1. | Gemini #1; `g6_counts_out.txt` |
| C2 | Power recomputed inside the nonzero-feature pool. Uncatalogued-stratum comparisons are made within carriers. | v1's binormal-over-all-rule-negatives assumption was wrong. Indicator AUROC 0.673 and ceiling 0.697 were reproduced. | Gemini #2 |
| C3 | G2a comparator becomes the **B0 graded-catalogue ROC**. Rule-positives are ranked by B0 source log-odds in both arms. | Removes the tie, and avoids crediting the composite for catalogue grading against a weaker interpolated comparator. | Gemini #3, lesson P8 |
| C4 | New top rung **B6** = B5 + EthA structural features (AlphaFold RSA, Cα distance to UniProt FAD/NADP binding residues; most-deleterious-variant aggregation) + uncatalogued non-synonymous inhA/fabG1 count. ethR/mshA go in a secondary rung B6+ only. | The features are label-free and new (never tested in F), and they break carrier ties. inhA/fabG1 are tier-1 genes, so excluding their U variants would treat unlisted variants as neutral. Distance to WHO-catalogued residues was rejected because it leaks. | Gemini #5, #6 |
| C5 | No ban on selecting B1/B2. The 1-SE rule is kept. | Forcing complex rungs repeats lesson 2. C1 removes the mechanical failure. | Gemini #5 (rejected part) |
| C6 | Multiplicity changes from Holm to **fixed sequence G1 → G2a → G2b**, each at one-sided α = 0.025. | With C3, G2a's illustrative expected standardised Δ is 0.007–0.019 against an MDE of about 0.05. Under Holm, G2a would cost G1 α. Decided on design-stage power only. | Gemini #13; `power_v2_out.txt` |
| C7 | Gate 0 adds G0-e (catalogue-entry reconciliation, 78 gnomonicus R-producing ETH entries) and G0-f (aggregation recorded). Stage 1/Stage 2 routing is made explicit. | The 35 of 84 matched rows don't account for the 78 entries gnomonicus uses. Gene deletions and upstream indels in Stage 1 would break G0-a. | Gemini #8–10; `g0e_entries.txt` |
| C8 | FC1 uses ΔAUROC within rule-negatives (not ΔpAUC). FC2 drops the "within 0.05" clause and adds rescue lift. FC3 removes recurrent carriers from the evaluation. FC4 adds site and plate-design fixed effects. A multi-gene synonymous control is added as a secondary. | v1 criteria could veto falsely or bias toward failure. | Gemini #15–18 |
| C9 | Wild cluster bootstrap with Webb 6-point weights as the sensitivity analysis. Degenerate resamples are reported. | Fewer than 12 clusters; L3 has 7 sites. | Gemini #14 |
| C10 | External: ≥ 100 rule-negative R gate; study as the cluster unit; medium-stratified analysis; consensus-call feature set (AF = 1). | Precision: ±0.070 CI half-width at n = 100 for a rescued fraction of 0.15. Phenotype and variant-caller heterogeneity. | Gemini #19 |
| C11 | inhA-wt Δsens becomes a secondary with a prevalence-scaled reference, not a primary. | Rescaling the denominator does not change power. | Gemini #4 (rejected as power gain) |
| C12 | Counts recomputed with the 24 F (failed-call) isolates excluded, as v1 §4.1 specified. | v1's table kept them among the rule-negatives. | Own check |
| C13 | Label-free target-quantile thresholding added as a sensitivity analysis only. | The primary stays inductive. | Gemini #7 |

Rejected outright: Schön 2025 codon weighting as "new" (citation mismatch; F's B1 is already position-weighted).

---

## 1. Study F in full (unchanged from v1 §1)

### Pre-audit (A39)

**Cohort:** ETH pooled L2+L3+L4, n = 10,444, R = 1,426. Source inner CV chose B4.

**Primary legs** (all three had to pass):

| Leg | Result | Outcome |
|---|---|---|
| ΔAUROC | +0.042 [0.017, 0.089] | pass |
| ΔAUPRC | +0.018 [−0.018, 0.080] | fail |
| Δsens at specificity 0.931 | −0.079 | fail |

**Overall: FAIL.**

**Ladder AUROC:**

| Rung | AUROC |
|---|---|
| B0 | 0.842 |
| B1 | 0.842 |
| B2 | 0.901 |
| B3 | 0.899 |
| B4 | 0.884 |
| B5 | 0.884 |

**Secondaries:**
- inhA/fabG1-wt ΔAUROC: +0.129 [0.069, 0.230].
- Uncatalogued B5 vs B1: +0.183 [0.104, 0.315]. **Degenerate** (constant baseline); absolute stratum AUROC about 0.68.
- B4 vs B2: −0.031, so the PLM claim is dropped.
- Ordinal vs binary training: 0.788 vs 0.884.
- CFZ B0: 0.449.
- WHO string-match ETH sensitivity: 0.03.

### A42 audit (`studyF-audit`)

**Fixed:**
- promoter reference bases
- inhA/fabG1 c-15 naming
- stop notation (X vs *)
- LoF matching of frameshifts and start-loss

**Codon-less rows:** 495 → 125, and all 125 are upstream ethA indels.

**Leaky WHO v2 in-sample results after the fix:**

| Drug | Sensitivity | Specificity |
|---|---|---|
| ETH | 0.811 | 0.923 |
| CFZ | 0.075 | — |
| BDQ | 0.260 | — |

For ETH, 35 of 84 Group 1+2 rows were matched.

### Post-audit F rerun (ETH)

| Metric | Result |
|---|---|
| ΔAUROC | +0.0457 |
| ΔAUPRC | +0.0299 |
| Δsens at specificity 0.931 | −0.0238 |

- **Still FAIL.**
- **Not pre-registered:** full-model sensitivity is 0.804 at specificity 0.90. This is context only, and no margin is set from it.

### CFZ (A42)

- The de-leaked gate catalogues 3 of 1,264 alleles on the L2 source; 297 alleles with ≥ 5 carriers fail it.
- The pooled AUROC of 0.449 is a concatenation artefact. Within-lineage AUROCs are 0.545, 0.510 and 0.501.

---

## 2. Lessons and fixes

| Lesson | Fix in v2 |
|---|---|
| 1. Conjunction at an extreme operating point | G1 rescue keeps every rule-positive call; G2 compares against the B0 graded catalogue over a fixed window |
| 2. Inner CV picked a worse rung | Leave-one-source-lineage-out selection plus the 1-SE rule; no forced rung |
| 3. Degenerate stratum metric | Within-carrier comparisons (§8) |
| 4. Parser bug | Gate 0 (G0-a to G0-f) |
| 5. No untouched ETH labels | Label as post-hoc-informed internal validation; external confirmation spec (§10) |
| 6. Small counts | Pooled primary; design-effect-aware power |
| 7. Pooling artefact | Lineage-stratified pooled metrics (§6.4) |

---

## 3. Gate 0 (before any model fit; blinded to LOLO scores)

The tolerance was locked before any count was computed: `g_sources/Gate0_tolerance_LOCK.md`, sha256 `a98a15e5…65e9b1`, 15:30 IST.

**G0-a. Reference concordance.** Our per-isolate WHO v2 ETH call (R vs not-R) must agree with CRyPTIC `PREDICTIONS.parquet` on ≥ 99.0% of isolates, and on ≥ 97.0% of PREDICTIONS R calls.

**G0-b. Phenotype consistency.**
- **Cohort:** in-sample, HIGH-quality, reading day 14, lineages 1–4, U treated as not-R.
- **Tolerance:** sensitivity in [0.65, 0.85] and specificity in [0.80, 0.97].
- **Anchor:** WHO v2 ALL-dataset ETO sensitivity 74.8% (73.6–76.0) and specificity 85.9%.
- **Why the band is wide:**
  - WHO's dataset is wider: it mixes methods and critical concentrations, and overlaps CRyPTIC.
  - CRyPTIC uses the UKMYC ECOFF of 4 mg/L.
  - Broad consistency is required, not equality.
- **Evidence so far:** official PREDICTIONS give sensitivity 0.806 and specificity 0.925 (L1–L4). The A42 pipeline gives 0.811 / 0.923.

**G0-c. Routing:**
- **G0-c1.** Frameshift, stop and start-loss calls go to B1, never to B2.
- **G0-c2.** In-frame indels go to the non-truncating non-synonymous class.
- **G0-c3.** `del_<fraction>` gene deletions go to B1 as truncating.
- **G0-c4.** Every row has a position or a `position_unknown` flag. Upstream ethA indels (the 125 audit rows) go to the promoter-class feature, and nothing is dropped.
- **Stage split (explicit):** Stage 1 is only the per-fold de-leaked Group 1+2 rule plus the WHO ethA-LoF expert rule as gnomonicus applies it. Gene deletions, upstream indels, S-graded truncations and in-frame indels are Stage-2 features only.

**G0-d. Floor.** Our parser's in-sample ETH sensitivity must be ≥ 0.20.

**G0-e (new). Catalogue reconciliation.**
- Every WHO entry that produces a gnomonicus R call for ETH in CRyPTIC must be matched by our parser, or attributed to the ethA LoF rule. There are 78 such entries (ethA 70, fabG1 6, inhA 1; `g0e_entries.txt`).
- Every unmatched WHO Group 1+2 ETH row must have zero CRyPTIC carriers in `MUTATIONS`/`EFFECTS`.
- **Alias checks:** fabG1 c.-15C>T ≡ inhA_c.-777C>T naming; mabA ↔ fabG1; etaA ↔ ethA.
- **Output:** a per-entry table with matched / LoF-rule / zero-carrier / unexplained. Zero "unexplained" entries are required.

**G0-f (new). Aggregation recorded.**
- F's frozen B3/B5 aggregation rules are recorded verbatim, with their code hash.
- B6 structural terms use the minimum RSA and the minimum distance over the isolate's rare non-synonymous ethA variants, plus their count. This is fixed now.

**Any G0 failure → stop.** No G model is fitted, and the bug is reported.

---

## 4. Real counts and power (v2)

### 4.1 Counts

**Cohort:** HIGH-quality, day 14, R/S, lineages 1–4, before genome QC, official WHO v2 rule. v1 table: `g_sources/g_counts_out.txt`.

**Pooled L2–4 with the 24 F isolates excluded:**

| | R | S |
|---|---|---|
| All isolates | 1,451 | 9,241 |
| Rule-negative | 270 | 8,524 |

inhA/fabG1-wt R = 476.

**Per lineage (v1 table, F included):**

| Lineage | n | R | Rule-negative R |
|---|---|---|---|
| L1 | 598 | 127 | 30 |
| L2 | 4,112 | 627 | 151 |
| L3 | 836 | 52 | 22 |
| L4 | 5,768 | 779 | 104 |

There are 11 sites (L3: 7).

**Rule-negative L2–4 carriers by Stage-2 feature class** (`g6_counts_out.txt`):

| Feature class | R | S |
|---|---|---|
| ethA U missense (count 1: 979, count 2: 39) | 124 | 894 |
| ethA upstream indels | 44 | 60 |
| Non-R coding truncations | 4 | 23 |
| In-frame indels | 8 | 22 |
| ethA gene deletions | 0 | 2 |
| inhA/fabG1 U non-synonymous | 13 | 74 |
| **Any B1–B5 (ethA-only) feature** | **179** | **997** |
| **Any B6 feature** | **188** | **1,052** |

All-zero rule-negatives (82 R) cannot be rescued by any rung.

**Disclosure:** the upstream-indel and inhA/fabG1 R/S splits were computed for this power update, after their inclusion was decided. The promoter-class B1 feature was fixed in v1 before any split was seen; inhA/fabG1-U was decided on tier-1 grounds before its split was computed.

### 4.2 Design effects

From the v1 bootstrap (B = 2,000):

| Proportion | DEFF |
|---|---|
| Rule miss rate among R | 8.6 |
| Rule FPR among S | 25.7 |
| Random label-free subset (floor) | 2.9 |

The rescued-R proportion is clustered by site (rule-negative R per site ranges from 2 to 57). We treat DEFF 8.6 as the planning value and 2.9 as optimistic.

### 4.3 G1 margins (unchanged) and recomputed power

**Margins:**
- **Specificity NI margin −0.03.** External anchors: Kulkarni 2025, −3.7 pp; 0.923 − 0.03 stays above WHO's 0.859.
- **Spend s = 0.015** (139 S flagged).
- **δ_sens = 0.01**, about 3× the random-rescue yield of 0.003.
- **80% power needs** Δsens ≥ 0.032 (DEFF 2.9) or ≥ 0.062 (DEFF 8.6), i.e. 47 or 90 rescued R.

**Recomputed power** inside the B6 nonzero pool (188 R / 1,052 S; within-pool FPR 0.132 at the spend). Binormal within-pool approximation, `power_v2_out.txt`:

| Within-pool AUROC | Rescued R | Δsens | Power at DEFF 2.9 | Power at DEFF 8.6 |
|---|---|---|---|---|
| 0.50 (random within pool) | 24.8 | 0.017 | 0.23 | 0.11 |
| 0.60 | 42.1 | 0.029 | 0.71 | 0.31 |
| 0.65 | 53.3 | 0.037 | 0.88 | 0.45 |
| 0.70 | 66.4 | 0.046 | 0.97 | 0.60 |
| 0.75 | 81.7 | 0.056 | 0.99 | 0.74 |
| 0.80 | 99.4 | 0.069 | 1.00 | 0.85 |

**Comparison pools:**
- **ethA U-missense carriers only:** power at AUROC 0.70 is 0.83 (DEFF 2.9) and 0.40 (DEFF 8.6).
- **ethA-only pool (B1–B5):** within 0.01 of the B6 pool at every AUROC shown.

**Spec leg:** power for LB(Δspec) > −0.03 at s = 0.015 is 0.98 (DEFF 8.6) and 0.65 (DEFF 25.7), unchanged, assuming the source threshold transfers.

### 4.4 Honest expected outcome (v2)

- **Prior on within-pool AUROC:** about 0.64–0.71. This is a rough back-calculation from F's stratum AUROC of 0.680–0.683, made on a different stratum with the de-leaked rule. It is not a measurement.
- **G1 power at the planning DEFF 8.6:** about 0.45–0.60. At DEFF 2.9 it would be about 0.85–0.97.
- **If a count-only rung (B1/B2) is selected**, within-pool discrimination is close to random among count = 1 ties, and power falls to about 0.1–0.2.
- **Overall: G1 is roughly a coin flip.** That is better than v1's "more likely than not to fail", but still not likely.
- **G2a:** illustrative expected McClish Δ is 0.007–0.019 against an MDE proxy of about 0.05, so it is **very likely to fail**. That is why it now comes after G1 in the fixed sequence.

---

## 5. Models and rung selection

**Feature definitions:** Study F's frozen definitions (after A42 and Gate 0), recorded by commit hash.

**Bans:**
- katG, rpoB, INH/RIF phenotypes and lineage labels are banned as features.
- The catalogue is rebuilt per fold from source lineages only.

**Ladder (nested):**

| Rung | Features |
|---|---|
| B1 | Truncating LoF (frameshift, stop, start-loss, gene deletion; position-weighted as in F) + promoter-class (upstream indel) indicator |
| B2 | B1 + rare non-synonymous ethA count (missense + in-frame indels), as in F |
| B3 | B2 + BLOSUM62 term (F's aggregation) |
| B5 | B3 + allele-frequency dosage (F's definition) |
| **B6 (new)** | B5 + EthA AlphaFold relative solvent accessibility and Cα distance to UniProt P9WNF9 binding-site residues (15, 36, 44–47, 54–56, 104, 183–189, 207–208), aggregated as in G0-f, + uncatalogued non-synonymous inhA/fabG1 count |
| B6+ (secondary only, not in selection) | B6 + rare non-synonymous ethR and mshA counts |

**B6 inputs:**
- AlphaFold model AF-P9WNF9-F1 (v6, global pLDDT 94.8), downloaded and hashed before any fit.
- RSA via DSSP or FreeSASA with Tien 2013 max-ASA scaling; the tool and version are recorded.
- **No distance to WHO-catalogued residues**, because it would leak.

**Learner:**
- L2 logistic regression, C = 1.0, standardised on source data, fit on source rule-negatives only.
- No penalty tuning.

**Selection, per outer fold:**
1. Run leave-one-source-lineage-out over the source rule-negatives.
2. Compute the lineage-stratified McClish pAUC over specificity [0.859, 1].
3. Estimate its SE by source site-cluster bootstrap (B = 500, seed 20261114).
4. Pick the simplest rung within 1 SE of the best (B1 < B2 < B3 < B5 < B6).
5. The outer target is never used.

---

## 6. Primary analyses

### 6.1 G1: catalogue-anchored two-stage rescue (primary, tested first)

1. **Stage 1.** Call R every isolate that the per-fold de-leaked rule calls R (§3 stage split).
2. **Stage 2, threshold.**
   - Fit the selected rung on the source rule-negatives.
   - Set q = s · S_src / S_src,rule-neg with s = 0.015.
   - **C1:** the threshold τ is the (1 − q) quantile of the outer model's scores among source rule-negative S isolates.
   - **Ties at τ:** call R a seeded random fraction (seed 20261114) such that the expected source spend equals s exactly. Also report the expected-value (fractional-credit) version.
   - Apply τ and the tie fraction unchanged to target rule-negatives. No target label or target feature distribution is used.
3. **Endpoint:** pooled L2+L3+L4 Δsens and Δspec of rule+rescue vs rule, from per-fold binary calls.
4. **Inference:** lineage-stratified site-cluster bootstrap, B = 5,000, seed 20261114. The whole pipeline (rule rebuild, model, τ) is refit in every replicate.
5. **Success (IUT):** LB95(Δsens) > 0.01 **and** LB95(Δspec) > −0.03.

### 6.2 G2: high-specificity partial AUC (tested only if G1 passes)

- **Composite score:** rule-positives are ordered by B0 source log-odds; rule-negatives are ordered below them by the stage-2 score.
- **G2a:** McClish pAUC over specificity [0.859, 1], composite vs the **B0 graded-catalogue ROC** (C3). Both arms order rule-positives identically. Success: LB of the one-sided 97.5% CI > 0.
- **G2b:** composite vs the B1-rung composite. Tested only if G2a passes.

### 6.3 Multiplicity

Fixed sequence: G1 → G2a → G2b, each at one-sided α = 0.025. G1 is internally an IUT. Everything else is secondary, with 95% CIs.

### 6.4 Pooled metrics

- Lineage-stratified: R–S pairs only within the same lineage, weighted by n_R × n_S. AUPRC is the R-weighted mean of per-lineage values, each shown with its prevalence.
- Raw concatenation is reported once, labelled as artefact-prone.
- Per-lineage forest plots for every endpoint.

### 6.5 Sensitivity analyses

- Wild cluster bootstrap with Webb 6-point weights (C9), with a count of degenerate resamples (fewer than 3 distinct sites in any lineage).
- G1 at s = 0.01 and s = 0.02.
- Label-free target-quantile thresholding (C13).
- Expected-value tie credit.

---

## 7. Falsification checks (pre-specified)

All checks run within target rule-negatives, with the same LOLO and bootstrap.

| Check | Pass criterion |
|---|---|
| **FC1 B2_syn** | The rare-synonymous ethA count model's within-rule-negative AUROC 95% CI includes 0.5 (or point ≤ 0.55), **and** the selected rung beats B2_syn on within-rule-negative ΔAUROC with LB95 > 0. **Secondary:** a pooled synonymous control across ethA, inhA, fabG1, ethR and mshA. **Context:** B2_syn indicator AUROC is 0.496 (2 R / 135 S carriers). |
| **FC2 RIF-R only** | Rule-negatives only: 209 R / 2,197 S (v1 counts). Within-rule-negative AUROC LB95 > 0.5, **and** rescue Δsens point estimate > 0 at matched spend. |
| **FC3 Singletons only** | Features count only alleles with zero source carriers or ≤ 2 target carriers. Isolates whose only nonzero features are recurrent alleles are **removed** from the evaluation set (label-free rule). Within-rule-negative AUROC LB95 > 0.5. |
| **FC4 Structure-adjusted association** | Not a predictor. Applied to inhA/fabG1-wt rule-negatives, L1–L4 (292 R / 8,910 S, v1 counts). **Model:** pyseer LMM (kinship from SNP distance), with site and plate design (UKMYC5/UKMYC6) as fixed covariates. **Fallback:** logistic regression with lineage + sublineage + 10 genotype PCs + site + plate design. **Pass:** burden OR > 1 with 95% CI excluding 1, and the same sign in ≥ 2 of L2–L4. Reported as association only. |

**Claim gates:**
- FC1, FC2 and FC4 must all pass before any "real ranking signal" wording.
- FC3 is additionally required for "unseen alleles" wording.
- If FC1 fails, the gain is reported as consistent with a lineage or technical artefact.

---

## 8. Uncatalogued and carrier-stratum reporting

**Within the B6 nonzero pool** (L2–4 official-rule counts: 188 R / 1,052 S) **and the ethA U-missense carrier stratum** (124 R / 894 S), report:
- n, R and prevalence
- absolute lineage-stratified AUROC and AUPRC (beside prevalence) for B2, B3, B5, B6 and B2_syn
- the comparisons B3/B5/B6 vs B2, and B2 vs B2_syn

Never compare against a constant baseline.

**Context:** across all rule-negatives, the carrier-indicator AUROC is 0.673 and the oracle ceiling for any ethA-missense-only reordering is 0.697.

---

## 9. Secondary and descriptive analyses

**Secondaries:**
- ΔAUROC.
- Δsens at specificity 0.931 and 0.859.
- **inhA/fabG1-wt Δsens = r / R_wt**, shown with the prevalence-scaled reference 0.01 × R_all / R_wt (≈ 0.030 at the v2 counts). Not a separate test (C11).
- Per-site results.
- Calibration within rule-negatives.
- B6+ (ethR/mshA).

**CFZ:** descriptive only. Per-lineage results; the 3/1,264 catalogue fact; no endpoint.

**BDQ:** descriptive only (in-sample rule sensitivity 0.260).

---

## 10. External confirmation spec (requires the user's approval for any data access)

- **Sources:** GenTB (Gröschel 2021) and BV-BRC (Olson 2022) first, pooled. TB Portals (Rosenthal 2017) only if its DUA is approved. Dataset sizes are UNVERIFIED.
- **Cluster unit:** study or repository.
- **Eligibility:** ETH pDST available, and a WGS accession available.
- **De-duplication against CRyPTIC:** ENA/SRA sample and run accessions (reuse table + WGS_SAMPLES), plus a whole-genome distance ≤ 5 SNPs. Counts removed are reported.
- **Minimum-size gate:** ≥ 100 rule-negative ETH-R after de-duplication (95% CI half-width ±0.070 for a rescued fraction of 0.15). Below the gate, the external run is descriptive only.
- **Frozen model:** refit on all of CRyPTIC L1–L4 with the source-only τ rule, then hashed before any external label is read.
- **Phenotype method:** stratify by medium (broth/MGIT vs solid LJ/agar). Critical-concentration vs ECOFF differences are reported, never tuned. The MGIT/LJ critical-concentration values are UNVERIFIED.
- **Pre-called consensus genotypes:** use the consensus-compatible feature set (AF = 1 for called variants; gene-deletion features only if coverage data exist), declared before the run.

---

## 11. Pre-commitment table

| Gate 0 | G1 | G2a | FC1, FC2, FC4 | FC3 | Claim allowed |
|---|---|---|---|---|---|
| Fail | — | — | — | — | None. Report the bug; stop. |
| Pass | Pass | (tested) | all pass | pass | "Post-hoc-informed internal validation after Study F: adding a burden/structure rescue to the de-leaked WHO rule raised ETH sensitivity by X [CI] with specificity loss within 0.03 under LOLO, including for unseen alleles; survives synonymous, RIF-R and structure-adjusted checks." External confirmation still required. |
| Pass | Pass | any | all pass | fail | Same, without the unseen-allele wording. |
| Pass | Pass | any | any FC1/FC2/FC4 fails | any | No signal claim. Report as a possible artefact, MDR co-selection or structure effect. |
| Pass | Fail | not tested | any | any | Null: "No rescue gain at the pre-set margins." Report descriptively; no new margins. |
| External run passes | — | — | — | — | Only then: "externally validated improvement over the catalogue rule in a research setting." Never a clinical claim. |

**Always:** no causal claims, no clinical claims, and no post-hoc margins. F's 0.804 at specificity 0.90 is never used as evidence.

---

## 12. Sources

Crossref checks are in `g_sources/crossref_checks.tsv`, `g_sources/g6/crossref_g6.tsv` and `g_sources/g6/more_checks.txt`.

**From v1 (all verified [C]):**
- McClish 1989
- Dodd & Pepe 2003
- Ma 2013
- Demler 2012
- Pepe 2013
- Varma & Simon 2006
- Roberts 2017
- Hastie et al. 2009
- Cameron, Gelbach & Miller 2008
- Lees 2018 (pyseer)
- Earle 2016
- Kulkarni 2025
- Walker 2022
- CRyPTIC 2022 and 2024
- Gröschel 2021
- Rosenthal 2017
- Olson 2022
- Nosek 2018

**New in v2:**
- Berger 1982, *Technometrics*, doi:10.1080/00401706.1982.10487790 [C]
- Dmitrienko & Tamhane 2007, *Pharm Stat*, doi:10.1002/pst.291 [C]
- Webb 2023, *CJE*, doi:10.1111/caje.12661 [C]
- Jumper 2021, doi:10.1038/s41586-021-03819-2 [C]
- Varadi, doi:10.1093/nar/gkab1061 [C]
- Vilchèze & Jacobs 2014, doi:10.1128/microbiolspec.MGM2-0014-2013 [C]
- Carter 2024, doi:10.1093/jacamr/dlae037 [C]
- Karmakar 2020, *Sci Rep*, doi:10.1038/s41598-020-58635-x [C]
- FARM (Tasmin 2026), doi:10.64898/2026.07.23.740359 [C]
- Green, Tasmin, Vargas & Farhat, *eLife* 2026, doi:10.7554/eLife.109450.2 [C, title-level]
- Tien 2013, *PLoS One*, doi:10.1371/journal.pone.0080635 [C] (max-ASA scale)
- UniProt P9WNF9 and AlphaFold AF-P9WNF9-F1 (API checked)

**UNVERIFIED:**
- Holm 1979 (no Crossref DOI)
- Tasmin & Green 2025 OpenReview cwi0o5rrVG
- WHO 2018 DST technical manual (ISBN 9789241514842)

No full text was opened this session.
