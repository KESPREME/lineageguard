# Cross-check of the Neon (High) critique of PLAN_v3 (prompt12)

Prepared 21 Nov 2026 (IST) by Grok. Source: `/workspace/gemini_ask/gemini_response12_neon.md` (Gemini chat https://gemini.google.com/app/15e78201c9656050). Neon was run at High; XHigh was not offered.

Tags: **ACCEPT** (adopt the fix), **PARTLY** (claim mixed or overstated; adopt a modified fix), **REJECT** (factually wrong or not a required change), **UNVERIFIABLE** (cannot be checked from our files or a reached source).

No sealed labels were opened. Nobody was contacted. No sign-up was made. No AL result exists yet. Unlisted variants remain U?, never N. Confirmatory test labels are not used for tuning.

DOI resolution: Crossref (`api.crossref.org`) and arXiv (`export.arxiv.org`), 21 Nov 2026, saved in `lit/neon12_doi_resolve.json`. DataCite-style `10.48550/arXiv.*` identifiers return 404 from Crossref; those papers were checked on arXiv instead.

---

## 0. Fabricated or mismatched citations

No Crossref-resolved DOI in the response was fabricated. Two citation problems remain.

| Neon citation | Tag | Evidence |
|---|---|---|
| BAIT (Ash et al. 2021), `arXiv:2106.15324` | **MISMATCH** | arXiv:2106.15324 is Beck, Sivasubramanian, Dani, Ramakrishnan and Iyer, “Effective Evaluation of Deep Active Learning on Image Classification Tasks,” not BAIT. BAIT is Ash, Goel, Krishnamurthy and Kakade, “Gone Fishing: Neural Active Learning with Fisher Embeddings,” **arXiv:2106.09675** (already in `refs.bib` as `ash2021bait`). The title and rationale Neon gave for BAIT are about the right paper; the identifier is wrong. |
| `10.48550/arXiv.*` (Houlsby, Sener, Tibshirani 2019, Su, Ash BADGE, Kirsch, Prabhu, Farquhar, de Mathelin, Kothawade, Angelopoulos, Farinhas) | **Not fabricated** | Crossref 404 is expected for DataCite arXiv DOIs. Every arXiv id was confirmed on export.arxiv.org, and the titles match Neon’s names. |
| Wei, Iyer and Bilmes 2015, “no DOI confirmed” | **ACCEPT** as a Crossref fact | The paper is real (PMLR 37:1954–1963, `https://proceedings.mlr.press/v37/wei15.html`), already in `refs.bib`. No Crossref DOI was found. |
| de Mathelin et al. 2022 listed as an arXiv preprint (`10.48550/arXiv.2103.03757`) | **PARTLY** | The arXiv record is real, but the paper is also ICLR 2022 (already recorded in `NEON_CROSSCHECK.md`). |
| Angelopoulos et al. “2024” for Conformal Risk Control (`10.48550/arXiv.2208.02814`) | **PARTLY** | The arXiv record exists (authors Angelopoulos, Bates, Fisch, Lei, Schuster). The arXiv comment line does not state ICLR 2024; treat the work as arXiv:2208.02814 unless a proceedings citation is checked separately. |
| Inda-Díaz et al., mBio 17(2):e03431-25 (2026), `10.1128/mbio.03431-25` | **ACCEPT** (paper real) | Crossref: volume 17, issue 2, issued 11 Feb 2026; nine authors starting Inda-Díaz, Johnning, Hessel. The abstract states that the method was combined with conformal prediction. It is patient-level AST plus clinical data, not WGS. |
| Corvelo Benz et al., J. Comput. Biol., `10.1177/15578666251396558` | **ACCEPT** (paper real) | Crossref: *Journal of Computational Biology* 33(1):19–35, issued 31 Dec 2025. Title matches: conformal prediction with knowledge graphs for AMR detection from MALDI-TOF spectra, not WGS. |

All other numbered DOIs in sections C and D resolved on Crossref to the titles and authors Neon gave, including TQS pages 7268–7277 (DOI 10.1109/CVPR46437.2021.00719), Rincent 2012 (10.1534/genetics.112.141473), Isidro 2015 (10.1007/s00122-014-2418-4), Feldgarden 2021 (10.1038/s41598-021-91456-0), Lees 2018 and 2020, Fannjiang 2022, Barber et al. 2023, Hartung and Knapp 2001, Yu 2025, Hicks 2019, Moradigaravand 2018, Sen 2009, Akdemir 2015, Ou 2019, BASS-GWAS, and CLUE’s arXiv:2010.08666.

---

## A. Gaps, math, and evaluation leaks

### A1. Heterogeneous committee breaks BALD semantics
**Tag: ACCEPT** (semantics and a lockable fix), not a reason to drop the committee.

Houlsby et al. 2011 (arXiv:1112.5745, title confirmed) define BALD as mutual information with parameters drawn from one posterior. PLAN_v3 §2.1–2.2 computes I(x) = H(p̄) − (1/M) Σ H(p_m) over “5 bootstrap LightGBM models plus 1 L2-logit.” That is a committee disagreement score, not a single-model posterior. Tree/logit disagreement can mix model-family mismatch with epistemic uncertainty. The score remains usable if it is named honestly.

Unstratified bootstrap omits about 1 − 1/e ≈ 36.8% of distinct rows. At n_target = 10 that is a real hit on scarce target labels. PLAN_v3 does not specify stratified resampling.

**Adopted in v4:** I(x) is computed on the five LightGBM bootstraps only, and is called BALD. The L2-logit stays in the predictive mean p̄ and in catalogue disagreement. Bootstrap is stratified by source versus target and by class. Entropy uses natural log (nats). After the existing min-max scaling of I to [0, 1] on the pool, the log base does not change relative weights.

### A2. Scale mismatch and missing γ / log base
**Tag: PARTLY.**

PLAN_v3 already min-max scales I(x) to [0, 1] on the pool each round, and d(x) = |p̄ − π_K| already lies in [0, 1]. The claim that raw BALD is “orders of magnitude smaller” and that the mechanism term will dominate is **REJECT**ed for the written plan. The log base was unspecified (**ACCEPT**). γ = 1 is only a default pending pseudo-target tuning (**ACCEPT** that this must stay locked and applied, or a dummy-tuned equivalent, with the same scaling rule for every arm).

### A3. AMRFinderPlus N-tier mismatch
**Tag: PARTLY.**

AMRFinderPlus is a resistance-determinant and point-mutation detector (Feldgarden et al. 2021, DOI verified; official wiki and `amrfinder -l` on database 2026-10-29.1). It is not a WHO-style bidirectional catalogue of confirmed-benign variants. PLAN_v3 already defines N operationally: no R⁺ determinant and no U? variant in a pre-specified candidate-locus list. So N is not “empty”; it is large once loci have been screened. Neon is right that if the candidate-locus list is thin, “no AMRFinderPlus hit” would be misread as N and would treat unlisted mechanisms as not associated.

The term 1(K ≠ U?) therefore fires on both R⁺ and this operational N, not “only on R⁺” unless N is left unused.

**Adopted in v4:** N is allowed only after the candidate-locus list for that drug has been screened for unlisted or ungraded non-synonymous variants (and for incomplete calls). “No hit” without that screen is U?, never N. Locus lists are frozen in week 2.

### A4. π_K is undefined
**Tag: PARTLY.**

PLAN_v3 §2.2 already defines π_K as P(R | K) estimated on source labels only, and forbids substituting target prevalence. What is not locked is pooled-by-tier versus locus-specific PPV. That choice is material.

**Adopted in v4:** default π_K is pooled by catalogue tier (one π_{R⁺} and one π_N) on source labels. A locus-specific PPV is a pre-declared sensitivity, never chosen on confirmatory test labels.

### A5. No exact batch formula; FL/D unconditioned; tree kernel unstated
**Tag: PARTLY / mostly already specified.**

PLAN_v3 §2.3 already gives F(S) = FL(S)/max(FL₁, ε_FL) + β D̃(S), with FL(S) = Σ_{j∈U} a_j max_{i ∈ S ∪ A_r} s_{ij} and D the incremental log-det after A_r. Similarity is s_ij = exp(−d_ij / σ) with σ the median pairwise *pool* distance. Test isolates are excluded from σ, Φ, filters, FL, CDmean, CLUE, and scaling (§3). So “no exact formula,” “FL not conditioned on L_t,” and “kernel unstated” are **REJECT**ed as readings of v3.

Two narrower points stand:

- D conditions on A_r, not on source labels L₀, so a variant already well contrasted in source can still look informative in the target pool. **ACCEPT** a v4 change: the existing D matrix also includes source isolates L₀ (projected into the same residual space).
- “Only if no reliable tree” still lacks a quantitative fallback rule. **ACCEPT** a pre-registered rule: use the released IQ-TREE tree, pruned to the pool; fall back to pangenome Jaccard only if core-alignment coverage on the unit is below a week-2 lock, or if the drug was pre-declared accessory-driven. The released species tree may have been inferred on a set that included eventual test isolates; that is a disclosed limitation, not an invitation to refit the tree on T.

### A6. Residualisation details, λ, and √carrier direction
**Tag: PARTLY.**

PLAN_v3 already residualises against k principal coordinates of the *pool* distance matrix, sets λ = 1 until pseudo-target tuning, and says “Scale columns by √(pool carrier count). Do not standardise rare columns to unit variance.” That is multiplication by √n_c, after residualisation, and is intended to avoid unit-variance rare columns. λ and the conditioning matrix are not unstated. Neon’s warning that √n_c can up-weight common, still-partly-confounded columns is a residual risk, not a missing formula. Dual-sample Woodbury form when p_unc > n is an implementation note, not a change of criterion.

### A7. Inconsistent W grid
**Tag: ACCEPT.**

{1, 5, 10} are constant per-sample weights; n_source / n_target is a changing total-mass ratio. “Smallest W” is not well defined across those units, and source pseudo-targets can differ in shift severity from the true target.

**Adopted in v4:** the locked primary grid is the constant per-sample set {1, 5, 10}. The equal-total-mass schedule is a named sensitivity, not mixed into the same “smallest W” choice. The selection criterion on pseudo-targets is otherwise unchanged. The same locked rule is applied to every arm.

### A8. Clonal / BioProject leakage
**Tag: PARTLY.**

The six-pair union of 14,508 assemblies is a measured figure from this box’s BV-BRC query (RESEARCH_v3_ADDENDUM). Outbreak near-duplicates across pool and test are a real risk on public collections. PLAN_v3 already uses a grouped 70/30 split “by within-clade single-linkage clusters, as in v2.” PLAN_v2 fixed the cutoff at the 5th percentile of the source-clade core-SNP distance distribution. That is already a cluster block, not a plain isolate-level random split. Whether that cutoff is as tight as 0–5 core SNPs, and whether BioProject IDs are available and used, was not re-measured here.

**Adopted in v4:** keep the v2 single-linkage block. If a BioProject or submitting-laboratory field is present without a sign-up, also block on it. Report a secondary unblocked split only as a sensitivity, never as the confirmatory split.

### A9. Transductive genotype leakage from T_test
**Tag: PARTLY.**

PLAN_v3 already excludes test isolates from σ, Φ, filters, FL, CDmean, CLUE clustering, and scaling bounds, and prunes the distance to U. **REJECT** the claim that the written plan lets the policy observe held-out test genotypes in those steps. **ACCEPT** the caution for any later step (Improvement-3 covariates, EPIG target distributions, tree inference). v4 states a single transductive boundary: T_test genotypes are excluded from every preprocessing and acquisition quantity, including Improvement-3 features. The released Yu tree may still have been inferred on a larger set; that limitation is disclosed and is not a licence to add T_test into Φ or σ.

### A10. Asymmetric tuning bias
**Tag: ACCEPT.**

Locking LICA’s W, γ, β, λ and k on source pseudo-targets while leaving CLUE, EPIG, CDmean and uncertainty+diversity at defaults would bias the comparison.

**Adopted in v4:** every arm with a hyperparameter is tuned on the same source pseudo-target protocol, then frozen. Arms with no hyperparameter stay as written.

### A11. nAUPRC-AULC and seed-variance pitfalls
**Tag: PARTLY.**

Budget-normalisation by B_max is already in PLAN_v3 (“trapezoid divided by B_max”). **REJECT** as a missing formula. **ACCEPT** that nAUPRC can be negative and must not be clipped to [0, 1], that (1 − π) is unstable if π is very high, and that ten seeds on one split are not independent confirmatory units (already why v3 moved inference to the pair). High-π pairs are flagged in the pair freeze, not dropped only after seeing confirmatory curves.

### A12. Improvement 1 (cold-start TypiClust / ProbCover)
**Tag: ACCEPT** the hazards; recast, do not drop a first-round ablation.

Round 0 is warm-source / cold-target, not a zero-label start. Dropping source BALD and disagreement at round 0 is a hypothesis. TypiClust typicality can prefer oversampled outbreak clones on BV-BRC. ProbCover’s δ must not be tuned on target labels.

**Adopted in v4:** a low-cost ablation A_r0 uses tree facility-location (or k-medoids) with a_j = 1 at round 0, then LICA thereafter. TypiClust and ProbCover are cited, not added as confirmatory arms.

### A13. Improvement 2 (CRC) — exchangeability and conditionality
**Tag: ACCEPT** the invalidity of standard CRC as it was phrased in the addendum.

Angelopoulos et al. (arXiv:2208.02814, read earlier) require exchangeable calibration and test points. Labels chosen by LICA are a feedback covariate shift (Fannjiang et al. 2022, DOI verified). Refitting and calibrating on the same acquired points is optimistic. The loss 1(Y=1, Ŷ=0) bounds an unconditional joint probability, not class-conditional FSR. The numerical example n_cal = 30, π = 0.20, 1/(n_R,cal+1) ≈ 0.14 is arithmetic, not a measurement on our pairs (**PARTLY** on the vacuity numbers). Phylogenetic dependence further weakens exchangeability.

**Adopted in v4:** standard CRC is **not** a formal guarantee on actively acquired labels. The 16-week primary report keeps empirical FSR at the already planned source-calibrated and prior-shift-adjusted thresholds (thresholds frozen before acquisition; never tuned on the confirmatory test set). A formal conformal guarantee is allowed only if a pre-declared, budget-charged i.i.d. (cluster-blocked) target calibration split is used, or if a feedback-weighted / non-exchangeable method (Fannjiang 2022; Farinhas et al., arXiv:2310.01262, arXiv comment ICLR 2024) is pre-specified. We do not claim clinical validation.

### A14. Improvement 3 (tree-aware covariates / residualisation)
**Tag: ACCEPT** the two-way risk and the need to split the ablation.

Phylogenetic PCs as covariates can encourage clade proxies (the confounding Yu et al. 2025 document). Residualising features can remove clade-restricted determinants. Those are different procedures. Lees et al. 2020 (DOI 10.1128/mBio.01344-20, Crossref verified; full text not re-read here) is a real pangenome-regression paper; Neon’s “sequence reweighting” wording is taken from Neon, not independently quoted from that paper in this pass.

**Adopted in v4:** a 3-way control on 2–3 representative pairs only: (a) baseline features, (b) phylogenetic PCs as covariates, (c) sequence-reweighting or residualisation, implemented from a source we have read before freeze. Not a full-grid extra arm.

### A15. Improvement 4 (random-effects summary)
**Tag: ACCEPT.**

K = 6–8 is small. Pairs that share a species share assemblies, trees, and often MDR patterns, so a standard random-effects model is not a set of independent trials.

**Adopted in v4:** primary inference stays at the pair. The secondary cross-pair summary is a forest plot with median and IQR, and, if an interval is reported, a Hartung–Knapp (or HKSJ) interval with an explicit shared-species warning (Hartung and Knapp 2001, DOI 10.1002/sim.1009, Crossref verified). DerSimonian–Laird Wald intervals are not the default.

### A16. Compute numbers
**Tag: PARTLY.**

14,508 × 7.28 s ≈ 29.3 h is correct for **one-at-a-time** 8-thread AMRFinderPlus, and the 7.28 s mean was measured on three E. coli assemblies (the 8-thread runs followed the 1-thread runs and may be slightly cache-favoured). Eight parallel 1-thread jobs at the measured 22.43 s/genome give about 11.3 h, which is the preferred box schedule in COMPUTE_PLATFORMS.md. Other species were not timed.

The 7,200–9,600 round count is **REJECT**ed as a reading of PLAN_v3. The v3 confirmatory matrix is 24 clade-units × 9 arms × 10 seeds × 10 rounds = 21,600 confirmatory rounds, plus 7,200 ablation rounds (28,800). Neon counted pairs × arms, not clade-units. At 9.34 s/round, 28,800 sequential rounds are about 75 h, or about 9.3 h wall if eight 1-core jobs run in parallel, before development work. The qualitative warning stands: time one real pair before locking extras, especially now that BIBM 2026’s 5 July 2026 deadline has passed (official CFP fetched).

---

## B. Enhancements (priority table)

| Neon priority | Tag | v4 action |
|---|---|---|
| 1. Cluster / BioProject-blocked split | **PARTLY** (already partly present) | Keep v2 single-linkage block; add BioProject/lab block when the field exists without a sign-up. Never drop the blocked confirmatory split. |
| 2. Lock equations and AMRFinderPlus N | **ACCEPT** (with A2–A6 caveats) | Tight wording in §2 of PLAN_v4; N only after locus screening. |
| 3. Transductive boundary, symmetric tuning, consistent W | **ACCEPT** | See A7, A9, A10. |
| 4. Drop or re-scope CRC | **ACCEPT** re-scope, not a silent drop of FSR reporting | Empirical FSR remains primary safety reporting. Formal CRC only with a valid calibration design. |
| 5. Recast cold start as FL / k-medoids ablation | **ACCEPT** | Ablation A_r0. No TypiClust/ProbCover confirmatory arm. |
| 6. Replace arms with StratCDmean and L2-logit BADGE | **PARTLY** | Do not grow the 9-arm confirmatory matrix. StratCDmean (Isidro et al. 2015, DOI verified; Neon’s “CDmean loses to stratified sampling” content claim is **UNVERIFIABLE** here, abstract not re-read this turn) may replace CDmean after the week-6 timing pilot, not add a tenth arm. L2-logit BADGE is cheap but was dropped in v3 as a mismatched neural baseline; it stays out of the confirmatory matrix unless the pilot has spare time, in which case it can replace a redundant arm, not join as an extra. BAIT is not added (and Neon’s arXiv id for it is wrong). |
| 7. Budget-normalised nAUPRC-AULC plus AUROC and Brier; checkpoints | **PARTLY** | Normalisation and those secondaries are already in v3. Add pre-registered checkpoints B = 20, 50, B_max and the “nAUPRC may be negative” note. |
| 8. Three-way tree-aware control on 2–3 pairs | **ACCEPT** | See A14. |
| 9. HKSJ / forest plot | **ACCEPT** | See A15. |
| 10. Drop BBSE sensitivity | **PARTLY** | Keep as an optional, named sensitivity if a pair looks like pure prevalence shift; first item to drop if time is tight. Not a confirmatory arm. Lineage shift is still expected to change p(x|y). |

---

## C. Missing research Neon asked us to cite or benchmark

Papers we already had in `refs.bib` or had already used as baselines: BADGE, BatchBALD, Wei 2015, SIMILAR, Core-Set, TQS, AADA, de Mathelin 2022, CDmean / Rincent 2012, Isidro 2015, Akdemir 2015, Ou 2019, Yu 2025, pyseer 2018, Hicks 2019, Moradigaravand 2018, BASS-GWAS, Houlsby 2011, CLUE, Sen 2009.

New, verified, and added to `refs.bib` this pass (metadata only unless noted):

- Lees et al. 2020, mBio, 10.1128/mBio.01344-20
- Farquhar, Gal and Rainforth 2021, ICLR (arXiv comment), arXiv:2101.11665
- Tibshirani, Barber, Candès and Ramdas 2019, arXiv:1904.06019
- Fannjiang et al. 2022, PNAS, 10.1073/pnas.2204569119
- Barber, Candès, Ramdas and Tibshirani 2023, Ann. Statist., 10.1214/23-AOS2276
- Farinhas, Zerva, Ulmer and Martins, arXiv:2310.01262 (arXiv comment: ICLR 2024)
- Corvelo Benz et al. 2025, J. Comput. Biol., 10.1177/15578666251396558
- Inda-Díaz et al. 2026, mBio 17(2), 10.1128/mbio.03431-25
- Hartung and Knapp 2001, Stat. Med., 10.1002/sim.1009

BAIT remains cited as arXiv:2106.09675, not 2106.15324. These papers are comparators or caveats, not automatic new confirmatory arms.

---

## D. Neon’s novelty table, checked

Neon’s component verdicts largely agree with `NOVELTY_FINAL.md` and do not licence the word “first.” Google Scholar and IEEE Xplore remain blocked, so Neon’s own “open repositories searched” list is not a substitute for K8.

| Component | Neon | Our tag | Note |
|---|---|---|---|
| Committee + BALD + locked W | Not novel | **ACCEPT** | Already C2 / not a novelty claim. |
| Mechanism-disagreement with frozen AMRFinderPlus, U? ≠ N | Partly novel | **ACCEPT** as a design claim (our C4/C5) | Weakened if N is used without locus screening (A3). |
| Tree facility location | Not novel as an algorithm; partly novel as a domain kernel | **ACCEPT** | Wei 2015, SIMILAR, CDmean/Isidro. |
| Residualised D-opt on catalogue-uncertain columns | Partly novel; Neon’s “strongest locus” | **PARTLY** | Agrees with our C3. Must beat CDmean and survive A4/B14. Do not rest this on BAIT-via-the-wrong-arXiv-id. |
| Full LICA synthesis | Partly novel; closest is BASS-GWAS | **ACCEPT** | Same as our bottom line. |
| Cold-start TypiClust/ProbCover | Not novel | **ACCEPT** | |
| CRC abstention | Not novel; plus invalid as specified | **ACCEPT** | Cite the two non-WGS conformal AMR papers so we do not overclaim conformal AMR. |
| Tree-aware ablation | Not novel | **ACCEPT** | A control, not a contribution. |
| Random-effects summary | Not novel | **ACCEPT** | |
| Competitor flag: no paper found that combines catalogue-disagreement acquisition, phylogenetic coverage, and residualised uncertain-variant D-opt for AMR phenotype prediction under lineage shift | **ACCEPT** the wording | Closest remains BASS-GWAS (DOI 10.64898/2026.08.26.747358, already read). Keep “not found in the literature we searched,” never “first.” Neon’s search list does not include a successful Google Scholar or IEEE Xplore pass. |

---

## E. Still unverified

- Google Scholar and IEEE Xplore (K8), retried 21 Nov 2026 and still unusable.
- AMRFinderPlus runtime on non-E. coli species, and 4-thread times (Kaggle’s core count).
- Whether the Yu released IQ-TREE trees were inferred including isolates that will fall in T_test.
- Whether BioProject or laboratory fields are populated in the Yu metadata for a blocked split.
- Colab free-tier CPU cores, RAM, and a guaranteed T4 (official FAQ does not publish them).
- The content claim that Isidro 2015 found CDmean inferior to stratified sampling (paper exists; abstract not re-read this turn).
- Lees et al. 2020 “sequence reweighting” details (DOI verified; full text not re-read this turn).
- ICLR/proceedings pagination for Angelopoulos CRC (arXiv verified).
- No confirmatory AL result exists, so no performance claim is made.
