# LineageGuard-AL — research plan v4

Prepared 21 Nov 2026 (IST) by Grok (research assistant). No AI is an author. Nobody was contacted. No data-access sign-up was made. No seal was touched. No AL result exists yet. Appendix notes mark unverified items.

Inputs: PLAN_v3.md, PLAN_v2.md, PROPOSAL_6_10_DELTA.md, USER_PROPOSAL.md, NEON_CROSSCHECK.md, NEON12_CROSSCHECK.md, NOVELTY_FINAL.md, RESEARCH_v3_ADDENDUM.md, COMPUTE_PLATFORMS.md, refs.bib, lit/, data/, pilot/. Neon (High) critique of PLAN_v2: `/workspace/gemini_ask/gemini_response11_neon.md`. Neon (High) critique of PLAN_v3: `/workspace/gemini_ask/gemini_response12_neon.md` (chat https://gemini.google.com/app/15e78201c9656050).

---

## Changelog v3 → v4

All changes come from the Neon (High) critique of PLAN_v3 (`NEON12_CROSSCHECK.md`), plus the already-verified items in `RESEARCH_v3_ADDENDUM.md` and `COMPUTE_PLATFORMS.md`. The v2 → v3 changelog remains in `PLAN_v3.md`, which is left unchanged.

1. Epistemic score: I(x) is BALD on the five LightGBM bootstraps only, with natural-log entropy. The L2-logit stays in the predictive mean p̄ and in catalogue disagreement d(x). The six-member mix is not called BALD. Bootstrap is stratified by source versus target and by class.
2. Operational N is assigned only after the drug's candidate-locus list has been screened. “No AMRFinderPlus hit” without that screen is U?, never N. AMRFinderPlus is treated as a resistance-determinant detector, not a WHO-style confirmed-benign catalogue.
3. Default π_K is pooled by catalogue tier on source labels. A locus-specific PPV is a pre-declared sensitivity, never chosen on confirmatory test labels.
4. The D-optimal matrix is also conditioned on source isolates L₀, not only on acquired target labels A_r.
5. Tree fallback is pre-registered: use the released IQ-TREE tree, pruned to the pool; fall back to pangenome Jaccard only if core-alignment coverage on the unit is below a week-2 lock, or if the drug was pre-declared accessory-driven. The released species tree may have been inferred on a set that included eventual test isolates; that limitation is disclosed and is not a licence to refit the tree on T.
6. The primary W grid is the constant per-sample set {1, 5, 10}. Equal-total-mass weighting is a named sensitivity, not mixed into the same “smallest W” rule.
7. The confirmatory split keeps the v2 within-clade single-linkage block and, when a BioProject or submitting-laboratory field is present without a sign-up, also blocks on it.
8. A single transductive boundary: T_test genotypes are excluded from every preprocessing and acquisition quantity, including the tree-aware control features.
9. Every arm with a hyperparameter is tuned on the same source pseudo-target protocol, then frozen.
10. nAUPRC may be negative and is not clipped to [0, 1]. High-π pairs are flagged at pair freeze. Pre-registered checkpoints are B = 20, 50 and B_max.
11. Cold-start ablation A_r0: round 0 uses facility-location or k-medoids with a_j = 1, then LICA thereafter. TypiClust and ProbCover are cited, not confirmatory arms. Round 0 is warm-source / cold-target.
12. Standard conformal risk control is not treated as a formal guarantee on actively acquired labels that are also used to refit. Empirical FSR remains the primary safety report. A formal conformal guarantee is allowed only with a pre-declared, budget-charged, cluster-blocked target calibration split, or with a pre-specified feedback-weighted / non-exchangeable method.
13. Tree-aware control is a 3-way comparison on 2–3 representative pairs only, not a full-grid arm.
14. Primary inference stays at the pair. A secondary cross-pair summary is a forest plot with median and IQR, and, if an interval is reported, a Hartung–Knapp (HKSJ) interval with a shared-species warning.
15. BBSE / label-shift correction is an optional sensitivity when a pair looks like a pure prevalence shift, and the first item to drop if time is tight. It is not a confirmatory arm and is not the default refit.
16. K1 analyses only isolates with a current public assembly, then re-applies eligibility. A pair is not failed solely because public assemblies cover less than 95% of the original Yu split.
17. Compute is updated from measured AMRFinderPlus and mid-size AL timings, and from official Colab and Kaggle limits. The box is the default platform. IEEE BIBM 2026 is off the venue list (main-track deadline 5 July 2026 has passed).
18. The 9-arm confirmatory matrix is not grown. StratCDmean may replace CDmean after the week-6 timing pilot; L2-logit BADGE and BAIT are not added as extra arms.

PLAN_v1.md, PLAN_v2.md and PLAN_v3.md are left unchanged.

---

## 0. One-paragraph summary

A genotype-to-phenotype AMR model trained on source lineages is deployed on a new lineage, and we can pay for B phenotypes there. Which isolates should be phenotyped so that target-lineage performance improves fastest? The method, LICA, adds a phylogenetically residualised D-optimal term over catalogue-uncertain and unlisted variants to uncertainty-weighted phylogenetic facility location. After two Neon reviews, the locked pieces before any confirmatory run are: a target-weighted update on a consistent W grid; an additive disagreement weight; a frozen AMRFinderPlus prior that never maps unlisted variants to N, and that assigns operational N only after locus screening; BALD computed on a homogeneous LightGBM committee; D conditioned on L₀ as well as A_r; and empirical FSR without a formal CRC claim on acquired labels. Evaluation is a pre-registered, pair-level comparison against strong baselines, including CLUE and CDmean, on 6–8 organism–drug pairs from the Yu, Wheeler and Barquist (2025) release, restricted to isolates with a current public assembly. The residualised contrast term is a narrow adaptation of existing optimal-design and ADA ideas. Its value is decided by ablations A4 and B14. This is a retrospective simulation, not a clinical study.

---

## 1. Research question and hypotheses

**RQ.** A model trained on source lineages is used on a new lineage. We can buy B phenotypes in that lineage. Which isolates should be phenotyped? Does targeting lineage–allele confounding help beyond uncertainty, diversity, and a standard ADA baseline?

**Pre-registered hypotheses** (confirmatory family; one-sided α = 0.05, Holm across H1–H4), tested on pair-level summaries of the primary endpoint:

- **H1 (efficiency).** LICA beats random target sampling.
- **H2 (strong tabular AL).** LICA beats margin sampling (Bahri et al. 2022).
- **H3 (ADA baseline).** LICA beats CLUE (Prabhu et al. 2021).
- **H4 (contrast and catalogue add value).** Full LICA beats LICA without the contrast term and without catalogue weighting (A1).
- **H5 (descriptive, not in the Holm family).** The H1 direction is positive in at least half of the confirmatory pairs (minimum 3 of 6).

None is a result. Each can fail, and a failure is reported as such.

**Intended contributions, if supported** (wording fixed in `NOVELTY_FINAL.md`):

1. A pre-registered, pair-level evaluation of AL for isolate-level AMR phenotype *prediction* under lineage shift, framed against BASS-GWAS (locus mapping) and against ADA methods developed in vision.
2. LICA, with the residualised contrast term, as a narrow adaptation of lineage-adjusted optimal design into prediction-oriented batch AL, restricted to catalogue-uncertain and unlisted variants. Value is tested by A4 and B14.
3. A frozen external three-state catalogue prior that never treats unlisted variants as neutral.
4. A TB ethionamide demonstration (post hoc, never confirmatory): labels needed to repair the documented L2 specificity failure.

---

## 2. Method: LICA, with the v4 repairs

### 2.1 Setting
- L₀: labelled source-clade isolates. Target clade c is split into pool U and test T (grouped 70/30, §4). y = 1 means resistant.
- Round r = 0 … R−1: labelled set L_r = L₀ ∪ A_r. Choose S_r ⊂ U \ A_r with |S_r| = b = 10 (the last batch may be shorter). B_max = min(100, ⌊0.35 |U|⌋). R = B_max / b.
- Committee: 5 stratified-bootstrap LightGBM models plus 1 L2-logit, fitted on L_r under the locked update rule (§2.5). Bootstrap is stratified by source versus target and by class. I(x) uses only the five LightGBM members and is called BALD. The L2-logit contributes to p̄ and to d(x); the six-member mix is not called BALD.
- Distance: patristic distance on the released IQ-TREE tree, pruned to the pool, is the default. Fall back to pangenome Jaccard only if core-alignment coverage on the unit is below a threshold locked in week 2, or if the drug was pre-declared accessory-driven. For a pre-specified accessory-driven drug, a composite core-patristic + pangenome-Jaccard kernel may be selected on source pseudo-targets. Pangenome Jaccard is a proxy and is not equivalent to phylogenetic distance. Similarity s_ij = exp(−d_ij / σ), σ = median pairwise *pool* distance. The released species tree may have been inferred on a set that included eventual test isolates; that limitation is disclosed. The tree is not refit on T.

### 2.2 Signals

**(a) Epistemic uncertainty.** I(x) = H(p̄_LGB) − (1/5) Σ_m H(p_m) over the five LightGBM members only (Houlsby et al. 2011). Entropy uses the natural log (nats). Min-max scaled to [0, 1] on the pool, once per round, then frozen. Marginal gains of F are never scaled. After that scaling, the log base does not change relative weights.

**(b) Three-state catalogue call** K(x) ∈ {R⁺, N, U?}, from the frozen primary catalogue (§2.4):
- R⁺: curated resistance-associated determinant for the drug.
- N: no R⁺ determinant and no U? variant in the candidate-locus list, assigned only after that list has been screened for unlisted or ungraded non-synonymous variants and incomplete calls. Without that screen, absence of an AMRFinderPlus hit is U?, never N. AMRFinderPlus is a resistance-determinant and point-mutation detector, not a WHO-style catalogue of confirmed-benign variants.
- U?: unlisted or ungraded non-synonymous variant, or an incomplete call, in a pre-specified candidate locus (or a mobile/accessory AMR-related gene passing the carrier floor). Unlisted variants are never mapped to N.

**(c) Rule–model disagreement**, only on graded isolates: d(x) = |p̄(x) − π_K(x)| for K ∈ {R⁺, N}, and d(x) = 0 for U?. Default π_K is P(R | K) pooled by catalogue tier (one π_{R⁺} and one π_N), estimated on source labels only. A locus-specific PPV is a pre-declared sensitivity, never chosen on confirmatory test labels. Target prevalence is never substituted for π_K.

**(d) Contrast vector.**
- V: U? variants in the candidate-locus list with ≥3 pool carriers, identical presence-absence patterns collapsed to one column, capped at the 200 most common.
- g_i ∈ {0,1}^|V|; Φ: k principal coordinates of the *pool* distance matrix (k default 10, chosen from {5, 10, 15} on pseudo-targets).
- Residualise z = (I − Φ(ΦᵀΦ)⁻¹Φᵀ) G. Scale columns by √(pool carrier count). Do not standardise rare columns to unit variance.
- w_i = max(p̄_i(1 − p̄_i), w_min), with w_min ∈ {0, 0.05, 1} chosen on pseudo-targets (default 0.05 until that run).
- If |V| < 3, D is off for that unit and A4/B14 are reported as inapplicable.

### 2.3 Batch objective

F(S) = FL(S) / max(FL₁, ε_FL) + β · D̃(S),

- FL(S) = Σ_{j∈U} a_j · max_{i ∈ S ∪ A_r} s_ij, with **additive** weights a_j = I(x_j) + γ · 1(K_j ≠ U?) · d(x_j). All parts are ≥ 0.
- FL₁ is the best singleton FL value this round, not the exact batch optimum.
- D(S) = log det(λI + Σ_{i ∈ L₀ ∪ A_r ∪ S} w_i z_i z_iᵀ) − log det(λI + Σ_{i ∈ L₀ ∪ A_r} w_i z_i z_iᵀ). Source isolates enter the same residual space as the pool (Φ is still estimated on the pool only).
- D₁ is the best singleton D value. If D₁ < ε_D, D̃(S) = 0 for the round. Otherwise D̃(S) = D(S) / max(D₁, ε_D).
- Fixed a priori until pseudo-target tuning says otherwise: β = 1, γ = 1, λ = 1, ε_FL and ε_D set to a small positive fraction of the median singleton (locked on pseudo-targets).

**Guarantee.** With nonnegative frozen weights, FL and D are monotone submodular, and so is F. Lazy greedy reaches ≥ (1−1/e) of that *round's* optimum (Nemhauser et al. 1978; Shamaiah et al. 2010). No adaptive-submodular guarantee is claimed across rounds.

**What D is for.** An allele that is almost a clade indicator is explained by Φ, so z ≈ 0. D is large when an allele varies *within* phylogenetic background. This recasts phylogenetic pairwise comparisons (Maddison 2000) and Ds-optimal design, and it is close in spirit to BASS-GWAS (Helekal et al. 2026) and CDmean (Rincent et al. 2012). It is not a causal estimator. The paper will say "association after phylogenetic adjustment".

### 2.4 Catalogues
- **Primary:** AMRFinderPlus, database version and commit hash frozen in week 2, applied to public assemblies (BV-BRC API, no login). CARD is a documented sensitivity.
- **Sensitivity:** source-derived, structure-corrected association grades on source labels only (solo-carrier equivalence bounds, pre-specified, not tuned on the target).
- **TB only:** WHO 2nd edition primary for the post-hoc arm, WHO 3rd edition as sensitivity, with the CRyPTIC circularity caveat.

### 2.5 Locked update rule
Retrain the committee each round on L₀ ∪ A_r with source weight 1 and target weight W.
- Primary grid: constant per-sample weights W ∈ {1, 5, 10}.
- Named sensitivity, not mixed into the same selection rule: the equal-total-mass schedule W = n_source / max(|A_r|, 1).
- Choose the *smallest* W in the primary grid such that, on source pseudo-target simulations, random acquisition at B = 100 (or that unit's B_max) raises nAUPRC by at least 0.03 over B = 0. If no W meets the gate, try the residual adapter Ŷ_T = Ŷ_S + Δ_T (L2 Δ on target labels, source log-odds as an offset) on the same simulations. If that also fails, drop the pair under K2.
- The chosen rule is frozen and applied to every arm, including competitors with a hyperparameter (§4.2).
- BBSE / EM label-shift correction (Lipton et al. 2018) is an optional sensitivity when a pair looks like a pure prevalence shift, and the first item to drop if time is tight. It is not the default refit: lineage shift is expected to change p(x | y), not only p(y).
- Feature filters (variance + χ² top-5,000) are refitted on the weighted labelled set only. Lineage-associated features are not removed because they are lineage-associated.

### 2.6 Complexity
FL gain is O(|U|) per candidate; D gain is O(|V|²) with a rank-one update. A synthetic mid-size round (n_source = 2,000, n_pool = 800, p = 5,000, b = 10) took 9.34 s on one core of this box (`COMPUTE_PLATFORMS.md`). CDmean and EPIG were not timed; 45 s/round remains an unmeasured planning risk, not a measurement.

---

## 3. Data and pair selection

Verified counts are unchanged from PLAN_v2 Appendix B (23,948 post-CheckM genomes; E. coli–cipro 4,576 of which 2,896 are BV-BRC; gyrA absent from the released E. coli core alignment). See `data/eligibility_table.txt` and `data/ecoli_cipro_bvbrc_subset.txt`.

**Eligibility for a target clade (frozen):**
1. ≥40 R and ≥40 S (unchanged).
2. N_pool = ⌊0.7 n⌋ ≥ 250 to use B_max = 100; otherwise B_max = min(100, ⌊0.35 N_pool⌋), and the unit is used only if B_max ≥ 40.
3. Grouped 70/30 pool/test by within-clade single-linkage clusters, as in v2 (cutoff: 5th percentile of the source-clade core-SNP distance distribution). If a BioProject or submitting-laboratory field is present without a sign-up, also block on it. A secondary unblocked split may be reported only as a sensitivity, never as the confirmatory split. Test isolates are excluded from every preprocessing and acquisition quantity, including σ, Φ, filters, FL, CDmean, CLUE clustering, scaling bounds, and the tree-aware control features (§4.1). The released Yu tree may still have been inferred on a larger set; that limitation is disclosed (§2.1, §4.2).
4. Mechanism prior buildable from public assemblies for 100% of analysed genomes (K1). E. coli remains restricted to the BV-BRC subset until assemblies for the 1,680 ENA genomes exist locally (they will not be requested from a sign-up service).

**This is a conditional evaluation** on target clades already known to be polymorphic. It is not a simulation of an emerging lineage whose resistance rate is unknown.

From the released table, 32 pairs have ≥3 eligible clades and 24 have ≥3 clades with pool ≥250. A ranked candidate list, spanning mechanism classes, is frozen in week 2 after K1:

| Rank | Provisional pair | Class | Eligible clades (pool ≥250, 70% of n) | Role |
|---|---|---|---|---|
| 1 | E. coli–ciprofloxacin, BV-BRC subset | FQ (QRDR + PMQR) | 3 (clade_2, clade_3, val; all pools ≥350) | Confirmatory, if K1 and K2 pass |
| 2 | K. pneumoniae–gentamicin | Aminoglycoside (AME / 16S) | 5 (clade_1–4, val; training pool 242 is under 250 so B_max is reduced or the unit is dropped) | Confirmatory |
| 3 | S. enterica–ciprofloxacin | FQ | 3; clade_1 pool ≈221 uses reduced B_max or is dropped | Confirmatory |
| 4 | K. pneumoniae–meropenem | Carbapenem | 5 (val pool 242 borderline) | Confirmatory if K1 |
| 5 | S. aureus–erythromycin | Macrolide, Gram-positive | 4 with pool ≥250 (val exhausts and is dropped) | Confirmatory if K1 / assemblies |
| 6 | S. pneumoniae–erythromycin or S. pneumoniae–penicillin (coin-flip, logged) | Macrolide or beta-lactam, Gram-positive | 4–5 with large pools | Confirmatory if K1 / assemblies |
| 7 | E. coli–ampicillin or S. enterica–ampicillin | Beta-lactam | 5 large clades | Add if week-6 timing allows |
| 8 | K. pneumoniae–tetracycline or S. enterica–tetracycline | Tetracycline | several large clades | Add if timing allows |
| Dev | A pair that is species-disjoint from the confirmatory set if K1 allows; otherwise drug-class-disjoint | — | — | Tuning only |

Assembly coverage, measured on the public BV-BRC genome API (no login; a record with genome_length ≥ 1 Mb counts as available), 21 Nov 2026 (`RESEARCH_v3_ADDENDUM.md`, `data/pair_assembly_availability_splits.tsv`):

| Provisional pair | Split n | With BV-BRC assembly | Fraction |
|---|---:|---:|---:|
| E. coli–ciprofloxacin | 4,576 | 2,896 | 0.633 |
| K. pneumoniae–gentamicin | 3,058 | 2,777 | 0.908 |
| S. enterica–ciprofloxacin | 3,580 | 3,230 | 0.902 |
| K. pneumoniae–meropenem | 2,668 | 2,435 | 0.913 |
| S. aureus–erythromycin | 2,500 | 2,255 | 0.902 |
| S. pneumoniae–erythromycin | 3,663 | 3,295 | 0.900 |
| S. pneumoniae–penicillin | 2,545 | 2,288 | 0.899 |
| E. coli–ampicillin | 3,416 | 2,830 | 0.829 |
| S. enterica–ampicillin | 3,844 | 3,467 | 0.902 |
| K. pneumoniae–tetracycline | 1,758 | 1,587 | 0.903 |
| S. enterica–tetracycline | 2,938 | 2,651 | 0.902 |

Analysis is restricted to IDs with a current public assembly, then the 40/40 and B_max rules are re-applied (K1). These counts are not themselves a recount of eligible clades with pool ≥ 250. Unique assemblies to annotate if the six confirmatory pairs use S. pneumoniae–erythromycin as pair 6: 14,508 (13,501 if pair 6 is penicillin). E. coli `amoxicillin_clavulanate` (0 / 1,680) is not interchangeable with `amoxicillin_clavulanic_acid` (2,870 / 2,870) and is not used as an AMRFinderPlus pair without another assembly source. All five candidate species have an AMRFinderPlus `--organism` token and point-mutation support in database 2026-10-29.1; *M. tuberculosis* does not. Sequence download must use `limit(10000)` or equivalent.

**TB arm** (secondary, post hoc): unchanged from v2 (CRyPTIC ETH, no INH/RIF seal).

---

## 4. Experimental design

### 4.1 Arms (identical splits, seeds, refit, update rule, hyperparameters)

| Code | Strategy | Source |
|---|---|---|
| B0 | Source-only, no acquisition (floor) | — |
| B1 | Random from U | — |
| B2 | Phylogeny-stratified random | — |
| B3 | Margin top-b | Bahri et al. 2022 |
| B6 | EPIG top-b (committee joint predictive; x* from U) | Bickford Smith et al. 2023 |
| B_CLUE | CLUE: uncertainty-weighted clustering in the pool feature space (PCoA + committee probabilities; no neural adversary) | Prabhu et al. 2021 |
| B_CD | One-shot targeted CDmean of size B_max on pool genotypes (GBLUP relationship), no AL loop | Rincent et al. 2012; Akdemir and Isidro-Sánchez 2019 |
| B14 | D-only: greedy on D(S) alone | design stand-in (Helekal et al. 2026, Atkinson et al. 2007) |
| **LICA** | §2.3 | this work |

Reference arms, not in Holm: R0 rule-only predictor (R⁺ → R, N → S, U? reported as uncertain, never S); source-only L2, LightGBM and RF classifiers. The residual adapter is a sensitivity refit, not a new acquisition arm. E1/E2 from v2 are dropped from the 16-week core.

Ablations (confirmatory units, secondary except A1 for H4):
- **A1:** no D and no catalogue weighting (H4).
- **A4:** no residualisation (z = g). Kill gate K6.
- **A_cat:** no catalogue weighting (γ = 0), D retained.
- **A_r0** (secondary): at round 0, tree facility-location or k-medoids with a_j = 1, then LICA thereafter. This tests whether source-trained I and d should be dropped at the first target batch. Round 0 is warm-source / cold-target, not a zero-label start. TypiClust and ProbCover are cited, not confirmatory arms.

Tree-aware control (2–3 representative pairs only, not a full-grid arm): (a) baseline features, (b) phylogenetic principal coordinates as covariates, (c) residualisation or sequence reweighting, implemented from a source that has been read before freeze. These procedures can hurt transfer in opposite ways (Yu et al. 2025; Lees et al. 2020 is cited; the reweighting implementation is locked only after that text is read).

After the week-6 timing pilot, StratCDmean may *replace* B_CD; it is not added as a tenth confirmatory arm. L2-logit BADGE and BAIT stay out of the confirmatory matrix.

### 4.2 Leakage controls (frozen)
1. Test genomes never enter the pool or any preprocessing or acquisition quantity, including σ, Φ, filters, FL, CDmean, CLUE clustering, scaling bounds, and the tree-aware control features.
2. The released Roary alignments and IQ-TREE trees were built on all genomes jointly (Yu et al. 2025). That transductive exposure is disclosed and is not repaired in 16 weeks. The tree is not refit on T.
3. Every arm with a hyperparameter, including LICA, CLUE, EPIG, CDmean and A_r0, is tuned on the same source-clade pseudo-target protocol and the development pair, then frozen. Arms with no hyperparameter stay as written. No retuning on confirmatory target-test labels.
4. The ceiling model (trained on L₀ ∪ all of U) is for gap-closure reporting and K2 only. It never informs strategy choice.
5. Code, config and data hashes are tagged `lgal-freeze1` before confirmatory runs.

### 4.3 Endpoints
- **Primary:** normalised AULC of nAUPRC on the target test set, nAUPRC = (AUPRC − π) / (1 − π), over {0, 10, …, B_max}, trapezoid divided by B_max, as the paired difference LICA − comparator. π is the test-set prevalence of that unit. nAUPRC can be negative and is not clipped to [0, 1]. If 1 − π is very small, the pair is flagged at freeze, not dropped only after seeing confirmatory curves. Pre-registered reporting checkpoints: B = 20, 50 and B_max.
- **Key secondary:** AUROC-AULC; empirical FSR at a source-calibrated threshold and at a Saerens prior-shift-adjusted threshold (both frozen before acquisition). Standard conformal risk control is **not** a formal guarantee on labels chosen by LICA and then used to refit (Angelopoulos et al., arXiv:2208.02814, assumes exchangeability; Fannjiang et al. 2022). A formal conformal statement is allowed only if a pre-declared, budget-charged, cluster-blocked target calibration split is used, or if a feedback-weighted / non-exchangeable method (Fannjiang et al. 2022; Farinhas et al., arXiv:2310.01262) is pre-specified. We do not claim clinical validation. Other secondaries: Brier and log-loss skill; ECE; MCC; balanced accuracy; labels to 50% gap closure and to the source-pool CV nAUPRC, censored at B_max.
- **Mechanistic secondary:** share of acquired isolates in within-sub-clade discordant pairs at a V allele; post-acquisition error on carriers of the top-20 V alleles.
- **Descriptive only:** relative AULC vs random. Not a success bar.
- Transfer (clade A → B) is deferred until after H1–H4 and is not in the core budget.

Rationale for nAUPRC: it is prevalence-comparable across units (chance is 0, perfect is 1). It is not a claim that AUPRC is generally better under imbalance (McDermott et al. 2024; Saito and Rehmsmeier 2015). FSR, not nAUPRC, answers the false-susceptible question. No clinical claim is made.

### 4.4 Statistics
- **Inferential unit:** organism–drug pair. Clades are nested inside pairs. Within a unit, average the 10 seeds first. Ten seeds on one split are not independent confirmatory units.
- **Global test:** hierarchical paired mixed model (random intercepts for pair and clade) or a pair-level cluster bootstrap (10,000 draws), pre-specified in the freeze file from the development-pair dry run. Per-pair point estimates and 95% intervals are always reported.
- **Secondary cross-pair summary:** a forest plot with median and IQR. If a pooled interval is reported, use a Hartung–Knapp (HKSJ) interval (Hartung and Knapp 2001) and state that pairs sharing a species are dependent. DerSimonian–Laird Wald intervals are not the default. K = 6–8 is small; this summary is descriptive support, not a substitute for the pair-level tests.
- **Multiplicity:** Holm across H1–H4 at α = 0.05, applied to the pair-level summaries.
- **MID:** 0.01 on the primary nAUPRC-AULC, declared now, used to interpret intervals. Power is estimated on the development pair before freeze. The 15–30% figure in the Neon critique of PLAN_v2 is not treated as a measured power.
- **Reporting:** all arms, all units, learning curves with seed bands, negative results as they fall. Munjal et al. 2022 and Lüth et al. 2023 cautions apply.

---

## 5. Compute, people, timeline, and platforms

Planning basis: 6 pairs, 24 clade-units, 9 arms, 10 seeds, 10 rounds, plus 3 core ablations and the A_r0 / tree-aware extras, plus development and pseudo-target runs. Confirmatory rounds: 24 × 9 × 10 × 10 = 21,600. Core ablations: 24 × 3 × 10 × 10 = 7,200. A_r0 and the 2–3-pair tree-aware control add a modest number of extra rounds, timed at week 6 before pairs 7–8 are considered.

AMRFinderPlus 4.2.7 / database 2026-10-29.1, measured on three ~5.4 Mb E. coli assemblies on this 8-core, 15.6 GiB, no-GPU box: mean 22.43 s/genome at 1 thread and 7.28 s/genome at 8 threads (`RESEARCH_v3_ADDENDUM.md`). A mid-size synthetic AL round was 9.34 s on one core (`COMPUTE_PLATFORMS.md`). Other species and 4-thread AMRFinderPlus times were not measured. 45 s/round remains an unmeasured planning risk.

Annotation of 14,508 unique assemblies (six-pair union with S. pneumoniae–erythromycin): about 11.3 h wall as eight parallel 1-thread jobs, or about 29.3 h if each genome is run one-at-a-time with 8 threads. The 8-way 1-thread schedule is the default.

| Block | Box, 8× 1-core jobs | Kaggle CPU or T4 x2 notebook (official 4 cores, 12 h sessions) | Colab free |
|---|---|---|---|
| Assumptions | Persistent 8-core machine, no GPU. AMRFinderPlus as 8 parallel 1-thread jobs. T4 unused for the as-written CPU committee. | Official 4 cores, 30 GB / 29 GB RAM, 12 h cap. AMRFinderPlus 1-thread time used (4-thread unmeasured). T4 assumed unused for the as-written pipeline. | Official: ≤12 h/session; cores, RAM and a guaranteed T4 are unpublished. **No wall-clock estimate.** |
| Annotation, 14,508 genomes | ≈ **11.3 h** | ≈ 22.6 h, **at least two sessions**, plus staging (20 GB `/kaggle/working` may not hold every FASTA at once; unverified) | Unestimated |
| AL confirmatory @ 9.34 s | ≈ **7.0 h** | ≈ 14.0 h, two sessions | Unestimated |
| AL core ablations @ 9.34 s | ≈ **2.3 h** | ≈ 4.7 h | Unestimated |
| Dev / pseudo-target, 40 core-h @ 12 s (not re-timed) | ≈ **5.0 h** | ≈ 10 h | Unestimated |
| **AL + annotation @ 9.34 s** | **≈ 25 h** | **≈ 51 h**, several sessions | Unestimated |
| Same AL at unmeasured 45 s/round | ≈ **50 h** AL + 11.3 h annotation ≈ **61 h** | About 2× those AL walls, plus 22.6 h annotation, many sessions | Unestimated |

**Platform verdict.** For the as-written CPU pipeline, this box is expected to be faster and more predictable than a free Colab or Kaggle T4 notebook: 8 cores versus 4, no 12 h cap, and AMRFinderPlus has no documented GPU mode. A T4 would matter only if the committee were rewritten to XGBoost with `device="cuda"` (current XGBoost docs require CUDA ≥ 12.9, unverified on these platforms). That speedup was not measured, and annotation would still be CPU-only. Do not treat a free T4 notebook as the faster default. Official sources: Colab FAQ and Kaggle notebook / GPU-usage pages, fetched 21 Nov 2026.

Pairs 7–8 are added only if a week-6 timing pilot, including A_r0 and the tree-aware control, shows the work finishing on this box without dropping core arms. If the pilot exceeds the budget, drop EPIG's Monte Carlo size first, then the optional BBSE sensitivity, then pair 6, never after freeze.

**People.** Student 1 (biology/data): provenance, labels, AMRFinderPlus, catalogues, lineage groups, R0, biological interpretation. Student 2 (AI/experiments): AL engine, update rule, baselines, statistics, plots. Both review splits, hypotheses, and the principal results.

**Timeline (16 weeks)**

| Wk | Deliverable | Gate |
|---|---|---|
| 1 | Environment; AMRFinderPlus runtime on non-E. coli species (E. coli already measured); BV-BRC downloads with `limit(10000)`; manual Google Scholar and IEEE Xplore search with exported records | K1, K8 |
| 2 | Novelty audit closed; go/no-go; pair freeze after assembly restriction and clade recount (6, or 8 if timing already clear); candidate-locus lists and N-screen rule frozen; development pair; tree-quality fallback lock | K8 |
| 3–4 | Assemblies + AMRFinderPlus; catalogues; QC (call rate ≥95% on assembled genomes). BioProject-blocked splits, B_max and the primary W grid frozen | K1 |
| 5–6 | Source-only and R0 baselines; update-rule selection on pseudo-targets; headroom gate; timing pilot | K2 |
| 7–8 | CLUE, EPIG, CDmean, LICA, B14, A_r0; unit tests (submodularity on toy sets); development-pair runs; power estimate; constants frozen | K4 |
| 9 | Freeze tag `lgal-freeze1`; pre-registration document | — |
| 10–11 | Confirmatory runs to B_max | — |
| 12 | Ablations A1, A4, A_cat, A_r0; tree-aware control on 2–3 pairs; TB arm (post hoc) | K6, K7 |
| 13 | Statistics and error analysis. An open-data cohort only if it needs no sign-up | — |
| 14–15 | Paper (IEEE, 5–6 pages) and thesis chapter; clean-environment rerun | — |
| 16 | Guide review; venue decision from the actual evidence | — |

---

## 6. Prior work and novelty

See `NOVELTY_FINAL.md` and `lit/NOVELTY_AUDIT_LOG.md`. Short form:

- ADA is the closest *problem class* (labelled source, unlabelled target, label budget under shift): CLUE, AADA, TQS, EADA, S3VAADA, LAMDA, SDM, de Mathelin et al. 2022. These are mainly deep vision methods. CLUE is the reproducible baseline here.
- BASS-GWAS (Helekal et al. 2026) is the closest *AMR phenotyping* method, aimed at locus discovery, not held-out-lineage prediction.
- Genomic-selection training-set design (Rincent 2012, 2017; Isidro 2015; Akdemir 2015, 2019, 2021; Fernández-González 2023; Chen 2024) is the closest *static design* literature. CDmean is the baseline.
- Combining uncertainty, diversity and rule disagreement is not novel (CLUE, Cluster-Margin, KAL, Nashaat 2018).
- Conformal prediction in AMR already exists on non-WGS modalities (Corvelo Benz et al. 2025, MALDI-TOF; Inda-Díaz et al. 2026, patient-level AST plus clinical data). Those papers are not WGS-to-AST active learning under lineage shift. Standard CRC is not claimed on actively acquired labels (Fannjiang et al. 2022; Farinhas et al. 2024).
- Google Scholar and IEEE Xplore remain unsearched (K8). No "first" claim is made.

---

## 7. Risks and kill criteria

| ID | Trigger | Action |
|---|---|---|
| K1 | After restricting the pair to isolates with a current public BV-BRC (or otherwise login-free) assembly, AMRFinderPlus cannot call the drug's point mutations, the call rate on assembled genomes is <95%, or runtime is >3 min/genome (measured mean 22.43 s at 1 thread on three E. coli assemblies; 3 min is a safety cap); or fewer than 6 pairs remain eligible after that restriction and a recount of the 40/40 and B_max rules | Replace by the next ranked pair; if fewer than 6 pairs remain, run those and declare it. Do not fail a pair solely because public assemblies cover <95% of the original Yu split (E. coli–cipro is 2,896 / 4,576; other candidates are about 90%) |
| K2 | On pseudo-targets, no locked update rule yields ≥0.03 nAUPRC gain of random at B_max over B = 0; or source-only nAUPRC is within 0.02 of the ceiling on ≥2 of a pair's clades | Drop the pair |
| K3 | Development-pair random gap closure at B_max is <20% | Lower MID interpretation, do not silently raise B after freeze |
| K4 | On the development pair, LICA ≤ random on mean Δ primary | Do not tune on confirmatory data. Report the negative result, or redesign once on the development pair and log it |
| K5 | A step would need a sealed INH/RIF outer label, an external sign-up, or a paid source | Forbidden; stop and ask the user |
| K6 | A4 ≥ LICA on the primary endpoint | Drop the confounding-specific method claim |
| K7 | B14 ≥ LICA on the primary endpoint | Drop the claim that the AL wrapper adds value beyond lineage-adjusted design |
| K8 | Week 1–2 Google Scholar / IEEE Xplore search finds AL or adaptive design for AMR phenotype *prediction* across lineages | Revise the question before implementation |

Other risks (disclosed): mixed AST standards; simulation ≠ lab; predictive association ≠ causation; transductive exposure through the released joint trees; conditional evaluation on polymorphic clades; phylogenetic dependence among pairs that share a species; empirical FSR without a formal CRC guarantee on acquired labels; Google Scholar and IEEE Xplore still unsearched (K8).

---

## 8. Hard rules
No invented citations, results, sizes or statistics. No tuning on test sets. No suppression of every lineage-associated feature. Unlisted variants are never neutral. No causal language for predictive associations. No clinical-validation claim. No seal is touched. No external sign-up. Nobody is contacted.

## 9. Venues
Bioinformatics Advances, BMC Bioinformatics, Microbiology Spectrum. The user prefers an IEEE paper of 5 pages (6 max). IEEE BIBM 2026 is not a live target: the official CFP (fetched 21 Nov 2026) set the full-paper deadline at 5 July 2026, with an 8-page IEEE 2-column limit including references, and that deadline has passed. A 2027 CFP, if any, was not fetched and is unverified. The venue is chosen in week 16 from the evidence.

## 10. Files
`PLAN_v1.md`, `PLAN_v2.md`, `PLAN_v3.md` (unchanged), this file, `NEON_CROSSCHECK.md`, `NEON12_CROSSCHECK.md`, `NOVELTY_FINAL.md`, `RESEARCH_v3_ADDENDUM.md`, `COMPUTE_PLATFORMS.md`, `lit/NOVELTY_AUDIT_LOG.md`, `refs.bib`, `USER_PROPOSAL.md`, `PROPOSAL_6_10_DELTA.md`, `data/`, `pilot/`, `/workspace/gemini_ask/gemini_response11_neon.md`, `/workspace/gemini_ask/gemini_response12_neon.md`.
