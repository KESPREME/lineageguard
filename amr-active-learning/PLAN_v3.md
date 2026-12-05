# LineageGuard-AL — research plan v3

Prepared 21 Nov 2026 (IST) by Grok (research assistant). No AI is an author. Nobody was contacted. No data-access sign-up was made. No seal was touched. No AL result exists yet. Appendix notes mark unverified items.

Inputs: PLAN_v2.md, PROPOSAL_6_10_DELTA.md, USER_PROPOSAL.md, NEON_CROSSCHECK.md, NOVELTY_FINAL.md, refs.bib, lit/, data/, pilot/timing_log.txt. Neon (High) critique: `/workspace/gemini_ask/gemini_response11_neon.md`.

---

## Changelog v2 → v3

All changes come from the Neon cross-check (`NEON_CROSSCHECK.md`). Tags in that file decide what was adopted.

1. Locked target-adaptation update: source weight 1, target weight W from a fixed grid, chosen on source pseudo-target simulations and the development pair. Residual adapter is a sensitivity arm. The same rule is used for every acquisition method.
2. Confirmatory set expanded to a ranked list of 6–8 organism–drug pairs spanning mechanism classes, subject to K1 and a pool-size rule. Inference moves to the pair level (hierarchical / cluster bootstrap). The 11-unit i.i.d. sign-flip is no longer the confirmatory test.
3. LICA weights: additive a_j = BALD + γ · 1(K ≠ U?) · |p̄ − π_K|. Normalisers are singleton maxima with a floor ε. If D₁ < ε_D, D is dropped for that round. Logistic weights in D are floor-protected.
4. D guards: candidate-locus U? only, carrier floor, identical patterns collapsed, √(carrier) column scaling kept (no unit-variance rare columns).
5. Primary catalogue is version-frozen AMRFinderPlus (CARD as sensitivity). Source-derived association grading is a sensitivity arm and, if used, is structure-corrected. Unlisted variants are never treated as neutral.
6. Primary endpoint is nAUPRC-AULC, with nAUPRC = (AUPRC − π) / (1 − π), over B = 0 to B_max. AUROC-AULC and FSR remain key secondaries. FSR is reported at a source threshold and a prior-shift-adjusted threshold.
7. B_max = min(100, ⌊0.35 N_pool⌋). The 0–200 window is dropped. Units that would use B = 100 must have N_pool ≥ 250.
8. Acquisition arms cut to 9; ablations to 3; seeds to 10. CLUE is the Active Domain Adaptation baseline. CDmean is the static design baseline. BADGE, BAIT, BALD, power-BALD, Coreset, TypiClust, VUS-carrier, Cluster-Margin and PARNAS are dropped from the run matrix (still cited where relevant).
9. Transfer experiment deferred until after H1–H4.
10. Composite core + pangenome-Jaccard distance is allowed for accessory-driven drugs, chosen on pseudo-targets. Jaccard is a proxy, not equivalent to phylogenetic distance.
11. The study is framed as a conditional evaluation on polymorphic target clades, not as clinical validation or as triage of a lineage with unknown label balance.
12. Compute re-estimated: about 140 core-h at the measured 12 s/round, about 400 core-h at a 45 s/round risk rate, for 6 pairs (24 units). Pairs 7–8 are added only if week-6 timing allows.

PLAN_v1.md and PLAN_v2.md are left unchanged.

---

## 0. One-paragraph summary

A genotype-to-phenotype AMR model trained on source lineages is deployed on a new lineage, and we can pay for B phenotypes there. Which isolates should be phenotyped so that target-lineage performance improves fastest? The method, LICA, adds a phylogenetically residualised D-optimal term over catalogue-uncertain and unlisted variants to uncertainty-weighted phylogenetic facility location. After the Neon review, three design gaps are closed before any confirmatory run: a locked target-weighted update rule, so acquired labels are not drowned by the source set; an additive disagreement weight, so a confidently wrong committee cannot wipe the mechanism signal; and a frozen external catalogue (AMRFinderPlus) as the primary prior, so unlisted variants are never called neutral and source confounding is not baked into R⁺. Evaluation is a pre-registered, pair-level comparison against strong baselines, including CLUE and CDmean, on 6–8 organism–drug pairs from the Yu, Wheeler and Barquist (2025) release, subject to a public-assembly gate. The residualised contrast term is a narrow adaptation of existing optimal-design and ADA ideas. Its value is decided by ablations A4 and B14. This is a retrospective simulation, not a clinical study.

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

## 2. Method: LICA, with the v3 repairs

### 2.1 Setting
- L₀: labelled source-clade isolates. Target clade c is split into pool U and test T (grouped 70/30, §4). y = 1 means resistant.
- Round r = 0 … R−1: labelled set L_r = L₀ ∪ A_r. Choose S_r ⊂ U \ A_r with |S_r| = b = 10 (the last batch may be shorter). B_max = min(100, ⌊0.35 |U|⌋). R = B_max / b.
- Committee: 5 bootstrap LightGBM models plus 1 L2-logit, fitted on L_r under the locked update rule (§2.5).
- Distance: patristic distance on the released IQ-TREE tree, pruned to U, is the default. For a pre-specified accessory-driven drug, a composite core-patristic + pangenome-Jaccard kernel may be selected on source pseudo-targets. Pangenome Jaccard is a proxy and is not equivalent to phylogenetic distance. Similarity s_ij = exp(−d_ij / σ), σ = median pairwise *pool* distance.

### 2.2 Signals

**(a) Epistemic uncertainty.** I(x) = H(p̄) − (1/M) Σ_m H(p_m), Houlsby et al. 2011. Min-max scaled to [0, 1] on the pool, once per round, then frozen. Marginal gains of F are never scaled.

**(b) Three-state catalogue call** K(x) ∈ {R⁺, N, U?}, from the frozen primary catalogue (§2.4):
- R⁺: curated resistance-associated determinant for the drug.
- N: no R⁺ determinant and no U? variant in the candidate-locus list.
- U?: unlisted or ungraded non-synonymous variant, or an incomplete call, in a pre-specified candidate locus (or a mobile/accessory AMR-related gene passing the carrier floor). Unlisted variants are never mapped to N.

**(c) Rule–model disagreement**, only on graded isolates: d(x) = |p̄(x) − π_K(x)| for K ∈ {R⁺, N}, and d(x) = 0 for U?. π_K is P(R | K) estimated on source labels only. Target prevalence is never substituted for π_K.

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
- D(S) = log det(λI + Σ_{i ∈ A_r ∪ S} w_i z_i z_iᵀ) − log det(λI + Σ_{i ∈ A_r} w_i z_i z_iᵀ).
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
- Grid: W ∈ {1, 5, 10, n_source / max(|A_r|, 1)}.
- Choose the *smallest* W such that, on source pseudo-target simulations, random acquisition at B = 100 (or that unit's B_max) raises nAUPRC by at least 0.03 over B = 0. If no W meets the gate, try the residual adapter Ŷ_T = Ŷ_S + Δ_T (L2 Δ on target labels, source log-odds as an offset) on the same simulations. If that also fails, drop the pair under K2.
- The chosen rule is frozen and applied to every arm.
- Feature filters (variance + χ² top-5,000) are refitted on the weighted labelled set only. Lineage-associated features are not removed because they are lineage-associated.

### 2.6 Complexity
FL gain is O(|U|) per candidate; D gain is O(|V|²) with a rank-one update. |U| is typically 250–800 and |V| ≤ 200, so a batch should take seconds. That timing is **not yet measured** for CDmean or EPIG.

---

## 3. Data and pair selection

Verified counts are unchanged from PLAN_v2 Appendix B (23,948 post-CheckM genomes; E. coli–cipro 4,576 of which 2,896 are BV-BRC; gyrA absent from the released E. coli core alignment). See `data/eligibility_table.txt` and `data/ecoli_cipro_bvbrc_subset.txt`.

**Eligibility for a target clade (frozen):**
1. ≥40 R and ≥40 S (unchanged).
2. N_pool = ⌊0.7 n⌋ ≥ 250 to use B_max = 100; otherwise B_max = min(100, ⌊0.35 N_pool⌋), and the unit is used only if B_max ≥ 40.
3. Grouped 70/30 pool/test by within-clade single-linkage clusters, as in v2. Test isolates are excluded from σ, Φ, filters, FL, CDmean, CLUE clustering, and scaling bounds.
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

Assembly coverage for S. aureus, S. pneumoniae, K. pneumoniae and S. enterica is **unverified** except that the BV-BRC API worked for one E. coli genome. K1 decides.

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

### 4.2 Leakage controls (frozen)
1. Test genomes never enter the pool or any unsupervised step listed in §3.
2. The released Roary alignments and IQ-TREE trees were built on all genomes jointly (Yu et al. 2025). That transductive exposure is disclosed and is not repaired in 16 weeks.
3. Hyperparameters and W are tuned only on source-clade pseudo-target simulations and the development pair, then frozen. No retuning on confirmatory target-test labels.
4. The ceiling model (trained on L₀ ∪ all of U) is for gap-closure reporting and K2 only. It never informs strategy choice.
5. Code, config and data hashes are tagged `lgal-freeze1` before confirmatory runs.

### 4.3 Endpoints
- **Primary:** normalised AULC of nAUPRC on the target test set, nAUPRC = (AUPRC − π) / (1 − π), over {0, 10, …, B_max}, trapezoid divided by B_max, as the paired difference LICA − comparator. π is the test-set prevalence of that unit.
- **Key secondary:** AUROC-AULC; FSR at a source-calibrated threshold and at a Saerens prior-shift-adjusted threshold (both frozen before acquisition; coverage reported if any reject option is used); Brier and log-loss skill; ECE; MCC; balanced accuracy; labels to 50% gap closure and to the source-pool CV nAUPRC, censored at B_max.
- **Mechanistic secondary:** share of acquired isolates in within-sub-clade discordant pairs at a V allele; post-acquisition error on carriers of the top-20 V alleles.
- **Descriptive only:** relative AULC vs random. Not a success bar.
- Transfer (clade A → B) is deferred until after H1–H4 and is not in the core budget.

Rationale for nAUPRC: it is prevalence-comparable across units (chance is 0, perfect is 1). It is not a claim that AUPRC is generally better under imbalance (McDermott et al. 2024; Saito and Rehmsmeier 2015). FSR, not nAUPRC, answers the false-susceptible question. No clinical claim is made.

### 4.4 Statistics
- **Inferential unit:** organism–drug pair. Clades are nested inside pairs. Within a unit, average the 10 seeds first.
- **Global test:** hierarchical paired mixed model (random intercepts for pair and clade) or a pair-level cluster bootstrap (10,000 draws), pre-specified in the freeze file from the development-pair dry run. Per-pair point estimates and 95% intervals are always reported.
- **Multiplicity:** Holm across H1–H4 at α = 0.05, applied to the pair-level summaries.
- **MID:** 0.01 on the primary nAUPRC-AULC, declared now, used to interpret intervals. Power is estimated on the development pair before freeze. The 15–30% figure in the Neon critique is not treated as a measured power.
- **Reporting:** all arms, all units, learning curves with seed bands, negative results as they fall. Munjal et al. 2022 and Lüth et al. 2023 cautions apply.

---

## 5. Compute, people, timeline

Planning basis: 6 pairs, 24 clade-units, 9 arms, 10 seeds, 10 rounds, plus 3 ablations, plus development and pseudo-target runs.

| Block | Optimistic (12 s/round, measured E. coli committee+acquisition) | Risk (45 s/round, unmeasured EPIG/CDmean or larger matrices) |
|---|---|---|
| Confirmatory | 72 core-h | 270 core-h |
| Ablations | 24 core-h | 90 core-h |
| Pseudo-target + development | 40 core-h | 40 core-h |
| **Total** | **≈ 140 core-h** | **≈ 400 core-h** |

AMRFinderPlus runtime and other-species assembly download remain **unverified** (K1, week 1). Pairs 7–8 are added only if a week-6 timing pilot shows the risk total staying under 400 core-h. If the pilot exceeds that, drop EPIG's Monte Carlo size first, then drop pair 6, never after freeze.

**People.** Student 1 (biology/data): provenance, labels, AMRFinderPlus, catalogues, lineage groups, R0, biological interpretation. Student 2 (AI/experiments): AL engine, update rule, baselines, statistics, plots. Both review splits, hypotheses, and the principal results.

**Timeline (16 weeks)**

| Wk | Deliverable | Gate |
|---|---|---|
| 1 | Environment; AMRFinderPlus organism list and 20-genome runtime; BV-BRC download script; manual Google Scholar and IEEE Xplore search with exported records | K1, K8 |
| 2 | Novelty audit closed; go/no-go; pair freeze (6, or 8 if K1 already clear); candidate loci; development pair | K8 |
| 3–4 | Assemblies + AMRFinderPlus; catalogues; QC (call rate ≥95%). Tasks, splits, B_max and W grid frozen | K1 |
| 5–6 | Source-only and R0 baselines; update-rule selection on pseudo-targets; headroom gate; timing pilot | K2 |
| 7–8 | CLUE, EPIG, CDmean, LICA, B14; unit tests (submodularity on toy sets); development-pair runs; power estimate; constants frozen | K4 |
| 9 | Freeze tag `lgal-freeze1`; pre-registration document | — |
| 10–11 | Confirmatory runs to B_max | — |
| 12 | Ablations A1, A4, A_cat; TB arm (post hoc) | K6, K7 |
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
- Google Scholar and IEEE Xplore remain unsearched (K8). No "first" claim is made.

---

## 7. Risks and kill criteria

| ID | Trigger | Action |
|---|---|---|
| K1 | AMRFinderPlus cannot call the drug's point mutations, call rate <95%, or runtime >3 min/genome; or public assemblies cover <95% of the pair | Replace by the next ranked pair; if fewer than 6 pairs remain, run those and declare it |
| K2 | On pseudo-targets, no locked update rule yields ≥0.03 nAUPRC gain of random at B_max over B = 0; or source-only nAUPRC is within 0.02 of the ceiling on ≥2 of a pair's clades | Drop the pair |
| K3 | Development-pair random gap closure at B_max is <20% | Lower MID interpretation, do not silently raise B after freeze |
| K4 | On the development pair, LICA ≤ random on mean Δ primary | Do not tune on confirmatory data. Report the negative result, or redesign once on the development pair and log it |
| K5 | A step would need a sealed INH/RIF outer label, an external sign-up, or a paid source | Forbidden; stop and ask the user |
| K6 | A4 ≥ LICA on the primary endpoint | Drop the confounding-specific method claim |
| K7 | B14 ≥ LICA on the primary endpoint | Drop the claim that the AL wrapper adds value beyond lineage-adjusted design |
| K8 | Week 1–2 Google Scholar / IEEE Xplore search finds AL or adaptive design for AMR phenotype *prediction* across lineages | Revise the question before implementation |

Other risks (disclosed): mixed AST standards; simulation ≠ lab; predictive association ≠ causation; transductive exposure through the released joint trees; conditional evaluation on polymorphic clades; assembly coverage outside E. coli BV-BRC unverified.

---

## 8. Hard rules
No invented citations, results, sizes or statistics. No tuning on test sets. No suppression of every lineage-associated feature. Unlisted variants are never neutral. No causal language for predictive associations. No clinical-validation claim. No seal is touched. No external sign-up. Nobody is contacted.

## 9. Venues
Bioinformatics Advances, BMC Bioinformatics, Microbiology Spectrum, IEEE BIBM. The user prefers an IEEE paper of 5 pages (6 max). BIBM page limits and 2027 deadlines remain **unverified**. The venue is chosen in week 16 from the evidence.

## 10. Files
`PLAN_v1.md`, `PLAN_v2.md` (unchanged), this file, `NEON_CROSSCHECK.md`, `NOVELTY_FINAL.md`, `lit/NOVELTY_AUDIT_LOG.md`, `refs.bib`, `USER_PROPOSAL.md`, `PROPOSAL_6_10_DELTA.md`, `data/`, `pilot/`, `/workspace/gemini_ask/gemini_response11_neon.md`.
