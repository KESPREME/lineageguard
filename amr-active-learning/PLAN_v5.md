# LineageGuard-AL — research plan v5

Prepared 25 Nov 2026 (IST, Asia/Calcutta) by Grok (research assistant). No AI is an author. Nobody was contacted. No data-access sign-up was made. No seal was touched. No Canvas or Page was written. No AL result exists yet. Appendix notes mark judgements and rejected changes.

Inputs: PLAN_v4.md (left unchanged), PLAN_v3.md, PLAN_v2.md, NEON14_CROSSCHECK.md, NEON12_CROSSCHECK.md, NEON_CROSSCHECK.md, NOVELTY_FINAL.md, RESEARCH_v3_ADDENDUM.md, COMPUTE_PLATFORMS.md, refs.bib, lit/, data/, pilot/. Neon (High) review of PLAN_v4: `/workspace/gemini_ask/gemini_response14_neon.md` (chat https://gemini.google.com/app/96af0503bd531e04).

Working title: *LineageGuard-AL: Phylogeny- and Catalogue-Guided Active Learning for Whole-Genome AMR Phenotype Prediction Under Lineage Shift*.

---

## Changelog v4 → v5

All accepted changes come from the Neon (High) review of PLAN_v4, after the arithmetic and file cross-check in `NEON14_CROSSCHECK.md`. Rejected readings and contradictory wording are recorded in Appendix A. PLAN_v4 is left unchanged.

1. **Objective.** The residualised D-optimal term D(S) is removed from the core LICA objective and from the confirmatory arm matrix. LICA v5 is a single monotone-submodular facility-location function with node weights a_j = (1−γ) ũ_j + γ d̃_j + ε_0, ε_0 = 0.05. ũ is rank-normalised EPIG on the five LightGBM members. d̃ is rank-normalised three-state catalogue disagreement. For U? isolates, d̃_j = ũ_j; unlisted variants are never treated as N. γ ∈ {0.25, 0.50, 0.75}, default 0.50, is the only LICA scalar, tuned on source-LOCO and the development pair, then frozen. Lazy greedy keeps the per-round (1−1/e) guarantee of Nemhauser, Wolsey and Fisher (1978). An optional LICA+D arm, if run, is labelled non-confirmatory.
2. **Round 0.** Set ũ_j = 0, so a_j = γ d̃_j + ε_0 (coverage plus catalogue disagreement). Ablation A_r0 uses pure coverage a_j = 1 at round 0, then LICA v5 from round 1. Neon's alternative floor (1−γ)·0.5 is not used (Appendix A).
3. **Distances.** The default acquisition distance is pool-only Mash or pool-only core-SNP Hamming on U, excluding T. Pruned IQ-TREE patristic distance is a week-1–2 Spearman agreement check on the development pair, not the default. The released Yu Roary / core-SNP alignment and species tree may still have been built jointly; that limitation is disclosed. The phrase “zero-leakage” is not used.
4. **Features.** Three sparse `uint8` blocks, filters fitted on L_0 ∪ A_r only: (i) a protected AMRFinderPlus gene and point-mutation block that is never dropped by global χ²; (ii) the top-2,500 pangenome presence/absence columns; (iii) the top-2,500 core-SNP sites. Lineage-associated features are not suppressed merely because they are lineage-associated.
5. **Shared learner.** W = n_S / m_0 with m_0 ∈ {25, 50, 100} replaces the primary grid W ∈ {1, 5, 10}. Small-leaf LightGBM defaults: `min_child_samples = 5`, `min_sum_hessian_in_leaf = 0.5`, `max_depth = 5`, `num_leaves = 15`, `colsample_bytree = 0.5`, `reg_lambda = 5.0`, `learning_rate = 0.05`, `n_estimators = 200`. Joint weighted retrain is compared with an `init_score` residual adapter on source-LOCO random and margin only; the winner is locked for every arm. `min_child_samples` may be chosen from {3, 5, 10} in that same lock. The six-member mix is not called a Bayesian ensemble. EPIG uses the five LightGBM members only.
6. **Arms.** Nine confirmatory arms: source-only, random, phylogeny-stratified random, margin, EPIG, CLUE, TypiClust-Phylo, Sequential CDmean, LICA v5. One-shot CDmean of size B_max and D-only (B14) leave the confirmatory matrix. Core ablations: A1 (γ = 0), A2 (no facility location), A_r0.
7. **Statistics.** The confirmatory Holm family has two one-sided hypotheses at α = 0.05: H1 LICA v5 vs random (threshold 0.025), H2 LICA v5 vs margin (threshold 0.05). CLUE, EPIG, TypiClust-Phylo, Sequential CDmean and A1 are pre-specified key secondaries with point estimates and 95% CIs, not hidden. The primary inferential model is a mixed-effects model on seed-averaged clade-unit differences, plus pair-level sign count and a Hartung–Knapp CI. This shrinks the Holm family for robustness; it is not an admission that v4’s mixed model was already powerless (Appendix A).
8. **Pair rules, source data only.** Median source-LOCO zero-shot AUROC ∈ [0.58, 0.88] and nAUPRC ∈ [0.15, 0.85]; oracle gap (within-clade CV minus zero-shot nAUPRC) ≥ 0.10; random at B = 50 raises nAUPRC by ≥ 0.03 under the locked update rule (K2). At least four species, at most two pairs per species, ranked by headroom after diversity. Eight pairs if the week-1–2 AMRFinderPlus benchmark projects the unique-assembly union under 35 h, otherwise six. *E. coli*–ciprofloxacin is not fixed as rank 1 or as the pilot pair; it must pass the same screen.
9. **Primary endpoint.** nAUPRC-AULC over B ∈ {0, 10, 20, 30, 40, 50}, trapezoid divided by 50, unclipped. Eligible clades satisfy N_pool ≥ 150 so that B_max ≥ 50 and every clade shares this horizon. Key secondaries: full-budget nAUPRC-AULC, AUROC-AULC (0–50), Brier-AULC (0–50), empirical FSR at frozen source thresholds (checkpoints B = 20, 50, B_max). Formal conformal risk control stays out of the 16-week core (already the v4 stance).
10. **Split rule.** The v4 BioProject block is kept and completed: if BioProject is ≥ 80% populated and no single project exceeds 60% of the clade, the 70/30 U/T split is blocked on connected components of (within-clade single-linkage cluster) OR (same BioProject); otherwise split by genetic clusters and report exact BioProject overlap between U and T.
11. **CRyPTIC ETH** remains post hoc and unsealed, and is scheduled only in weeks 15–16 if the core finishes early.
12. **Pilot.** A 1–2 week source-LOCO go/no-go pilot precedes confirmatory work (section 5). One logged design iteration is allowed on the development pair before the week-9 freeze if the AL-signal go rule fails. Confirmatory target labels are not used.

---

## 0. One-paragraph summary

A genotype-to-phenotype AMR model trained on source lineages is deployed on a new lineage, and we can pay for B phenotypes there. Which isolates should be phenotyped so that target-lineage performance improves fastest in the first 50 labels? The method, LICA v5, is phylogenetic facility location with rank-normalised EPIG and rank-normalised three-state catalogue disagreement, under a shared small-sample, target-weighted update. Unlisted variants stay U?, never N. Evaluation is a pre-registered, pair-level comparison against strong baselines — random, margin, EPIG, CLUE, TypiClust-Phylo and Sequential CDmean — on 6 or 8 organism–drug pairs from the Yu, Wheeler and Barquist (2025) release, restricted to isolates with a current public assembly, after a source-only headroom screen. The residualised contrast term of Plans v2–v4 is no longer part of the confirmatory method; if it is run, it is exploratory. This is a retrospective simulation, not a clinical study. No causal or clinical-validation claim is made.

---

## 1. Research question and hypotheses

**RQ.** A model trained on source lineages is used on a new lineage. We can buy B phenotypes in that lineage. Which isolates should be phenotyped? Does phylogeny- and catalogue-guided batch acquisition improve early-budget predictive ranking relative to random sampling and to margin sampling?

**Confirmatory Holm family** (one-sided α = 0.05), tested on pair-level summaries of the primary endpoint (nAUPRC-AULC over B ∈ {0, 10, …, 50}):

- **H1 (efficiency).** LICA v5 beats random target sampling (B1). Holm’s first threshold is 0.025.
- **H2 (strong tabular AL).** LICA v5 beats margin sampling (Bahri et al. 2022). Holm’s second threshold is 0.05.

**Pre-specified key secondaries** (not in the Holm family; all reported with point estimates and 95% CIs; none may be omitted):

- LICA v5 versus CLUE (Prabhu et al. 2021).
- LICA v5 versus EPIG alone (Bickford Smith et al. 2023).
- LICA v5 versus TypiClust-Phylo (Hacohen et al. 2022).
- LICA v5 versus Sequential CDmean (Rincent et al. 2012; Akdemir and Isidro-Sánchez 2019).
- LICA v5 versus A1 (γ = 0, catalogue disagreement off).
- Descriptive consistency: the H1 direction is positive in at least half of the confirmatory pairs (minimum 3 of 6, or 4 of 8).

None is a result. Each can fail, and a failure is reported as such. A clean win on H1 with a tie or a small win on H2, plus complete ablations, is a publishable pre-registered outcome. It is not an excuse to drop H2 after seeing the results.

**Intended contributions, if supported** (wording constraints in §6):

1. A pre-registered, pair-level evaluation of active learning for isolate-level AMR phenotype *prediction* under held-out lineage shift, framed against BASS-GWAS (locus mapping), against ADA methods developed in vision, against genomic-selection design, and against Kutlu et al. 2026 (MALDI-TOF AMR AL under cross-site shift).
2. LICA v5, a domain-specific synthesis of phylogenetic facility location, prediction-oriented uncertainty (EPIG), and a frozen three-state catalogue prior that never treats unlisted variants as neutral. This is not sold as a new general AL algorithm and not as a novel optimal-design criterion.
3. A leakage-resistant, source-only pair screen and a shared transfer-adapted learner, so that a positive or a negative result can be read honestly.

---

## 2. Method: LICA v5

### 2.1 Setting

- L_0: labelled source-clade isolates. Target clade c is split into pool U and test T (grouped 70/30, §4). y = 1 means resistant.
- Round r = 0 … R−1: labelled set L_r = L_0 ∪ A_r. Choose S_r ⊂ U \ A_r with |S_r| = b = 10 (the last batch may be shorter). B_max = min(100, ⌊0.35 |U|⌋). A clade is eligible only if N_pool ≥ 150, which implies B_max ≥ 50. The primary horizon stops at B = 50; later labels, if acquired, feed secondary full-budget AULC.
- Committee: 5 stratified-bootstrap LightGBM models plus 1 L2-logit, fitted on L_r under the locked update rule (§2.5). Bootstrap is stratified by source versus target and by class. EPIG and the uncertainty part of a_j use only the five LightGBM members. The L2-logit contributes to p̄ and to d(x). The six-member mix is not called a Bayesian ensemble and is not called BALD.
- Distance: primary d_ij is a pool-only Mash/Jaccard distance on public assemblies of U, or a pool-only pairwise core-SNP Hamming distance on U’s rows. T is excluded from the distance matrix, from σ, and from every other acquisition quantity. On the development pair, Spearman ρ is computed between these pool-only distances and pruned Yu IQ-TREE patristic distances on U, and a dev-pair AULC sensitivity may compare the two kernels. The released species tree and Roary/core alignment may have been inferred on a set that included eventual test isolates; that limitation is disclosed. The tree is not refit on T. Similarity s_ij = exp(−d_ij / σ), σ = median pairwise *pool* distance.

### 2.2 Signals

**(a) Rank-normalised EPIG.** For each unlabelled pool isolate x_j, u_j is the ensemble EPIG of Bickford Smith et al. (2023) computed on the five LightGBM members, with unlabelled pool points as the predictive targets x_*. Then ũ_j = rank(u_j) / |U| ∈ (0, 1]. Percentile ranks are used instead of min-max scaling. If EPIG is undefined for a point, that point’s ũ_j is left at the coverage floor only (via ε_0) and the event is logged; no ad hoc fill-in is invented after seeing test results.

**(b) Three-state catalogue call** K(x) ∈ {R⁺, N, U?}, from the frozen primary catalogue (§2.4):

- R⁺: curated resistance-associated determinant for the drug.
- N: no R⁺ determinant and no U? variant in the candidate-locus list, assigned only after that list has been screened for unlisted or ungraded non-synonymous variants and incomplete calls. Without that screen, absence of an AMRFinderPlus hit is U?, never N. AMRFinderPlus is a resistance-determinant and point-mutation detector, not a WHO-style catalogue of confirmed-benign variants.
- U?: unlisted or ungraded non-synonymous variant, or an incomplete call, in a pre-specified candidate locus (or a mobile/accessory AMR-related gene passing the carrier floor). Unlisted variants are never mapped to N.

**(c) Rank-normalised three-state disagreement.**

- For graded isolates (K_j ∈ {R⁺, N} after locus screening): raw d_j = |p̄_j − π_{K_j}|, where π_K is source-only P(R | K) pooled by catalogue tier. d̃_j is the percentile rank of d_j among graded pool isolates. If fewer than 10 graded pool isolates exist, set d̃_j = 0 for graded isolates in that round and log the event.
- For U? isolates: never treat as N. Set d̃_j = ũ_j.
- Default π_K is estimated on source labels only. A locus-specific PPV is a pre-declared sensitivity, never chosen on confirmatory test labels. Target prevalence is never substituted for π_K.

**(d) Coverage floor.** ε_0 = 0.05, so a_j > 0 even if ũ and d̃ tie at zero.

The residualised contrast vector V, the D-optimal term D(S), and min-max-scaled BALD are not part of LICA v5. They appear only in the optional exploratory arm (Appendix A).

### 2.3 Batch objective

    F_LICA-v5(S) = Σ_{j ∈ U} a_j max_{i ∈ S ∪ A_r} s_ij  −  Σ_{j ∈ U} a_j max_{i ∈ A_r} s_ij

with a_j frozen at the start of the round:

    a_j = (1 − γ) ũ_j + γ d̃_j + ε_0,    ε_0 = 0.05,    γ ∈ {0.25, 0.50, 0.75} (default 0.50).

At round 0, |A_0| = 0 and ũ_j is set to 0, so a_j = γ d̃_j + ε_0. From round 1, ũ_j is the rank-normalised EPIG defined above.

**Guarantee.** With nonnegative frozen a_j and s_ij ≥ 0, F is monotone submodular. Lazy greedy reaches at least (1 − 1/e) of that *round’s* optimum (Nemhauser et al. 1978; Wei, Iyer and Bilmes 2015). No adaptive-submodular guarantee is claimed across rounds.

γ is the only LICA hyperparameter. It is chosen on source-LOCO and the development pair, then frozen for all confirmatory units. It is not retuned on confirmatory target-test labels, and it is not chosen to favour LICA over random or margin after those arms have been scored on confirmatory data.

### 2.4 Catalogues

- **Primary:** AMRFinderPlus 4.2.7, database version `2026-10-29.1` and commit hash frozen in week 2, applied to public assemblies (BV-BRC API, no login). CARD is a documented sensitivity.
- **Sensitivity:** source-derived, structure-corrected association grades on source labels only (solo-carrier equivalence bounds, pre-specified, not tuned on the target).
- **TB only, weeks 15–16 if the core finishes early:** WHO 2nd edition primary for the post-hoc arm, WHO 3rd edition as sensitivity, with the CRyPTIC circularity caveat. This arm is never confirmatory. No INH/RIF seal is touched.

### 2.5 Locked update rule (shared by every arm)

Retrain the committee each round on L_0 ∪ A_r with source weight 1 and target weight

    W = n_S / m_0,    m_0 ∈ {25, 50, 100}.

This makes the target-loss share α_r = |A_r| / (|A_r| + m_0), independent of n_S. The figures 16.7% at B = 10, 50% at B = 50 and 66.7% at B = 100, for m_0 = 50, are algebraic consequences of that formula, not measurements.

**Shared small-sample LightGBM defaults**, applied to every arm unless the freeze file records a different value chosen from the pre-declared grid:

- `min_child_samples = 5` (never the library default 20)
- `min_sum_hessian_in_leaf = 0.5`
- `max_depth = 5`, `num_leaves = 15`
- `colsample_bytree = 0.5`, `reg_lambda = 5.0`
- `learning_rate = 0.05`, `n_estimators = 200` (source-only early stopping or a fixed 200 trees, locked for determinism)

**Two update families**, compared on source-LOCO pseudo-targets using random (B1) and margin (B3) only:

1. Joint weighted retrain with W = n_S / m_0.
2. Frozen source log-odds as `init_score = f_S(x)`, plus a regularised target LightGBM residual (`max_depth = 3`, `min_child_samples = 5`, `reg_lambda = 10.0`, `n_estimators = 50`) and a prior-centred L2-logit min_w ℓ_T(w) + (λ/2) ‖w − w_S‖².

Lock the family, the m_0 value, and `min_child_samples` ∈ {3, 5, 10} that achieve the higher source-LOCO random gain at B = 50, subject to K2. The locked rule is applied identically to all nine confirmatory arms and to the core ablations. LICA is not present in this tuning loop. The tag is `lgal-freeze1`.

The equal-total-mass schedule W = n_S / max(|A_r|, 1) from PLAN_v4 is a named sensitivity only, not mixed into the same selection rule, because at B = 10 it puts half of the loss on ten target labels.

BBSE / EM label-shift correction (Lipton et al. 2018; Saerens et al. 2002) remains an optional sensitivity when a pair looks like a pure prevalence shift, and the first item to drop if time is tight. It is not the default: lineage shift is expected to change p(x | y), not only p(y).

Feature filters (weighted variance + weighted χ²) are refitted on L_0 ∪ A_r only, separately for the pangenome and core-SNP blocks, each capped at 2,500 columns. The AMRFinderPlus block is never filtered out. Lineage-associated features are not removed because they are lineage-associated.

### 2.6 Complexity and memory

Facility-location gain is O(|U|) per candidate; lazy greedy is expected to take well under one second per round on this box after the distance matrix is built. CDmean and EPIG were not re-timed in this pass; 45 s/round remains an unmeasured planning risk, not a measurement. A synthetic mid-size round in PLAN_v4 (n_source = 2,000, n_pool = 800, p = 5,000, b = 10) took 9.34 s on one core (`COMPUTE_PLATFORMS.md`).

SNP and pangenome matrices are stored as `scipy.sparse.csc_matrix` with `uint8` encoding. A dense float64 materialisation of the unfiltered *E. coli* core-SNP matrix at 320,302 sites × 4,576 labelled genomes is 11,725,615,616 bytes (11.73 GB, 10.92 GiB) and must not be built. Analysis of *E. coli*–ciprofloxacin is still restricted to IDs with a current public assembly (2,896 as of 21 Nov 2026). Peak RSS is benchmarked in week 1–2 and concurrency is capped if per-worker RSS exceeds 2.5 GiB.

---

## 3. Data and pair selection

Verified counts are unchanged from PLAN_v4 / PLAN_v2 Appendix B (23,948 post-CheckM genomes; *E. coli*–cipro 4,576 of which 2,896 are BV-BRC; *gyrA* absent from the released *E. coli* core alignment). See `data/eligibility_table.txt` and `data/ecoli_cipro_bvbrc_subset.txt`.

**Eligibility for a target clade (frozen, count and assembly checks only; no headroom peek at T):**

1. ≥40 R and ≥40 S (unchanged).
2. N_pool = ⌊0.7 n⌋ ≥ 150, so that B_max = min(100, ⌊0.35 N_pool⌋) ≥ 50 and the primary 0–50 horizon is shared. (PLAN_v4’s 250-pool rule for a full B_max = 100 is no longer required for eligibility, because the primary endpoint stops at 50.)
3. Grouped 70/30 pool/test by within-clade single-linkage clusters (cutoff: 5th percentile of the source-clade core-SNP distance distribution). BioProject rule: if a BioProject or submitting-laboratory field is present without a sign-up, is ≥ 80% populated, and no single project exceeds 60% of the clade, also block on BioProject (connected components of cluster OR same BioProject). Otherwise split strictly by genetic clusters and report exact BioProject overlap between U and T. A secondary unblocked split may be reported only as a sensitivity, never as the confirmatory split. Test isolates are excluded from every preprocessing and acquisition quantity, including σ, filters, facility location, CDmean, CLUE clustering, TypiClust, Mash/SNP distances, scaling or ranks, and any tree-aware control features. The released Yu tree and Roary alignment may still have been inferred on a larger set; that limitation is disclosed (§2.1, §4.2).
4. Mechanism prior buildable from public assemblies for 100% of analysed genomes (K1). *E. coli* remains restricted to the BV-BRC subset until assemblies for the 1,680 ENA genomes exist locally (they will not be requested from a sign-up service).

**This is a conditional evaluation** on target clades already known to be polymorphic. It is not a simulation of an emerging lineage whose resistance rate is unknown.

**Source-LOCO pair screen** (source clades only; confirmatory U and T are not inspected for these quantities):

1. Median source-LOCO zero-shot transfer AUROC ∈ [0.58, 0.88] **and** nAUPRC ∈ [0.15, 0.85].
2. Headroom: median source-LOCO oracle gap (within-clade CV nAUPRC minus zero-shot nAUPRC) ≥ 0.10.
3. K2: on source-LOCO pseudo-targets, random sampling at B = 50 with the locked shared update rule raises nAUPRC by ≥ 0.03 over B = 0.
4. Selection: rank pairs that pass K1, the count rules, and the three gates first by species and drug-class diversity (at least four species, at most two pairs per species), then by descending oracle gap. Lock **8 pairs** if the week-1–2 AMRFinderPlus timing projects the unique-assembly union under 35 h wall; otherwise lock **6 pairs**.

**Provisional candidates** (not a frozen rank list). PLAN_v4’s table is retained as the starting pool, not as a pre-committed order. *E. coli*–ciprofloxacin is not fixed as rank 1. Once AMRFinderPlus *gyrA*/*parC* point mutations sit in the protected feature block, that pair may sit near a zero-shot ceiling and fail the headroom gate; that is a prediction to be tested on source-LOCO, not a result.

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

Analysis is restricted to IDs with a current public assembly, then the 40/40 and N_pool rules are re-applied (K1). These counts are not themselves a recount of eligible clades with pool ≥ 150. Unique assemblies to annotate if six confirmatory pairs use *S. pneumoniae*–erythromycin as a member: 14,508 (13,501 if that member is penicillin), as computed in PLAN_v4; the union for an 8-pair set is not pre-computed here and will be counted after the screen. *E. coli* `amoxicillin_clavulanate` (0 / 1,680) is not interchangeable with `amoxicillin_clavulanic_acid` (2,870 / 2,870) and is not used as an AMRFinderPlus pair without another assembly source. All five candidate species have an AMRFinderPlus `--organism` token and point-mutation support in database 2026-10-29.1; *M. tuberculosis* does not. Sequence download must use `limit(10000)` or equivalent.

**Development pair.** Species-disjoint from the confirmatory set if K1 allows; otherwise drug-class-disjoint. Chosen from the week-1 source-LOCO screen. Pilot candidates for that screen: *E. coli*–ciprofloxacin, *K. pneumoniae*–gentamicin, *S. aureus*–erythromycin. The development pair is excluded from confirmatory inference.

**TB arm** (secondary, post hoc, weeks 15–16 only if the core finishes early): unchanged in substance from v2 (CRyPTIC ETH, no INH/RIF seal).

---

## 4. Experimental design

### 4.1 Arms (identical splits, seeds, refit, update rule, hyperparameters)

| Code | Strategy | Source | Change vs v4 |
|---|---|---|---|
| B0 | Source-only, no acquisition (floor) | — | Kept |
| B1 | Random from U | — | Kept; primary H1 comparator |
| B2 | Phylogeny-stratified random | — | Kept |
| B3 | Margin top-b | Bahri et al. 2022 | Kept; primary H2 comparator |
| B4 | EPIG top-b (five LightGBM members; x* from U) | Bickford Smith et al. 2023 | Kept (was B6) |
| B5 | CLUE: uncertainty-weighted clustering in the pool feature space (PCoA + committee probabilities; no neural adversary) | Prabhu et al. 2021 | Kept (was B_CLUE) |
| B6 | TypiClust-Phylo: low-budget density/typicality clustering in pool-only genetic space | Hacohen et al. 2022 | New confirmatory arm; replaces B14 |
| B7 | Sequential CDmean: greedy batch genomic-selection design on the pool GRM | Rincent et al. 2012; Akdemir and Isidro-Sánchez 2019 | Replaces one-shot B_CD of size B_max |
| **LICA v5** | §2.3 | this work | D(S) removed |

Reference arms, not in Holm: R0 rule-only predictor (R⁺ → R, N → S, U? reported as uncertain, never S); source-only L2, LightGBM and RF classifiers. E1/E2 from v2 remain out of the 16-week core. L2-logit BADGE and BAIT stay out of the confirmatory matrix.

Core ablations (confirmatory units, week 12; pre-committed table schema; none may be omitted):

- **A1:** γ = 0 (facility location + EPIG only). Key secondary for the value of catalogue disagreement.
- **A2:** EPIG + d(x) top-b greedy, no facility location. Isolates the value of phylogenetic batch diversity.
- **A_r0:** at round 0, a_j = 1 (pure coverage), then LICA v5 from round 1.

Optional post-core exploratory arm, explicitly labelled non-confirmatory: LICA v5 + D(S), and a no-residualisation check, only if time remains in week 12. These do not enter H1, H2, or the primary table.

Tree-aware control (2–3 representative pairs only, not a full-grid arm): (a) baseline features, (b) phylogenetic principal coordinates as covariates, (c) residualisation or sequence reweighting, implemented from a source that has been read before freeze. These procedures can hurt transfer in opposite ways (Yu et al. 2025; Lees et al. 2020 is cited; the reweighting implementation is locked only after that text is read).

### 4.2 Leakage controls (frozen)

1. Test genomes never enter the pool or any preprocessing or acquisition quantity, including σ, filters, facility location, CDmean, CLUE clustering, TypiClust, Mash/SNP distances, ranks, and the tree-aware control features. A Week-1 unit test asserts `set(T_ids).isdisjoint(feature_selector_ids)` and `set(T_ids).isdisjoint(pool_distance_ids)`.
2. The released Roary alignments and IQ-TREE trees were built on all genomes jointly (Yu et al. 2025). That transductive exposure is disclosed and is not fully repaired in 16 weeks. Pool-only distances remove acquisition-time use of T, not upstream alignment transductivity. The tree is not refit on T.
3. Every arm with a hyperparameter, including LICA (γ), CLUE, EPIG, CDmean, TypiClust and A_r0, is tuned on the same source-clade pseudo-target protocol and the development pair, then frozen. The shared learner (m_0, `min_child_samples`, update family) is tuned on B1 and B3 only. Arms with no hyperparameter stay as written. No retuning on confirmatory target-test labels.
4. The ceiling or within-clade oracle model is for gap-closure reporting and the source-LOCO headroom gate only. It never informs confirmatory strategy choice.
5. Code, config and data hashes are tagged `lgal-freeze1` before confirmatory runs. Ten deterministic seeds are fixed in the config; results always average all ten. Seeds are not confirmatory units and are not expanded after seeing p-values.

### 4.3 Endpoints

- **Primary:** normalised AULC of nAUPRC on the target test set, nAUPRC = (AUPRC − π) / (1 − π), over B ∈ {0, 10, 20, 30, 40, 50}, trapezoid divided by 50, as the paired difference LICA v5 − comparator. π is the test-set prevalence of that unit. nAUPRC can be negative and is not clipped to [0, 1]. If 1 − π is very small, the pair is flagged at freeze, not dropped only after seeing confirmatory curves.
- **Key secondaries:** full-budget nAUPRC-AULC (0–B_max); AUROC-AULC (0–50); Brier-AULC (0–50); empirical false-susceptible rate (FSR) at pre-frozen source thresholds, checkpoints B = 20, 50 and B_max.
- **Descriptive only:** relative AULC versus random. Not a success bar.
- Transfer (clade A → B) is deferred until after H1–H2 and is not in the core budget.

Rationale for nAUPRC: it is prevalence-comparable across units (chance is 0, perfect is 1). It is not a claim that AUPRC is generally better under imbalance (McDermott et al. 2024; Saito and Rehmsmeier 2015). FSR, not nAUPRC, answers the false-susceptible question. No clinical claim is made. Formal conformal risk control is not claimed on actively acquired labels that are also used to refit (Fannjiang et al. 2022; Angelopoulos et al., ICLR 2024).

### 4.4 Statistics

- **Inferential unit for Holm:** organism–drug pair. Within a unit, average the 10 seeds first.
- **Primary inferential model:** hierarchical linear mixed-effects model on seed-averaged clade-unit differences Δ_{p,c} = LICA_{p,c} − Comp_{p,c} (clade-units nested in pair p, with random intercepts for species and pair; Kenward–Roger or Satterthwaite degrees of freedom), locked in the freeze file from the development-pair dry run. Per-pair point estimates and 95% intervals are always reported.
- **Pair-level descriptive consistency:** all 6 or 8 pair means, a paired sign count, and, if a pooled interval is reported, a Hartung–Knapp (HKSJ) interval (Hartung and Knapp 2001), stating that pairs sharing a species are dependent. DerSimonian–Laird Wald intervals are not the default. K = 6–8 is small; this summary is descriptive support, not a substitute for the tests in the Holm family.
- **Multiplicity:** Holm across H1–H2 only, one-sided α = 0.05. Key secondaries are not in this family and are not silently promoted into it.
- **MID:** 0.01 on the primary nAUPRC-AULC, declared now, used to interpret intervals. Power is estimated on the development pair before freeze. Neon’s probability figures (Appendix B) are judgements, not measured power.
- **Reporting:** all arms, all units, all core ablations, learning curves with seed bands, negative results as they fall. Munjal et al. 2022 and Lüth et al. 2023 cautions apply. The table schema is pre-committed (nine arms, three core ablations).

### 4.5 Questionable-research-practice guardrails

1. **No post-hoc pair pruning.** All exclusions (K1, K2, headroom) happen on source-LOCO and assembly/count checks before touching confirmatory T. Every frozen confirmatory pair stays in the main table.
2. **No metric or budget-window shopping.** The primary endpoint is locked at freeze: nAUPRC-AULC over 0–50. Switching to 0–100, AUROC, Brier or F1 after seeing confirmatory curves is forbidden.
3. **No asymmetric tuning.** Shared learner settings are locked on B1 and B3 source-LOCO curves before LICA is scored on those same curves for the lock, and the same refit code path is used for all nine arms.
4. **No seed cherry-picking or post-hoc seed expansion.** Ten deterministic seeds are fixed in the config; all ten are averaged.
5. **No silent HARKing.** H1 and H2 keep their pre-registered status in headings and captions. Lucky secondary checkpoints are not promoted to primary.
6. **No ablation hiding.** A1, A2 and A_r0 are always reported. A null ablation is an honest mechanistic finding.
7. **No indirect use of T in preprocessing.** Enforced by the unit test in §4.2.
8. **Supervisor pressure.** A pre-registered, leakage-free benchmark with mixed or negative confirmatory results is reportable. This bot does not contact Dr. Singh or anyone else. Student authors may, if they choose, show the supervisor the pre-registration and these guardrails before week 9.

---

## 5. Compute, people, timeline, platforms, and the week-1–2 pilot

Planning basis, after pair freeze: 6 or 8 pairs, about 24–32 clade-units, 9 arms, 10 seeds, primary rounds through B = 50 (5 acquisition rounds after B = 0; further rounds to B_max are secondary). A 6-pair, 24-clade, 9-arm, 10-seed, 5-round primary grid is 24 × 9 × 10 × 5 = 10,800 confirmatory acquisition rounds, plus B0 evaluations, plus core ablations, plus A_r0 / tree-aware extras, plus development and pseudo-target runs. These products assume 24 clade-units and 5 acquisition rounds; they will be recomputed after the screen, not treated as measured wall-clock.

AMRFinderPlus 4.2.7 / database 2026-10-29.1, measured on three ~5.4 Mb *E. coli* assemblies on this 8-core, 15.6 GiB, no-GPU box: mean 22.43 s/genome at 1 thread and 7.28 s/genome at 8 threads (`RESEARCH_v3_ADDENDUM.md`). Other species and 4-thread times were not measured. Annotation of 14,508 unique assemblies (six-pair union with *S. pneumoniae*–erythromycin): about 11.3 h wall as eight parallel 1-thread jobs (`COMPUTE_PLATFORMS.md`). The 8-way 1-thread schedule is the default. The 35 h annotation gate for 8 versus 6 pairs is a projected wall-clock from this benchmark, not a new measurement.

**Platform verdict** is unchanged from PLAN_v4 / `COMPUTE_PLATFORMS.md`: for the as-written CPU pipeline, this box is expected to be faster and more predictable than a free Colab or Kaggle T4 notebook. A T4 would matter only if the committee were rewritten; that speedup was not measured. Official sources: Colab FAQ and Kaggle notebook / GPU-usage pages, fetched 21 Nov 2026.

**People.** Student 1 (biology/data): provenance, labels, AMRFinderPlus, catalogues, lineage groups, R0, biological interpretation. Student 2 (AI/experiments): AL engine, update rule, baselines, statistics, plots. Both review splits, hypotheses, and the principal results.

### 5.1 Minimal 1–2 week go/no-go pilot

Zero confirmatory target labels are used. The pilot runs on source-LOCO pseudo-targets plus a 25-genome multi-species AMRFinderPlus timing benchmark.

**Days 1–2 (plumbing, RAM and headroom).**

1. Benchmark AMRFinderPlus 4.2.7 on 5 assemblies per candidate species (25 genomes) for per-species runtimes.
2. Audit BioProject completeness on candidate pairs.
3. Run a source-LOCO zero-shot versus within-clade CV headroom screen, using the sparse three-block feature set, on the BV-BRC *E. coli*–ciprofloxacin subset and on at least one non-fluoroquinolone candidate among *K. pneumoniae*–gentamicin and *S. aureus*–erythromycin.
4. Choose the development / pilot pair as the highest-headroom pair that passes AUROC ∈ [0.58, 0.88] and oracle gap ≥ 0.10, preferably species-disjoint from the likely confirmatory set. If *E. coli*–ciprofloxacin is at a zero-shot ceiling, it is not used as the pilot pair.

**Days 3–10 (mini-AL on source-LOCO only).**

- Units: 3 source clades held out one-by-one as pseudo-targets, each split 70/30 into U′ and T′ by single-linkage clusters.
- Arms: B0, B1 random, B3 margin, B6 TypiClust-Phylo, LICA v5, plus the m_0 and residual-adapter grid on B1 and B3 only.
- Seeds and budget: 5 seeds, batch 10, rounds 0–5 (B ∈ {0, 10, 20, 30, 40, 50}). Neon’s “about 300 rounds” is 3 clades × 4 acquiring arms × 5 seeds × 5 rounds; B0 has no acquisition, and the m_0 / adapter grid is additional. The “≈ 20–40 min” wall-clock is Neon’s planning judgement, not a measurement on this grid.
- Logged endpoints: primary nAUPRC-AULC (0–50), AUROC-AULC (0–50), Brier-AULC (0–50), peak worker RSS, wall time per round, and Spearman ρ between pruned IQ-TREE and pool-only Mash/SNP distances.

**Pre-declared go / pivot / stop rules.**

1. **Engineering go:** peak worker RSS ≤ 2.5 GiB, round runtime ≤ 10 s per core, projected full 6-to-8-pair annotation plus AL wall time ≤ 40 h. If this fails: optimise sparse storage or worker count before week 3.
2. **Learning-curve go (K2):** the locked shared update rule gives random a ≥ +0.03 nAUPRC gain at B = 50 over B0 on at least 2 of 3 pseudo-target clades. If this fails: switch update family; if both families fail, the pair fails K2 and is dropped before freeze.
3. **AL-signal go (K4):** LICA v5 beats random on mean pseudo-target nAUPRC-AULC (0–50) by ≥ +0.005, or beats random on ≥ 2 of 3 clades, **and** at least matches TypiClust-Phylo. If this fails: inspect γ, EPIG, or feature dilution; permit **one** logged design iteration on the same development pair before the week-9 freeze — never on confirmatory targets.

### 5.2 Timeline (16 weeks)

| Wk | Deliverable | Gate |
|---|---|---|
| 1–2 | Environment; 25-genome AMRFinderPlus timing; BioProject audit; source-LOCO headroom screen; development-pair choice; Days 3–10 mini-AL pilot; BV-BRC downloads with `limit(10000)`; candidate-locus lists and N-screen rule; novelty-audit close including any remaining Scholar records | K1, K2, K4, K8 |
| 3–4 | Assemblies + AMRFinderPlus on the screened union; catalogues; QC (call rate ≥95% on assembled genomes). BioProject-blocked splits, pair freeze (6 or 8), B_max and the locked update rule | K1 |
| 5–6 | Source-only and R0 baselines on confirmatory *source* data only; remaining source-LOCO locks; timing confirmation | K2 |
| 7–8 | CLUE, EPIG, TypiClust-Phylo, Sequential CDmean, LICA v5, A_r0 on the development pair; unit tests (submodularity on toy sets; T-disjointness); power estimate; constants frozen | K4 |
| 9 | Freeze tag `lgal-freeze1`; pre-registration document | — |
| 10–11 | Confirmatory runs to B_max (primary analysis 0–50) | — |
| 12 | Ablations A1, A2, A_r0; optional exploratory LICA+D; tree-aware control on 2–3 pairs | — |
| 13 | Statistics and error analysis. An open-data cohort only if it needs no sign-up | — |
| 14–15 | Paper (IEEE, 5–6 pages) and thesis chapter; clean-environment rerun | — |
| 15–16 | CRyPTIC ETH post-hoc arm only if the core has finished early | — |
| 16 | Guide review; venue decision from the actual evidence | — |

---

## 6. Prior work, novelty, and wording

See `NOVELTY_FINAL.md`, `lit/NOVELTY_AUDIT_LOG.md` and `NEON14_CROSSCHECK.md`. Short form:

- ADA is the closest *problem class* (labelled source, unlabelled target, label budget under shift): CLUE, AADA, TQS, EADA, S3VAADA, LAMDA, SDM, de Mathelin et al. 2022. These are mainly deep vision methods. CLUE is the reproducible ADA baseline here (Prabhu et al. 2021, arXiv:2010.08666, ICCV doi:10.1109/ICCV48922.2021.00839).
- BASS-GWAS (Helekal et al. 2026, doi:10.64898/2026.08.26.747358) is the closest *AMR phenotyping* method, aimed at locus discovery, not held-out-lineage prediction.
- Genomic-selection training-set design (Rincent 2012, 2017; Isidro 2015; Akdemir 2015, 2019, 2021; Fernández-González 2023; Chen 2024) is the closest *static design* literature. Sequential CDmean is the baseline.
- TypiClust (Hacohen et al. 2022) is the low-budget coverage baseline.
- Combining uncertainty, diversity and rule disagreement is not novel (CLUE, Cluster-Margin, KAL, Nashaat 2018). The frozen three-state prior with U? ≠ N, used inside phylogenetic facility location for WGS AMR prediction under lineage shift, is a domain-specific synthesis, not a new general algorithm.
- Closest in *application*: Kutlu, Colak and Colak (2026, doi:10.3390/antibiotics15111068) apply active label acquisition to AMR prediction under cross-site shift on MALDI-TOF spectra, not genomes. Conformal AMR already exists on non-WGS modalities (Corvelo Benz et al. 2025; Inda-Díaz et al. 2026).
- The evaluation cohort is the public WGS release of Yu, Wheeler and Barquist (2025, doi:10.1371/journal.pbio.3003539).

**Draft “closest work” paragraph** (for the paper, after the remaining Scholar check):

> Prior active learning and optimal design studies address adjacent problems but do not evaluate sequential isolate-level phenotyping for whole-genome AMR prediction under held-out lineage shift. In microbial genomics, BASS-GWAS (Helekal et al. 2026) uses adaptive sampling to map resistance loci rather than to accelerate predictive adaptation of a genotype-to-phenotype classifier on an unseen lineage. In active domain adaptation, CLUE (Prabhu et al. 2021) combines uncertainty weighting with target-space clustering, primarily in deep vision benchmarks lacking clonal phylogenetic structure or curated mechanistic priors. In quantitative genetics, CDmean (Rincent et al. 2012; Akdemir and Isidro-Sánchez 2019) optimizes training-set design from a genomic relationship matrix under linear mixed-model assumptions, without sequential predictive feedback or mechanistic catalogue priors. Closest in application, Kutlu, Colak and Colak (2026) apply active label acquisition to AMR prediction under cross-site shift using MALDI-TOF mass spectra rather than whole-genome sequences, phylogenetic structure, or genetic resistance catalogues; conformal AMR studies similarly focus on non-WGS data (Corvelo Benz et al. 2025; Inda-Díaz et al. 2026). This study complements those lines by benchmarking phylogeny- and catalogue-guided sequential acquisition on public WGS cohorts (Yu, Wheeler and Barquist 2025) under cross-clade transfer.

**Allowed wording:** “to our knowledge in the indexed sources searched (PubMed, Europe PMC, arXiv, Crossref, OpenAlex, IEEE Xplore as of November 2026)”; “domain-specific synthesis”; “under held-out lineage shift”; “associated with”; “improves cross-lineage predictive ranking”; “three-state frozen catalogue prior treating unlisted variants as uncertain (U?) rather than neutral”; “target-label-free and pool-only distance computation, with disclosed upstream alignment transductivity”.

**Banned wording:** “first”; “first benchmark”; “novel optimal-design criterion”; “proves”; “causes”; “causal resistance discovery”; “clinically validated”; “ready for clinical deployment”; “guarantees FSR control”; “Bayesian ensemble” (when the L2-logit is included); “zero-leakage”.

K8 remains open for any Google Scholar records not yet exported. IEEE Xplore was searched in a later session after PLAN_v4 was written; this document does not treat that search as re-run in this pass, and it does not invent a hit list.

---

## 7. Risks and kill criteria

| Id | Criterion | Action |
|---|---|---|
| K1 | After restricting the pair to isolates with a current public assembly, AMRFinderPlus cannot call the drug’s point mutations, the call rate on assembled genomes is <95%, or the 40/40 and N_pool ≥ 150 rules fail | Drop the pair before freeze |
| K2 | On source-LOCO pseudo-targets, no locked update rule yields ≥ 0.03 nAUPRC gain of random at B = 50 over B = 0 | Drop the pair before freeze |
| K3 | Development-pair random gap closure at B = 50 is <20% of the source-LOCO oracle gap | Lower MID interpretation; do not silently raise the primary budget after freeze |
| K4 | On the development pair, the AL-signal go rule in §5.1 fails | One logged redesign on the development pair is allowed before freeze. Do not tune on confirmatory data. If it still fails, report the negative development result and do not quietly change H1 |
| K5 | A step would need a sealed INH/RIF outer label, an external sign-up, or a paid source | Forbidden; stop and ask the user |
| K8 | A remaining Google Scholar or IEEE Xplore search finds AL or adaptive design for AMR phenotype *prediction* across lineages on WGS | Revise the question and the closest-work paragraph before confirmatory runs |

K6 and K7 from PLAN_v4 (A4 ≥ LICA, B14 ≥ LICA) applied to the confirmatory contrast term. That term is no longer confirmatory, so those gates are not used for H1–H2. If the exploratory LICA+D arm is run, its comparison with LICA v5 is reported as exploratory, not as a silent primary.

Other risks (disclosed): mixed AST standards; simulation ≠ lab; predictive association ≠ causation; transductive exposure through the released joint alignments and trees; conditional evaluation on polymorphic clades; phylogenetic dependence among pairs that share a species; empirical FSR without a formal CRC guarantee on acquired labels; residual risk that margin already captures most of the learnable early-budget gap; residual risk that *E. coli*–ciprofloxacin (and other oligogenic pairs) fail the headroom screen once catalogue point mutations are in x.

---

## 8. Hard rules

No invented citations, results, sizes or statistics. No tuning on test sets. No suppression of every lineage-associated feature. Unlisted variants are never neutral. No causal language for predictive associations. No clinical-validation claim. No seal is touched. No external sign-up. Nobody is contacted. Pre-register everything that is confirmatory. Report every frozen pair and every core ablation. Probability figures in Appendix B are judgements, not measurements.

---

## 9. Venues

Bioinformatics Advances, BMC Bioinformatics, Microbiology Spectrum, IEEE TCBB, or an IEEE 5-page (6 max) paper if the evidence fits. The user prefers an IEEE paper of 5 pages (6 max). IEEE BIBM 2026 is not a live target: the official CFP (fetched 21 Nov 2026) set the full-paper deadline at 5 July 2026, and that deadline has passed. A 2027 CFP, if any, was not fetched and is unverified. The venue is chosen in week 16 from the evidence.

---

## 10. Files

`PLAN_v1.md`, `PLAN_v2.md`, `PLAN_v3.md`, `PLAN_v4.md` (unchanged), this file, `NEON14_CROSSCHECK.md`, `NEON12_CROSSCHECK.md`, `NEON_CROSSCHECK.md`, `NOVELTY_FINAL.md`, `RESEARCH_v3_ADDENDUM.md`, `COMPUTE_PLATFORMS.md`, `lit/NOVELTY_AUDIT_LOG.md`, `refs.bib`, `USER_PROPOSAL.md`, `PROPOSAL_6_10_DELTA.md`, `data/`, `pilot/`, `/workspace/gemini_ask/gemini_response14_neon.md`.

---

## Appendix A. Rejected changes, with reasons

1. **“PLAN_v4 cannot produce a significant 4-hypothesis Holm test.”** Rejected as a reading of v4 as written. 2^{-6} = 0.015625 and 0.05/4 = 0.0125 are correct, but they bind a 6-pair sign or Wilcoxon test, not the mixed model or cluster bootstrap already named in PLAN_v4 §4.4, and N may be 8. Shrinking the Holm family to H1–H2 is still adopted, as a prudent design choice, not as a correction of an impossible test.
2. **“d(x) = 0 for U? is a subtle bug that treats or penalizes unlisted variants as neutral.”** Rejected. PLAN_v4 never maps U? to N and still gives U? isolates their uncertainty weight I(x). The v5 fallback d̃ = ũ is a redesign, not a neutrality bugfix.
3. **Round 0 formula a_j^{(0)} = γ d̃_j + (1−γ)·0.5.** Rejected. It contradicts the locked coverage floor ε_0 = 0.05 in the main objective. PLAN_v5 uses a_j = γ d̃_j + ε_0 at round 0.
4. **Claims that BioProject blocking, mixed-model / Hartung–Knapp inference, a residual adapter, an n_S-scaled weight, CRC re-scope, TypiClust-as-citation, “StratCDmean may replace B_CD”, 10 seeds, `lgal-freeze1`, or the top-5,000 filter were missing from v4.** Rejected as “missing”. Refinements of those items are adopted and are listed in the changelog.
5. **Calling the unfiltered *E. coli* SNP matrix “11.7 GiB”.** Rejected unit. 320,302 × 4,576 × 8 = 11,725,615,616 bytes = 11.73 GB = 10.92 GiB. The sparse-storage plan is adopted.
6. **Contacting the supervisor, or anyone else, as a bot action.** Rejected. QRP 8 is a reminder for the student authors only.
7. **Promoting D(S), B14 or A4 back into the confirmatory family, or promising only positive numbers.** Rejected. Positive results are not guaranteed and will not be obtained by post-hoc pair dropping, metric shopping, or hiding ablations.
8. **Selling LICA v5 as a new general AL algorithm or as a novel optimal-design criterion.** Rejected. Neon’s own revised broad-novelty judgement is 20–30%, and the allowed wording is “domain-specific synthesis”.

---

## Appendix B. Neon’s probability judgements (not measurements)

These figures are expert methodological judgements from the Neon (High) review of PLAN_v4. They were not calculated from data in this project and are not power estimates.

| Outcome | Neon on Plan v4 | Neon on Plan v5 |
|---|---|---|
| Narrow novelty holds in peer review (WGS AMR phenotype AL under held-out lineage shift with a frozen three-state prior) | 70–80% | 75–85% |
| Broad novelty (new general AL algorithm) | 45–55% | 20–30% |
| LICA beats random by ≥ 0.01 nAUPRC-AULC (0–50) on ≥ 50% of pairs | 30–40% | 60–75% |
| LICA beats both random and margin on the primary endpoint | 15–25% | 35–50% |
| D(S) alone helps, if kept | 10–20% | 10–15% |
