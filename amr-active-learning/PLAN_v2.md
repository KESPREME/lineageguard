# LineageGuard-AL — research plan v2 (for Argon critique)

Prepared 21 Nov 2026 (IST) by Grok (research assistant). No AI is an author. Nobody was contacted. No data-access sign-up was made. No seal was touched and no sealed LineageGuard label was opened. No active-learning (AL) result exists yet. Every number below is one of: a verified data count, a published figure with its source, a timing measured on synthetic labels, or a value marked **unverified**. Appendix B lists them all.

Inputs:
- `PLAN_v1.md` (unchanged, sha256 d54f0c58…b216).
- `PROPOSAL_6_10_DELTA.md`: every (b) item and (c) decision is folded in here.
- `USER_PROPOSAL.md`, including §6–10.
- `lit/NOVELTY_AUDIT_LOG.md` and `NOVELTY_FINAL.md`.
- `refs.bib`.
- Evidence logs: `lit/`, `data/`, `pilot/timing_log.txt`.

---

## Changelog v1 → v2

Sources of the changes: D = `PROPOSAL_6_10_DELTA.md` item; N = novelty audit (`NOVELTY_FINAL.md`).

| # | Change | Where | Source |
|---|---|---|---|
| 1 | Contribution wording narrowed. The contrast term D is now "partly novel": lineage-adjusted, information-optimal isolate selection already exists (BASS-GWAS, Helekal et al. 2026; CDmean-type training-set design). The "first AL benchmark" claim is dropped and replaced by the defensible wording in §7.2 | §0, §2, §7 | N |
| 2 | New baseline B14: D-only design arm (LICA's contrast term alone, no FL). It is the closest feasible stand-in for information-optimal designs such as BASS-GWAS, which is not reproduced; its code availability is **unverified**. New B15 (if time): one-shot targeted CDmean training set | §5.1 | N |
| 3 | New kill criteria: K7 (B14 ≥ LICA) and K8 (Google Scholar or IEEE Xplore finds a close match, so the research question is revised before implementation) | §9 | N |
| 4 | Genomic-novelty term N(x) defined, and added as ablation A12, not as a core term | §3.2(e), §5.1 | D (b1, c3) |
| 5 | Jaccard distance stated to be a proxy, not equivalent to phylogenetic distance; the primary arm always uses tree distance | §3.1, A6 | D (b2) |
| 6 | Budgets run to 200 (b = 10, R = 20) with checkpoints at {10, 25, 50, 100, 200}. The primary AULC window stays 0–100; 0–200 is secondary | §3.1, §5.3 | D (b3) |
| 7 | Reference arm R0: curated determinant (rule-only) predictor using the three-state call; U? is reported as "uncertain", never as S | §5.1 | D (b4) |
| 8 | Secondary transfer experiment, exploratory and outside the Holm family: acquire in clade A, test on untouched clade B | §5.3 | D (b5) |
| 9 | Secondary metrics added: AUPRC-AULC, AUPRC lift over prevalence, MCC, balanced accuracy, ECE, and FSR (with coverage if any reject option is used) | §5.3 | D (b6) |
| 10 | Labels-to-target reported two ways: 50% gap closure and reaching source-pool CV AUROC, both pre-specified | §5.3 | D (b7) |
| 11 | Primary tuning route is now source-domain pseudo-target simulation; the development pair stays as an independent check | §5.2 | D (b8) |
| 12 | Optional extensions E1 (group-aware/DRO classifier as a baseline, without dropping lineage features) and E2 (foundation model) | §5.1 | D (b9, b10) |
| 13 | "≥5 outer splits where lineages support them" adopted. Only K. pneumoniae–gentamicin has 5; the other pairs have 3 and are reported as a limitation. Eligibility is not loosened | §5.4 | D (b11) |
| 14 | Independent cohort only if it is open data with no sign-up | §8 | D (b12) |
| 15 | RF as a source-only baseline classifier (outside the committee except in A11); LR and LightGBM baselines reproduced | §5.1, §8 | D (b13) |
| 16 | Novelty-audit source list and four query themes adopted; audit done 15–17 Nov 2026, with Google Scholar and IEEE Xplore still blocked | §7, `lit/NOVELTY_AUDIT_LOG.md` | D (b14, b16) |
| 17 | Venues: Bioinformatics Advances, BMC Bioinformatics, Microbiology Spectrum, IEEE BIBM. BIBM limits **unverified** | §11 | D (b15) |
| 18 | AUROC-AULC stays primary; reason now stated (target prevalence 0.043–0.653; McDermott et al. 2024 vs Saito & Rehmsmeier 2015) | §5.3 | D (c1) |
| 19 | Submodularity conditions made explicit: signals in [0, 1] by min–max within a round; weights ≥ 0; per-round guarantee only; b fixed before tuning; FL includes Aᵣ. The user's F(Q) is mapped onto LICA | §3.3 | D (c2) |
| 20 | M(x) is the three-state call, not a single probability; unlisted variants are never neutral | §3.2(b) | D (c4) |
| 21 | Two constants (β, γ) kept rather than four additive weights | §3.3 | D (c5) |
| 22 | 20% relative target replaced by MID 0.01 plus gap closure; the 20% figure is reported descriptively only | §5.4 | D (c6) |
| 23 | Freeze stays at week 9, with tasks and budgets frozen by week 4. Week 13 is "statistics and error analysis", not "validation" | §8 | D (c7) |
| 24 | Larger baseline set kept; confirmatory inference stays H1–H4 | §5.1 | D (c8) |
| 25 | Compute re-estimated at ≈400 core-h (was ≈220) | §6 | D (b3) + N |
| 26 | Appendix B: verification status of every number and citation claim | App. B | task |

---

## 0. One-paragraph summary

The user's direction is sound: AL for which isolates to phenotype next under lineage shift. Across PubMed, Europe PMC (including bioRxiv), arXiv, Crossref and OpenAlex (15–17 Nov 2026), we found **no study that benchmarks AL for predicting isolate-level AMR phenotypes in held-out lineages**. Google Scholar and IEEE Xplore were blocked, so this is not yet a systematic negative.

The closest work is **BASS-GWAS** (Helekal et al. 2026, bioRxiv). It uses Bayesian adaptive design with a lineage-adjusted whole-genome regression to choose which gonococcal isolates to phenotype, with the aim of *mapping resistance loci*, not *predicting phenotypes in a new lineage*. The ingredients of the user's method are each established:
- query-by-committee;
- uncertainty-weighted diversity under domain shift (e.g. CLUE);
- knowledge/rule-violation acquisition (e.g. KAL);
- relatedness-aware training-set design (CDmean; Isidro et al. 2015).

So "combine them" is not a method contribution.

The plan keeps the user's frame. The core addition is an acquisition term that targets what breaks AMR models under lineage shift: **lineage–allele confounding**. Yu et al. 2025 report that models "conflate lineage-associated markers with genuine indicators of AMR". Our Study G traced L2 false rescues to clade-marker *ethA* alleles. We add a **phylogenetically residualised D-optimal ("contrast") term** over catalogue-uncertain and unlisted variants. It adapts lineage-adjusted optimal design (BASS-GWAS, CDmean, Ds-optimality, Maddison 2000) into a monotone-submodular batch term for *prediction-oriented* AL.

The mechanism signal is a **three-state, source-derived (leakage-free) catalogue call**, and unlisted variants are never neutral.

Evaluation:
- pre-registered;
- strong baselines (margin, EPIG, BADGE, PARNAS, "phenotype every VUS carrier", plus the D-only design arm B14 and a rule-only reference R0);
- tuned only on source-domain simulations and a development pair.

LICA's method claim stands or falls on ablation A4 and arm B14.

---

## 1. What the checks changed in the user's proposal

| Proposal element | Check result | Change |
|---|---|---|
| Primary pair *E. coli*–ciprofloxacin, mechanism from released tables | `gyrA`, the main ciprofloxacin target, is **absent from the released core-genome alignment** (`core_alignment_header.embl` lists `gyrB`, `parC`, `parE`, but no `gyrA`). Pentapeptide-repeat (Qnr-like) genes are unnamed `group_*` clusters. | The mechanism prior cannot be built from released tables. Run AMRFinderPlus on public BV-BRC assemblies (no login; one genome fetched as a test, 5.5 MB). |
| All 4,576 *E. coli*–cipro genomes usable | 1,680 are ENA-read-based genomes that the authors assembled with velvet. **Those assemblies are not in the release.** | Pre-specified restriction to the 2,896 BV-BRC genomes (R 1,003 / S 1,893), decided on data availability, not outcomes. |
| Clade 1 as a target | *E. coli*–cipro clade_1: 39 R / 1,511 S (28 R in the BV-BRC subset). | Target clades must have ≥40 R and ≥40 S, so clade_1 is source-only. |
| "QBC + diversity + mechanism disagreement" is the contribution | Each part has close prior work (§7). | The contribution moves to confounding-aware (contrast) acquisition plus a three-state, leakage-free catalogue prior, tested by a targeted ablation. |
| Committee EN + LightGBM + RF | Timing pilot (synthetic labels, 4,576 × 5,000 sparse features, 1 core): LightGBM 200 rounds 2.1 s; L2-logit 0.47 s; EN-logit (saga) 5.8 s, not converged; RF-300 23.9 s. | Committee = 5 bootstrap LightGBM + 1 L2-logit. RF stays as a sensitivity arm only. |
| Mechanism disagreement as one scalar | The WHO catalogue has a graded "uncertain significance" class, and most variants seen in practice are ungraded. | A three-state call. "Uncertain/unlisted" feeds the contrast term instead of being forced into a disagreement score. |
| User §6–10 (received 15 Nov 2026, 6:29 PM IST) | Compared item by item in `PROPOSAL_6_10_DELTA.md` | All (b) items adopted and (c) decisions applied (Changelog #4–24) |
| Novelty of the contrast term | BASS-GWAS (Helekal et al. 2026) and genomic-selection design (Rincent 2012; Isidro 2015; Akdemir 2019) already do lineage/relatedness-aware information-optimal selection | D downgraded to "partly novel"; B14 design-only arm and K7 added |
| E. coli-only story | Our TB pipeline and Study G failure give a mechanistically documented lineage-shift case. | Add a TB-ethionamide arm, explicitly secondary and post hoc (§4.3). |

---

## 2. Research question, hypotheses, contributions

**RQ.** A genotype-to-phenotype AMR model trained on source lineages is deployed on a new lineage, and we can pay for B phenotypes there. Which isolates should be phenotyped so that target-lineage performance improves fastest? Does targeting lineage–allele confounding help beyond uncertainty and diversity?

**Pre-registered hypotheses** (confirmatory family; one-sided α = 0.05, Holm across H1–H4):
- **H1 (efficiency).** LICA (below) beats random target sampling on the primary endpoint, ΔAULC-AUROC > 0, pooled over confirmatory units.
- **H2 (strong baseline).** LICA beats margin sampling (a strong tabular AL baseline per Bahri et al. 2022).
- **H3 (target-aware baseline).** LICA beats EPIG top-b, which is prediction-oriented and target-distribution-aware (Bickford Smith et al. 2023).
- **H4 (mechanism/contrast adds value; the novelty test).** Full LICA beats LICA without the contrast term and without the catalogue weighting (β = 0, γ = 0).
- **H5 (reproducibility; descriptive, not in the Holm family).** The direction of the H1 effect is positive in ≥2 of 3 confirmatory organism–drug pairs.

None is a result. Each can fail, and a failure is reported as such.

**Intended contributions, if supported** (wording fixed in §7.2 and `NOVELTY_FINAL.md`):
1. **A pre-registered benchmark of AL for isolate-level AMR phenotype prediction under lineage shift.** It is framed against BASS-GWAS, which selects isolates for locus discovery rather than prediction. No "first" claim is made until Google Scholar and IEEE Xplore are searched.
2. **LICA:** lineage-adjusted optimal design (a residualised D-optimal term over catalogue-uncertain and unlisted variants) adapted into a monotone-submodular, prediction-oriented batch objective with uncertainty-weighted phylogenetic facility location. Its value is tested by A4 and B14.
3. **A three-state, source-derived (leakage-free) catalogue prior** that never treats unlisted variants as neutral.
4. **A TB link:** how many target-lineage phenotypes are needed to repair the documented L2 ethionamide specificity failure (secondary, post hoc).

---

## 3. Method: LICA (Lineage-Informed Contrastive Acquisition)

### 3.1 Setting and notation
- Source labelled set L₀ = {(xᵢ, yᵢ)} from source clades; target clade c is split into pool U and test T (§5.2). y = 1 means resistant (R).
- Round r = 0…R−1: labelled set Lᵣ = L₀ ∪ Aᵣ, where Aᵣ ⊂ U holds the acquired target isolates. Choose a batch Sᵣ ⊂ U \ Aᵣ with |Sᵣ| = b. Primary b = 10. Runs go to R = 20 (B = 200), with checkpoints at B ∈ {10, 25, 50, 100, 200}. B = 25 is read by linear interpolation between the B = 20 and B = 30 evaluations. The primary endpoint window is 0–100 (§5.3).
- Committee: M = 6 members fitted on Lᵣ (5 LightGBM on bootstrap resamples plus 1 L2-logistic). pₘ(x) = P(y = 1 | x) for member m, and p̄ = mean.
- Phylogenetic distance dᵢⱼ: patristic distance on the released IQ-TREE tree pruned to U. Similarity sᵢⱼ = exp(−dᵢⱼ/σ), with σ = median pairwise pool distance (the user's τ). Trees are released for all five species, so the primary arm always uses patristic distance. **Pangenome Jaccard distance is a proxy and is not equivalent to phylogenetic distance**; it appears only in ablation A6.

### 3.2 Signals

**(a) Epistemic uncertainty** (BALD/mutual information via the committee; Houlsby et al. 2011):
I(x) = H(p̄(x)) − (1/M) Σₘ H(pₘ(x)), where H(p) = −p log p − (1−p) log(1−p).
We use I instead of entropy because MICs near the breakpoint give noisy phenotypes (aleatoric noise), and entropy chases those isolates.

**(b) Three-state catalogue call** K(x) ∈ {R⁺, N, U?}:
- R⁺: carries ≥1 determinant graded resistance-associated.
- N: every variant in the candidate genes is graded not-associated, and no determinant is detected.
- U?: carries ≥1 variant in a candidate gene that is graded uncertain *or is unlisted*, or a determinant call is missing or unobservable.

Unlisted variants are never mapped to N. This follows the user's rule against treating unlisted variants as neutral. It is also why the user's M(x), a single calibrated determinant-based probability, is replaced by this call: a single probability would force unlisted variants into the "no determinant, low P(R)" bin.

- **Primary catalogue: source-derived (leakage-free).** For each variant v in a pre-specified candidate gene list (frozen per drug from AMRFinderPlus or WHO gene lists before any target data are touched), compute on **source labels only**: the carrier count, the PPV among "solo" carriers (no other R⁺ determinant), and an exact binomial lower bound. Grading: R⁺ if the solo-carrier PPV lower 95% bound is >0.5 with ≥5 solo carriers; N if the solo-carrier PPV upper bound is <0.1 with ≥5 solo carriers; otherwise uncertain. Variants unseen in source are unlisted, hence U?. The thresholds are fixed now and loosely modelled on the WHO SOLO logic; they are not tuned.
- **Secondary catalogue: published.** AMRFinderPlus (database version frozen) for the Yu-benchmark pairs; WHO 2nd edition for TB (the version our paper used); WHO 3rd edition as a sensitivity arm. **Leakage caveat:** CRyPTIC is a major data source for the WHO editions (our verified note in `role1_tb_micro.md`), so published TB grades partly encode the pool's own labels. That is why the source-derived catalogue is primary.

**(c) Rule–model disagreement** for graded isolates: d(x) = |p̄(x) − π_K(x)|, where π_K is the source-estimated P(R | K) for K ∈ {R⁺, N}, and d = 0 for U?. A large d on an R⁺ isolate flags a model that is overriding a known determinant, either a lineage shortcut or genuine low penetrance in this background.

**(d) Contrast vector** for confounding:
- Let V be the set of uncertain or unlisted variants with ≥3 carriers in U, capped at the 200 with most target carriers.
- gᵢ ∈ {0,1}^|V| is isolate i's indicator vector.
- Φ is the n_U × k matrix of the top k = 10 principal coordinates of the pool distance matrix (unsupervised, pool genotypes only).
- Residualise: zᵢ = (I − Φ(ΦᵀΦ)⁻¹Φᵀ)ᵢ· G, where G stacks the gᵢ row-wise. Then scale columns by √(target carrier count) so that prevalent alleles count more.
- Fisher weight wᵢ = p̄ᵢ(1 − p̄ᵢ), the logistic information weight at the current fit.

**(e) Genomic novelty (ablation A12 only)** — the user's N(x): N(x) = min_{a ∈ L₀ ∪ Aᵣ} d(x, a), min–max scaled to [0, 1] within the round. It is not a core term, for three reasons:
- At round 0 every target isolate is far from the source-labelled set, so N is nearly constant.
- Later it largely duplicates the FL term and Coreset (B7).
- It rewards outliers, such as low-quality assemblies.

A12 tests whether adding δ·Σ_{x∈S} N(x) (δ = 1, fixed) helps.

### 3.3 Batch objective
For a candidate batch S (with Aᵣ the already-acquired set):

F(S) = FL(S) / FL* + β · D(S) / D*, where

- FL(S) = Σ_{j∈U} aⱼ · max_{i ∈ S ∪ Aᵣ} sᵢⱼ is uncertainty-weighted phylogenetic facility location, with weights aⱼ = I(xⱼ) · (1 + γ · d(xⱼ)).
- D(S) = log det(λI + Σ_{i ∈ Aᵣ ∪ S} wᵢ zᵢ zᵢᵀ) − log det(λI + Σ_{i ∈ Aᵣ} wᵢ zᵢ zᵢᵀ) is the residualised D-optimal contrast gain.
- FL* and D* are each term's maximum singleton value this round (positive constants).
- Fixed a priori: β = 1, γ = 1, λ = 1, k = 10, b = 10.

**Guarantee.** FL with nonnegative weights is monotone submodular (facility location). D is monotone submodular because log det(λI + Σᵢ wᵢ zᵢ zᵢᵀ) is monotone submodular in the added set (the log-det sensor-selection result; Shamaiah et al. 2010). A nonnegative sum of monotone submodular functions is monotone submodular, so lazy greedy reaches ≥(1−1/e)·OPT for each round's F (Nemhauser et al. 1978). **Scope of the claim:** this holds per round with fixed weights. We do not claim adaptive-submodular guarantees across rounds, because weights change after refits.

**Conditions, made explicit in v2:**
- (i) Every weight (β, γ, and δ in A12) is ≥ 0, and every per-item signal (I, d, N) is min–max scaled to [0, 1] within the round. Signed or z-scored signals would break monotonicity.
- (ii) Signals are frozen within a round.
- (iii) FL takes the max over S ∪ Aᵣ, so already-labelled regions are not re-covered. It is still monotone submodular in S.
- (iv) Modular terms grow linearly in |S| while FL saturates, so the batch size b is fixed before any constant is set.

**Relation to the user's objective.** The user proposed F(Q) = Σ_{x∈Q}[αŨ + βM̃ + δÑ] + γ Σ_{u∈P} max_{q∈Q} exp(−d(u,q)/τ). That objective is monotone submodular under conditions (i)–(iii), so greedy keeps (1−1/e) per round. LICA differs in three ways:
- uncertainty and disagreement *weight* the coverage term (aⱼ) instead of adding modular terms. This leaves two constants instead of four and less tuning burden.
- Ñ is an ablation (A12).
- LICA adds D, the only term aimed at lineage–allele confounding.

**Why D targets confounding, in plain terms.** If an allele occurs only in one sub-clade, its column is almost explained by Φ, so z is near zero and labelling carriers adds little information about the allele *beyond lineage*. D is largest for sets in which an allele varies *within* phylogenetic background, i.e. sister isolates that differ at the allele. This is the logic of phylogenetic pairwise comparisons (Maddison 2000) and of the overlap and identifiability argument in Causal-BALD (Jesson et al. 2021). It is also close in spirit to BASS-GWAS (Helekal et al. 2026), which selects isolates by Bayesian expected information gain about variant effects in a regression with lineage effects (low-rank phylogenetic correlation), and to relatedness-aware CDmean design (Rincent et al. 2012). D differs in four ways:
- it is a deterministic log-det term;
- it is restricted to catalogue-uncertain and unlisted variants;
- it sits inside a prediction-oriented objective;
- it is judged by held-out-lineage prediction, not locus recovery. Residualising on k principal coordinates only approximates Ds-optimality for the variant coefficients given lineage effects (Atkinson et al. 2007). We state it as an approximation.

**Refit.** At each round the committee is refitted on L₀ ∪ Aᵣ with the frozen source-tuned hyperparameters. Feature filtering (variance filter plus χ² top-5,000) is refitted on the labelled set only. No filter removes features because they are lineage-associated. Target labels carry sample weight 1 (primary). Importance weighting (Beygelzimer et al. 2009 style; domain classifier on genotypes) and prior-shift correction (Saerens et al. 2002) are ablations.

**Complexity.** For each candidate, the FL gain is O(|U|) and the D gain is O(|V|²) via rank-one updates. With |U| ≈ 220–760 (pool = 70% of eligible target-clade sizes 316–1,084 in `data/eligibility_table.txt`; E. coli uses BV-BRC subset sizes 504–572) and |V| ≤ 200, a batch should take seconds. That is an estimate, **not yet measured**.

### 3.4 Stopping (secondary, exploratory)
Report stabilising-predictions stopping (Bloodgood & Vijay-Shanker 2009) on the pool: stop when Cohen's κ between successive rounds' pool predictions is ≥0.99 for 2 rounds. Report the labels used and the AUROC loss against B = 100. Conformal stopping is out of scope for v1, because a valid guarantee under adaptive sampling needs more than we can deliver in 16 weeks.

---

## 4. Data (verified counts)

### 4.1 Yu, Wheeler & Barquist 2025 benchmark: what is actually released
Sources: GitHub `BarquistLab/AMR_prediction` (commit 9445c16, 22 Oct 2025; Zenodo 10.5281/zenodo.17398581), Mendeley Data 10.17632/zs2mbjv7dn.3 (file list in `data/files_*.json`), and the PMC full text (PMC12707637).

| Component | Released? | Detail |
|---|---|---|
| Metadata with phenotypes | Yes (GitHub `metadata/`, Mendeley `metadata_checkm.csv`) | SIR, MIC, method, standard, MLST 7 loci + ST, contig count, year. Post-CheckM genomes: K. pneumoniae 3,204; S. enterica 3,924; S. aureus 3,796; S. pneumoniae 7,188; E. coli (extended) 5,836. Total 23,948 |
| Core-genome SNPs | Yes (Mendeley VCF per species) | Roary core alignment plus SNP-sites. E. coli: 320,302 sites, 5,836 genomes, alignment length 1,299,212 bp, 1,474 core genes |
| Pangenome presence/absence | Yes (Mendeley `gene_presence_absence.Rtab.gz` + `name_to_anno.tsv`) | E. coli: 107,748 gene clusters; Prokka annotation names |
| Phylogeny | Yes | IQ-TREE treefiles for all 5 species (GitHub `itol_visualization/`); pairwise pyseer distance tables on Mendeley for E. coli, S. enterica and S. pneumoniae only |
| Clade splits | Yes (GitHub `clade_split/`, per drug) | E. coli clades: training (= clade_0), val, clade_1–4. Counts per clade per drug in `doc/clade_wise_sample_size.tsv` |
| Curated AMR determinant calls | **No** | Assemblies are not released. BV-BRC genomes can be downloaded by public API; E. coli ERR-based genomes need re-assembly from reads |
| Unitig/k-mer matrices | Not found in release | Only result tables (`doc/unitig_performance_3clades.tsv`) |

**E. coli–ciprofloxacin** (`train_test_split_ciprofloxacin.tsv`): 4,576 genomes, R 1,369 / S 3,184 / I 23 (29.9% R).

| Clade | R | S | I | Top STs |
|---|---|---|---|---|
| training (source in Yu) | 525 | 283 | 3 | ST131 (677) |
| val | 273 | 365 | 4 | ST10 (168) |
| clade_1 | 39 | 1,511 | 4 | ST73 (530), ST95 (327), ST12 (148) |
| clade_2 | 273 | 557 | 7 | ST69 (189), ST38 (96), ST405 (88) |
| clade_3 | 259 | 468 | 5 | ST410 (68), ST88 (54), ST58 (42) |

- Genome sources: 2,896 BV-BRC genomes (R 1,003 / S 1,893), and 1,680 ENA-read genomes (R 366 / S 1,291 / I 23).
- BV-BRC subset by clade: clade_1 28/783, clade_2 179/325, clade_3 220/352, training 349/154, val 227/279 (R/S).
- The cipro split lists 5 groups, while `clades.txt` lists 6 (clade_4 has 907 genomes but no cipro rows). The reason is not documented in what we read and is marked **unverified**.
- **Label shift is severe:** P(R) ranges from 2.5% (clade_1) to 65% (training). AL also changes the training prevalence, so calibration endpoints and prior-shift correction matter.

**Eligibility screen** (label counts only; `data/eligibility_table.txt`). Rule: target clade has ≥40 R and ≥40 S. Pairs with ≥3 eligible target clades include:
- E. coli–cipro: 3 (clade_2, clade_3, val).
- K. pneumoniae–gentamicin: 5.
- K. pneumoniae–meropenem: 5.
- S. enterica–ciprofloxacin: 3.
- S. pneumoniae–erythromycin: 4.
- Others are listed in the file.

### 4.2 Pre-specified pair selection (frozen before any strategy comparison)
Ordered criteria:
1. ≥3 eligible target clades.
2. Mechanism prior buildable for 100% of the analysed genomes from public assemblies (BV-BRC API) with AMRFinderPlus point-mutation support for the organism.
3. A mix of chromosomal and acquired mechanisms, so U? is non-trivial.
4. Clinical priority.

**Provisional assignment (to freeze in week 2 after the AMRFinderPlus gate):**
- **Confirmatory 1 (primary):** E. coli–ciprofloxacin, BV-BRC subset; targets clade_2, clade_3, val.
- **Confirmatory 2:** K. pneumoniae–gentamicin (5 targets). Acquired AMEs and 16S methyltransferases.
- **Confirmatory 3:** S. enterica–ciprofloxacin (3 targets). gyrA/parC plus PMQR.
- **Development (tuning only; excluded from confirmatory analysis):** S. pneumoniae–erythromycin or E. coli–ampicillin, to be picked by coin-flip seed recorded in the freeze file.

Whether AMRFinderPlus reports the relevant point mutations for each organism must be **checked against its organism list in week 1 (unverified now)**.

Units for inference: 3 + 5 + 3 = 11 (pair × target clade) units.

**Target-clade resistance prevalence** (label counts, whole clade before the 70/30 split; `data/eligibility_table.txt`, `data/ecoli_cipro_bvbrc_subset.txt`):

| Pair | Eligible target clades: P(R) (R / n) |
|---|---|
| E. coli–cipro (BV-BRC subset) | clade_2 0.355 (179/504); clade_3 0.385 (220/572); val 0.449 (227/506) |
| K. pneumoniae–gentamicin | clade_1 0.374 (170/454); clade_2 0.457 (252/552); clade_3 0.592 (351/593); clade_4 0.653 (426/652); val 0.341 (157/461) |
| S. enterica–cipro | clade_1 0.541 (171/316); clade_2 0.144 (119/827); clade_3 0.043 (47/1,084) |

Prevalence spans 0.043–0.653. Pool sizes (70%) run from about 221 (S. enterica clade_1) to about 759 (S. enterica clade_3). So B = 200 exhausts most of some pools (≈90% of S. enterica clade_1, ≈57% of E. coli clade_2). This is why 0–200 is a secondary window.

### 4.3 TB arm (secondary, explicitly post hoc)
- **Data:** the CRyPTIC ETH cohort as used in Study G (`paper/FACTS.md`): L1 598 isolates / 127 R; L2 4,112 / 627; L3 836 / 52; L4 5,768 / 779. ETH has **no sealed hold-out** (`FailureAnalysis_AtoF.md` §0). The INH/RIF seal bundle is not touched, and no INH/RIF sealed label is needed.
- **Targets:** L2 (motivating), L4, L1, L3. Note that L3 has only 52 R.
- **Rule models:** the source-derived catalogue (primary); WHO 2nd edition (circularity caveat); WHO 3rd edition as sensitivity. In the 3rd edition, the L2/L4 marker alleles S266R, N345K, A381P and P334A are all graded "uncertain significance" (`paper/FACTS.md` §8), so they enter V.
- **Endpoints:** the H-family endpoints plus the Study G failure metric (specificity among catalogue-negative target isolates at the source-fixed τ).
- **Status:** we have already seen these labels, and the arm was motivated by a known failure. It is a demonstration, never confirmatory evidence.

---

## 5. Experimental design (pre-registration content)

### 5.1 Arms (identical splits, seeds, refit and hyperparameters)
| Code | Strategy | Source |
|---|---|---|
| B0 | Source-only, no acquisition (floor) | — |
| B1 | Random from U | — |
| B2 | Phylogeny-stratified random (b clusters by average-linkage on d; one random isolate per cluster) | — |
| B3 | Margin top-b | Bahri et al. 2022 |
| B4 | BALD/MI top-b | Houlsby et al. 2011 |
| B5 | Stochastic power-MI | Kirsch et al. 2023 |
| B6 | EPIG top-b (committee joint predictive; x* sampled from U) | Bickford Smith et al. 2023 |
| B7 | Coreset (k-centre greedy on d) | Sener & Savarese 2018 |
| B8 | BADGE (k-means++ on L2-logit gradient embeddings (p̂ − ŷ)x) | Ash et al. 2020 |
| B9 | TypiClust (clusters on principal coordinates, max typicality) | Hacohen et al. 2022 |
| B10 | PARNAS weighted tree k-medoids (weights = I(x); prior representatives = Aᵣ) | Markin et al. 2023 |
| B11 | "Phenotype the VUS carriers": top-b by count of U? alleles (the practical lab heuristic) | — |
| B12 | Cluster-Margin | Citovsky et al. 2021 |
| B13 (if time) | BAIT on top-500 χ² features | Ash et al. 2021 |
| B14 | **D-only design arm:** greedy on D(S) alone (no FL). Closest feasible stand-in for lineage-adjusted information-optimal selection (BASS-GWAS-like; BASS-GWAS itself is not reproduced, and its code availability is **unverified**) | Helekal et al. 2026 (principle); Atkinson et al. 2007 |
| B15 (if time) | One-shot targeted CDmean training set of size B from pool genotypes (GBLUP relationship matrix), no AL loop | Rincent et al. 2012; Akdemir & Isidro-Sánchez 2019 |
| **LICA** | §3.3 | this work |

**Reference and classifier baselines** (not acquisition strategies; reported per unit, outside the Holm family):
- **R0 — rule-only determinant predictor.** Uses the three-state call on target-test isolates: R⁺ → R, N → S, U? → reported as "uncertain" (never S). Sensitivity and specificity are reported on the called subset, together with the coverage fraction. Run once with the source-derived catalogue and once with AMRFinderPlus/WHO.
- **Source-only classifiers.** L2-logistic, LightGBM and RF-300, each fitted once on L₀ (B0 for each family). RF is a classifier baseline only; it joins the committee only in A11 (23.9 s per fit in the timing pilot).
- **E1 (optional extension).** A group-aware / distributionally robust classifier (group = source clade) trained on L₀ ∪ Aᵣ under random acquisition. It is a baseline, not an assumed improvement, and it does **not** drop lineage-associated features.
- **E2 (optional extension, if compute allows).** A genomic foundation-model embedding as features for the best acquisition arm.

The user's six-approach comparison maps as follows:
- random → B1;
- uncertainty-only → B3;
- committee disagreement → B4;
- diversity-only → B7/B2/B10;
- uncertainty + diversity → B12 and A1;
- combined → LICA.

The larger set is kept because weak baseline sets inflate AL gains (Munjal et al. 2022; Bahri et al. 2022).

Ablations of LICA (all on confirmatory units, reported as secondary except A1 for H4):
- **A1:** β = 0, γ = 0 (H4).
- **A2:** β = 0 only.
- **A3:** γ = 0 only.
- **A4:** no residualisation (z = g). This is the decisive test of the confounding claim.
- **A5:** published catalogue in place of source-derived.
- **A6:** pangenome-Jaccard similarity in place of phylogenetic distance. It is a proxy, not equivalent to phylogenetic distance.
- **A7:** aⱼ = 1 (no uncertainty weighting).
- **A8:** importance-weighted refit.
- **A9:** Saerens prior-shift correction.
- **A10:** b = 5 (R = 20).
- **A11:** RF added to the committee.
- **A12:** LICA + δ·N(x) genomic-novelty term (δ = 1), the user's N(x).

Ablations run to B = 100 only (compute).

### 5.2 Splits and leakage controls (frozen)
1. **Pool/test split inside a target clade:** grouped by within-clade clusters (single-linkage on core-SNP distance, threshold fixed per species from the source-clade distance distribution, 5th percentile), 70% pool / 30% test. There are 20 seeds per unit (split plus bootstrap). Test isolates never enter the pool or any unsupervised step: Φ, σ, clustering and PARNAS use pool tips only.
2. Hyperparameters are tuned once per pair by grouped CV on **source clades only**, then frozen. No retuning in the loop.
3. All supervised preprocessing (variance/χ² filter, scaling, calibration) is refitted on Lᵣ only, every round.
4. The catalogue is derived from source labels only (primary). The published-catalogue circularity is disclosed.
5. Acquisition constants (β, γ, λ, k, b, σ rule, catalogue thresholds) are fixed in this document.
   - Any change is allowed only through (a) **source-domain pseudo-target simulations**, the primary route, or (b) the development pair, the independent check.
   - In (a), one source clade is held out as a pseudo-target, its labels are acquired from its own pool, and it is scored on its own held-out part. This uses no target-clade labels at all.
   - Every change is logged and completed before the freeze tag. Constants are never tuned on target-test labels.
6. The ceiling (oracle trained on L₀ ∪ all of U) is computed for gap-closure reporting and for the K2 headroom gate. It never informs strategy choices.
7. Code, config and data hashes are git-tagged ("lgal-freeze1") before any confirmatory run. Every deviation goes in an amendments log (as in A1–A47).

### 5.3 Endpoints
**Budgets:** curves are evaluated every 10 labels to B = 200. Reporting checkpoints are B ∈ {10, 25, 50, 100, 200}.

**Primary:** normalised area under the learning curve of target-test AUROC over budgets {0, 10, …, 100} (trapezoid, divided by 100), as the paired difference LICA − comparator.

*Why AUROC rather than the user's AUPRC as primary:*
- Target prevalence spans 0.043–0.653 across the 11 units (§4.2). AUPRC's chance level equals prevalence.
- The confirmatory test pools paired differences across units, so AUPRC differences would be weighted by each unit's metric scale rather than by evidence.
- McDermott et al. (2024) argue that AUPRC is not generally superior under class imbalance and can favour gains in subpopulations with more frequent positives. Saito & Rehmsmeier (2015) argue that PR plots are more informative on imbalanced data.
- Within a unit the test set is fixed, so paired AUPRC differences are valid there. AUPRC is therefore the key per-unit secondary. The resistant-class safety question is answered by FSR and sensitivity.

**Key secondary:**
- AULC of AUPRC (0–100), per unit, plus **AUPRC lift** = AUPRC − prevalence.
- AULC of AUROC over 0–200 (secondary window; pool exhaustion caveat in §4.2).
- AULC of the Brier score.
- Gap closure at B = 100: (AUC_B − AUC_0)/(AUC_ceiling − AUC_0).
- **Labels-to-target**, both forms pre-specified: (i) labels to reach 50% gap closure; (ii) labels to reach the source-pool grouped-CV AUROC (absolute target). Censored at 200.
- **FSR (false-susceptible rate)** = resistant test isolates predicted S / all resistant test isolates (= 1 − sensitivity). It is computed at a probability threshold fixed from source-only calibration before acquisition. If any reject option is ever used, coverage is reported alongside, so FSR cannot be lowered by abstaining.
- Sensitivity, specificity, **MCC**, **balanced accuracy** at the same fixed threshold; sensitivity/specificity also at 0.5 after Platt calibration on Lᵣ.
- **ECE** (expected calibration error, 10 equal-mass bins).
- For TB: specificity among catalogue-negative target isolates.

**Mechanistic secondary:**
- the share of acquired isolates that form within-sub-clade discordant pairs at a V allele (does D do what it claims?);
- the post-acquisition error on carriers of the top-20 V alleles.

**Secondary transfer experiment** (exploratory; not in the Holm family):
- For each pair and each ordered pair of eligible target clades (A, B), acquire up to 100 labels from A's pool with each strategy.
- Score on B's test split. B's labels are never acquired.
- Report ΔAULC-AUROC vs random. This asks whether labels bought in one new lineage help another.

**Descriptive only:** relative AULC improvement vs random (the user's 20% figure). It is not a success criterion (§5.4).

### 5.4 Statistics
- **Unit:** pair × target clade (11 confirmatory units). Within a unit, average over the 20 seeds.
- **Test:** one-sided exact sign-flip permutation test on the 11 unit means (2¹¹ = 2,048 sign patterns). The 95% CI comes from a hierarchical bootstrap (units, then seeds; 10,000 draws).
- **Multiplicity:** Holm across H1–H4 at α = 0.05.
- **Minimal important difference** (declared now, to interpret CIs): ΔAULC-AUROC = 0.01.
- **Why not a 20% relative-improvement target.**
  - The AULC includes the shared budget-0 level, so a 20% relative gain needs an average gain of 20% of random's mean level across every budget, including the earliest ones. Illustrative arithmetic, not data: if random averaged 0.5, that is +0.10 at every budget.
  - Verified literature reports modest or inconsistent AL gains over random: margin matches or beats all others on 69 tabular datasets (Bahri et al. 2022); "inconsistent gain over random sampling" (Munjal et al. 2022); an "inconsistent and contradictory" literature (Lüth et al. 2023).
  - The relative figure is reported, never used as a criterion.
- **Outer splits.** ≥5 outer (clade) splits are used where lineages support them. Only K. pneumoniae–gentamicin has 5 eligible target clades; E. coli–cipro and S. enterica–cipro have 3 each. The 20 within-clade seeds are not independent outer splits. The ≥40 R / ≥40 S rule is **not** loosened to reach 5. This is reported as a limitation.
- **Phylogenetic dependence.** Isolates within a clade are not independent (Huang et al. 2026, preprint, abstract read). The clade is therefore the inferential unit, and seeds are averaged within it.
- **Power:** estimated from development-pair seed and unit variance before the freeze. If the projected power for MID = 0.01 is below 0.6, we add units by raising b·R or adding a 4th pair, decided before freeze.
- **Reporting:** all arms, all units, learning curves with seed bands, and negative results as they fall. Reporting follows the AL-evaluation cautions of Munjal et al. 2022 and Lüth et al. 2023: tuned baselines, multiple seeds, and the same training pipeline for all arms.

---

## 6. Feasibility and compute
- **Model fits** (measured; synthetic labels; 1 core): one committee fit ≈ 5 × 2.1 s + 0.5 s ≈ 11 s. One run (10 rounds) ≈ 2 min including acquisition.
- **Confirmatory volume (v2):** 11 units × 20 seeds × 17 acquisition arms (B0–B15 + LICA) ≈ 3,740 runs. Each run is ≈ 4 min at 20 rounds (scaled linearly from the measured ≈ 2 min for 10 rounds), giving ≈ 250 core-h.
- **Other volume:** ablations (12 arms, to B = 100) ≈ 90 core-h; development pair plus source-domain pseudo-target simulations ≈ 50 core-h; transfer scoring and R0/classifier baselines ≈ 5–10 core-h.
- **Total ≈ 400 core-h.** On the 8-core box that is ≈ 50 h wall time. Kaggle CPU sessions can share it.
- All of this is an **extrapolation** from one synthetic-label timing on E. coli. K. pneumoniae and S. enterica pools differ in size, and B15 (CDmean) cost is **not measured**. If the total exceeds the budget, drop B13/B15 first, then cut seeds to 10 before freeze; never after.
- **AMRFinderPlus:** E. coli BV-BRC 2,896 + K. pneumoniae ≤3,204 + S. enterica ≤3,924 genomes, about 5.5 MB each (one measured). Download is about 55 GB in total, streamed and deleted after annotation. Runtime per genome is **not yet measured**; benchmark 20 genomes in week 1. If it exceeds 3 min per genome, drop to two confirmatory pairs.
- **TB arm:** reuses the existing Stage-1 feature matrix and scorer. No downloads.
- **People:** 2 students, matching the user's split.
  - Student 1 (biology/data): data provenance, label audit, AMRFinderPlus, catalogue, lineage groups, R0 and baseline reproduction, biological interpretation.
  - Student 2 (AI/experiments): AL engine, committee, objectives, retraining loop, statistics, plots.
  - Both review the splits, understand the hypotheses, can reproduce the main results, and write.

## 7. Prior work and novelty

The full record is in `lit/NOVELTY_AUDIT_LOG.md` (queries, hit counts, dates). Verdicts and the closest-papers table are in `NOVELTY_FINAL.md`.
- **Reached:** PubMed, Europe PMC, bioRxiv via Europe PMC, arXiv, Crossref and OpenAlex (15 Nov 2026), and Semantic Scholar (17 Nov 2026, 1 of 16 queries; the rest rate-limited).
- **Not reached:** Google Scholar and IEEE Xplore (blocked pages saved). Scopus was not attempted.

### 7.1 Closest prior work
| Topic | Closest work found | Overlap with LICA |
|---|---|---|
| Adaptive isolate selection for AMR phenotyping | **BASS-GWAS** (Helekal et al. 2026, bioRxiv, full text read): Bayesian adaptive design, EIG over a sparse whole-genome regression with lineage effects; *N. gonorrhoeae*; batches of 8 (4–20 tractable); goal is causal-locus recovery vs random | **Closest.** Same principle as D (information-optimal, lineage-adjusted selection). Differs in goal (GWAS, not held-out-lineage prediction), lack of source→target shift, baselines (random only) and prior (no catalogue) |
| Training-set design under population structure | CDmean/PEVmean (Rincent et al. 2012); stratified CDmean under structure (Isidro et al. 2015); targeted design using test genotypes (Akdemir & Isidro-Sánchez 2019); review (Berro et al. 2019) | One-shot design in plant/animal breeding. Targeted design is the non-adaptive analogue of EPIG and of our pool-genotype use. B15 tests CDmean |
| AL for pathogen genotype→phenotype | Wu, Walsh & Rosenfeld 2010 (abstract read; closed access): combinatorial filtering + AL to choose strains/mutagenesis experiments for viral determinant identification | Determinant identification, viral; no lineage shift or batch/phylogeny term visible in the abstract |
| Rule + AL hybrids | Nashaat et al. 2018 (abstract read): data programming then AL; KAL (Ciravegna et al. 2023); Active WeaSuL (Biegel et al. 2021) | Rule-disagreement acquisition **not novel** |
| Genotype–phenotype discordance | Cheon et al. 2026 (Brief Bioinform; discordance analysis + ML, 20,296 genomes, phylogeny-blocked CV); Doolan 2026 (narrative review, discordance-directed testing in MTBC; peer-review status **unverified**) | Discordance studied post hoc or conceptually; not used as an AL signal |
| TB variants of uncertain significance | FARM (Tasmin … Green 2026, preprint) | Variant-level prioritisation, not isolate-level AL |
| AL in TB/antibiotics | Serrano … Farhat 2026 (preprint): AL for whole-cell compound screening, OOD | Compounds |
| Uncertainty-weighted diversity under shift | CLUE; Cluster-Margin; BADGE; SIMILAR | High overlap with FL. **Not novel** |
| Target-aware acquisition | EPIG (Bickford Smith et al. 2023) | Baseline B6 and H3 |
| Phylogenetic representative selection | PARNAS; Treemmer; greedy PD (Steel 2005; Pardi & Goldman 2005) | High overlap with diversity. PARNAS is baseline B10 |
| Identifiability / spurious features in AL | Causal-BALD (Jesson et al. 2021); Tamkin et al. 2022 | Same principle as D; no AMR instantiation found |
| Lineage effects in bacterial GWAS | Earle et al. 2016 | Motivation for lineage adjustment |
| AMR models (not AL) | Yu et al. 2025; AMR-GNN 2026; ALPAR 2026; Nair et al. 2026; Li et al. 2026; Lüftinger et al. 2021 | Predictor side |

### 7.2 Novelty verdicts (final for v2; see `NOVELTY_FINAL.md` for kill conditions)
| Claim | Verdict | Defensible wording (short form) |
|---|---|---|
| C1 AL benchmark for AMR phenotype prediction under lineage shift | **Partly novel** (application/benchmark) | "We found no prior study that benchmarks AL for predicting isolate-level AMR phenotypes in held-out bacterial lineages; the closest work (BASS-GWAS) selects isolates for locus mapping." |
| C2 Uncertainty + mechanism + diversity combined | **Not novel** | "LICA combines established acquisition components." |
| C3 Residualised D-optimal contrast term | **Partly novel** (was "candidate novelty") | "We adapt lineage-adjusted optimal design (BASS-GWAS; CDmean) into a monotone-submodular batch term for prediction-oriented AL, restricted to catalogue-uncertain and unlisted variants." |
| C4 Three-state source-derived catalogue prior | **Partly novel** (design) | "A leakage-free three-state catalogue call used as an acquisition signal; unlisted variants are never neutral." |
| C5 Mechanism-disagreement selection (user's M) | **Not novel** as a concept | "We weight acquisition by predictor–catalogue disagreement." |
| C6 TB L2 repair | **Novel question; post hoc** | "Post hoc demonstration", never "validation". |

### 7.3 Before submission
1. Run the 16 audit queries on Google Scholar and IEEE Xplore manually from a normal browser, and export the records into `lit/NOVELTY_AUDIT_LOG.md`. Also complete Semantic Scholar.
2. Read Wu 2010 and Nashaat 2018 in full if library access allows (closed access; no purchase or sign-up without the user's OK).
3. Get Argon's critique (`/workspace/gemini_ask/prompt11.txt`) and cross-check every point against sources.
4. Re-run §7.2 after results. A4 or B14 failing removes the C3 method claim (K6, K7).

## 8. Timeline (16 weeks)
| Wk | Deliverable | Gate |
|---|---|---|
| 1 | Environment; AMRFinderPlus organism-list check; 20-genome runtime benchmark; BV-BRC download script (public API). **Novelty audit, part 1:** Google Scholar and IEEE Xplore manual search with records exported | K1, K8 |
| 2 | **Novelty audit closed; go/no-go.** Pair freeze; candidate gene lists per drug; development pair drawn | K8 |
| 3–4 | Download plus AMRFinderPlus for confirmatory pairs; source-derived catalogue; three-state calls; QC (call rate ≥95%). **Tasks, splits and budgets frozen by end of week 4** | K1 |
| 5–6 | Reproduce source-only LR, LightGBM and RF baselines and R0 (rule-only). Headroom gate (source-only vs ceiling). AL engine: committee, refit, logging; B0–B4 | K2, K3 |
| 7–8 | B5–B15 and LICA with unit tests (submodularity checked by brute force on toy sets). Source-domain pseudo-target simulations; development-pair runs; power estimate; constants frozen | K4 |
| 9 | **Freeze tag lgal-freeze1**; pre-registration document | — |
| 10–11 | Confirmatory runs to B = 200 (≈250 core-h) | — |
| 12 | Ablations (incl. A12); transfer experiment; TB arm (post hoc); E1/E2 if time | K6, K7 |
| 13 | **Statistics and error analysis.** An open-data independent cohort is added only if it needs no sign-up or access request; otherwise skipped | — |
| 14–15 | Paper (IEEE, 5–6 pages) plus thesis chapter; reproducibility package rerun in a clean environment | — |
| 16 | Guide review; venue decision based on the actual evidence | — |

## 9. Risks and kill criteria
| ID | Trigger (pre-specified) | Action |
|---|---|---|
| K1 | AMRFinderPlus cannot call the drug's point mutations for an organism, or call rate <95%, or runtime >3 min/genome | Replace the pair by the next eligible one in §4.2 order; if none, run 2 pairs and declare it |
| K2 | Headroom: source-only AUROC within 0.02 of the ceiling in ≥2 of a pair's target clades | Drop the pair (AL cannot show gains); replace per §4.2 |
| K3 | Random-sampling gap closure at B = 100 is <20% on the development pair | Make 0–200 the primary AULC window for all pairs, decided before freeze (runs already go to 200) |
| K4 | On the development pair, LICA ≤ random on mean ΔAULC | Do not tune on confirmatory data. Either (a) report the negative result as the paper (AL under lineage shift with honest baselines), or (b) redesign once on the development pair only and log it |
| K5 | Any step would need a sealed INH/RIF outer label, an external sign-up or a paid source | Forbidden; stop and ask the user |
| K6 | A4 (no residualisation) ≥ LICA | Drop the confounding-specific method claim; report LICA as an engineering combination |
| K7 | B14 (D-only design arm) ≥ LICA on the primary endpoint | Drop the claim that the AL wrapper adds value beyond lineage-adjusted optimal design. Report D as the useful component, credited to optimal-design prior work |
| K8 | The week 1–2 Google Scholar / IEEE Xplore audit finds a study of AL or adaptive design for AMR phenotype *prediction* across lineages or clades | Revise the research question before implementation (e.g. reposition as replication or extension); log it |

Other risks:
- **Few units (11):** limited power. The CI and MID make this transparent. Only one pair reaches ≥5 outer clade splits.
- **Phenotype heterogeneity:** labs and standards are mixed (`SIR_criterion`: missing 1,525, EUCAST 1,135, CLSI 288 among E. coli ciprofloxacin metadata rows, 1,716 blank); sensitivity analysis restricted to EUCAST-labelled isolates.
- **Simulation ≠ lab:** AL here simulates label acquisition from already-measured phenotypes. Real savings would need a prospective study. No clinical claim is made.
- **Predictive association ≠ causation:** D targets statistical identifiability of allele effects given lineage. It does not make any feature causal. The paper says "association after phylogenetic adjustment".

## 10. Hard rules restated (user's verbatim constraints apply)
No invented citations, results, sizes or statistics: every number here is sourced or marked unverified. No tuning on test sets. No suppression of every lineage-associated feature (lineage-associated features stay in the model; LICA changes which labels are bought, not which features exist). Unlisted variants are never neutral. No causal language for predictive associations. No clinical-validation claim. No seal is touched; no external sign-up; nobody is contacted.

## 11. Venues
- **Candidates (user's list):** Bioinformatics Advances, BMC Bioinformatics, Microbiology Spectrum, IEEE BIBM.
- **Preference:** the user wants an IEEE paper of 5 pages (6 max), so IEEE BIBM is the best match. BIBM's page limits and 2027 deadlines are **unverified**.
- The venue is chosen in week 16 from the actual evidence. No publication is promised.

---

## Appendix A. Verification of the user proposal's citations (15 Nov 2026)
| # | Citation as given | Verified metadata | Claim check |
|---|---|---|---|
| 1 | Yu, Wheeler & Barquist, PLOS Biol, Dec 2025 | "Biased sampling driven by bacterial population structure confounds machine learning prediction of antimicrobial resistance", PLOS Biol 23(12): e3003539, published 16 Dec 2025, doi 10.1371/journal.pbio.3003539 (Crossref) | "Over 24,000 genomes, five pathogens": matches the abstract, but the released post-CheckM metadata total 23,948 genomes. "27 antibiotics": matches (TS1 has 27 drug labels, though amoxicillin_clavulanate and amoxicillin_clavulanic_acid look like one drug from two sources). "Larger training sets fail to rescue performance": matches. 1,000-genome / 80% exclusion: matches (full text). Data, code and intermediate results released: matches (GitHub, Mendeley v3, Zenodo). Feature types are Roary SNP-sites core SNPs and Roary presence/absence (not Panaroo) |
| 2 | AMR-GNN, Nat Commun 2026 | Nguyen HA, Peleg AY, … Green AG, Song J, Dowe DL, Macesic N. Nat Commun 17:3555, published 6 Mar 2026, doi 10.1038/s41467-026-69934-8 | Accurate: multiple genomic representations plus GNN. Developed on *P. aeruginosa*, with follow-up validation on "the largest publicly available dataset spanning both Gram-negative and Gram-positive pathogens" (abstract) |
| 3 | IEEE few-shot meta-learning (ieeexplore 11689419) | Nair N, Saha N, Satish P, Sai PN, Srikanth S, Das B. 2026 11th ICMLT, pp. 689–696, doi 10.1109/ICMLT69916.2026.11689419 | **Partly inaccurate as summarised.** It does evaluate several meta-learner families (metric, optimisation, context, Bayesian). But the task is few-shot classification of *AMR mechanism classes of resistance-gene sequences* (MEGARes → CARD/NDARO), not isolate-level phenotype prediction from genomes. It is not a competitor for label-efficient isolate phenotyping |
| 4 | DNABERT-2 for K. pneumoniae gentamicin (unnamed) | Li J, Xue S, Hou L, … Liu X. Microbiol Spectr 14:e01906-25 (2026), doi 10.1128/spectrum.01906-25 | Accurate (DNABERT-2-117M, tokenisation study; 5-fold CV plus hold-out). "Prospectively compared" in its abstract refers to tokenisation strategies, not prospective clinical testing |
| 5 | Briefings in Bioinformatics, July 2026, 20,296 genomes | Cheon NJ, Cuong Nguyen X, Unno T. Brief Bioinform 27: bbag451 (July 2026), doi 10.1093/bib/bbag451 | Accurate: 20,296 genomes from five WHO priority species; promoter, RBS, codon, mobile-element and point-mutation features; phylogeny-blocked CV |
| 6 | ALPAR, Bioinformatics 2026 | Yurtseven A, Joeres R, Kalinina OV. Bioinformatics 42(8): btag545, doi 10.1093/bioinformatics/btag545 | Accurate: automated pipeline (FASTA → ML tables, ML, GWAS, phylogeny-based mutation analysis); won CAMDA 2024 and placed 3rd in 2025 (per abstract) |
| — | "Recent systematic reviews" (unnamed) | Not identifiable from the truncated text | **Unverified** |
| — | AMRFinderPlus "(Frontiers)" link | The primary citation is Feldgarden et al. 2021, Sci Rep 11:12728, doi 10.1038/s41598-021-91456-0 | Use the primary paper |

## Appendix B. Verification status of every number and citation claim (21 Nov 2026)

Legend:
- **V-recheck**: recomputed or re-read on 21 Nov 2026.
- **V-v1**: verified in the 15 Nov session, with the file named; not recomputed.
- **Est.**: estimate or extrapolation.
- **Unverified**: not checked, or no source.

### B.1 Data counts
| Number / claim | Status | Source |
|---|---|---|
| Released post-CheckM genomes: K. pneumoniae 3,204; S. enterica 3,924; S. aureus 3,796; S. pneumoniae 7,188; E. coli 5,836; total 23,948 | V-recheck | unique `genome_id` in `data/AMR_prediction/metadata/*_checkm.tsv` |
| E. coli core SNPs 320,302 sites; alignment 1,299,212 bp; 1,474 core genes | V-v1 | `data/mendeley_ecoli/extend_E_coli.vcf.gz`, `core_alignment_header.embl` (sha256 in `sha.txt`) |
| E. coli pangenome 107,748 gene clusters | V-v1 | `gene_presence_absence.Rtab.gz` |
| *gyrA* absent from the E. coli core alignment | V-recheck | `grep -c gyrA core_alignment_header.embl` = 0 |
| E. coli–cipro 4,576 genomes; R 1,369 / S 3,184 / I 23 | V-v1 (4,576 re-seen in `pilot/timing_log.txt`) | `clade_split/extend_E_coli/train_test_split_ciprofloxacin.tsv` |
| Clade R/n: clade_1 39/1,554; clade_2 273/837; clade_3 259/732; training 525/811; val 273/642 | V-recheck | `data/eligibility_table.txt` |
| BV-BRC subset 2,896 (R 1,003 / S 1,893); clade_1 28/783, clade_2 179/325, clade_3 220/352, training 349/154, val 227/279 (R/S) | V-recheck | `data/ecoli_cipro_bvbrc_subset.txt` |
| 1,680 ENA-read genomes (R 366 / S 1,291 / I 23) | V-v1; arithmetic consistent (4,576 − 2,896; 1,369 − 1,003; 3,184 − 1,893) | metadata `source` field |
| clade_4 has 907 genomes but no cipro rows; reason | Count V-v1; **reason unverified** | `clades.txt` |
| P(R) 2.5% (clade_1) to 65% (training) | V-recheck | 39/1,554; 525/811 |
| Eligible target clades: E. coli–cipro 3, K. pneumoniae–gentamicin 5, K. pneumoniae–meropenem 5, S. enterica–cipro 3, S. pneumoniae–erythromycin 4 | V-recheck | `data/eligibility_table.txt` |
| Target prevalence table (§4.2), 0.043–0.653; pool sizes ≈221–759 | V-recheck (pool = 0.7 × n, Est.) | `data/eligibility_table.txt`, `ecoli_cipro_bvbrc_subset.txt` |
| `SIR_criterion` among 4,666 E. coli cipro metadata rows: blank 1,716, "missing" 1,525, EUCAST 1,135, CLSI 288, eucast_clsi 2 | V-recheck | `metadata_extend_E_coli_checkm.tsv` |
| BV-BRC genome ≈ 5.5 MB | V-v1 (one genome) | v1 test download |
| ≈55 GB total download | Est. ((2,896 + 3,204 + 3,924) × 5.5 MB) | arithmetic |
| AMRFinderPlus runtime per genome; point-mutation support per organism | **Unverified** (week-1 gate K1) | — |
| TB ETH cohort L1 598/127, L2 4,112/627, L3 836/52, L4 5,768/779 (n/R) | V-recheck | `/workspace/lineageguard/paper/FACTS.md` line 23 |
| WHO 3rd-ed. grading of S266R, N345K, A381P, P334A as uncertain | V-v1 | `paper/FACTS.md` §8 |

### B.2 Measured timings and estimates
| Number | Status | Source |
|---|---|---|
| LightGBM 200 rounds 2.13 s; 500 rounds 3.8 s; L2-logit 0.47 s; EN-logit (saga) 5.78 s, not converged; RF-300 23.92 s (4,576 × 5,000 features, 1 core, synthetic labels) | V-recheck | `pilot/timing_log.txt` |
| Committee fit ≈ 11 s; run ≈ 2 min (10 rounds), ≈ 4 min (20 rounds) | Est. | from the timing log |
| ≈ 400 core-h total; ≈ 50 h on 8 cores | Est. | §6 |
| A batch selection takes "seconds" | Est., **not measured** | §3.3 |

### B.3 Constants and statistical design (declared, not empirical)
β = γ = λ = 1; δ = 1 (A12); k = 10; b = 10; R = 20; 20 seeds; 70/30 split; MID 0.01; Holm over H1–H4; 2¹¹ = 2,048 sign patterns; 10,000 bootstrap draws; catalogue thresholds (PPV bound > 0.5 / < 0.1, ≥ 5 solo carriers); κ ≥ 0.99 stopping. These are **design choices fixed a priori**, not findings. The power threshold of 0.6 is a declared rule.

### B.4 Citation claims
| Claim in the plan | Status | Source |
|---|---|---|
| Yu et al. 2025: models "conflate lineage-associated markers with genuine indicators of AMR" | V-recheck (quote found) | `lit/yu2025.txt` |
| Yu et al. 2025 metadata, splits and release (Appendix A row 1) | V-v1 | `lit/crossref_verify.txt`, GitHub clone 9445c16 |
| BASS-GWAS: EIG over a sparse whole-genome regression with lineage effects (low-rank phylogenetic correlation); batches 4–20; 800 isolates at 10% resistance; seed 8, batches of 8 × 9 = 72; tetracycline locus within 4 batches in all BAD replicates vs 30% of random replicates by batch 9 | V-recheck (full text) | `lit/audit/bass.xml.txt` |
| BASS-GWAS code availability | **Unverified** | — |
| Isidro 2015, Akdemir 2019, Rincent 2012 statements | V-recheck (abstracts) | `lit/audit/closest_abstracts.txt` |
| Berro 2019 (review) | Metadata only; abstract not re-read | refs.bib note |
| Earle 2016 | Metadata only; abstract **not read** | refs.bib |
| Wu 2010; Nashaat 2018 | Abstracts only; full text **not read** (closed access) | `lit/audit/wu_nashaat_abstracts.txt` |
| Cheon 2026: 20,296 genomes, 5 species, phylogeny-blocked CV | V-recheck (abstract) | `closest_abstracts.txt` |
| Doolan 2026 review content | Abstract read; **peer-review status unverified** | `closest_abstracts.txt` |
| Serrano 2026; Huang 2026; PARNAS (Markin 2023) | V-recheck (abstracts) | `closest_abstracts.txt` |
| FARM: 4,525 uncertain-significance mutations, 696 prioritised | V-recheck (abstract) | `closest_abstracts.txt` (FARM lookup) |
| Bahri 2022 "matches or outperforms all others" (69 OpenML-CC18 datasets) | V-recheck (quote) | `lit/arxiv_abstracts_delta.txt` |
| Munjal 2022 "inconsistent gain over random sampling baseline"; "marginal or no advantage" | V-recheck (quote) | same |
| Lüth 2023 "inconsistent and contradictory" | V-recheck (quote) | same |
| McDermott 2024 (AUPRC not generally superior; can favour subpopulations with more frequent positives) | V-v1 (abstract) | `lit/arxiv_abstracts_delta.txt` |
| Saito & Rehmsmeier 2015 (PR plot more informative under imbalance) | V-v1 (Crossref metadata; claim is the paper's title) | `lit/crossref_verify.txt` / refs.bib |
| Nemhauser 1978 (1−1/e greedy); Shamaiah 2010 (log-det monotone submodular) | Metadata V-v1; results are standard and not re-read | refs.bib |
| Atkinson 2007; Maddison 2000; Jesson 2021; Tamkin 2022; Ciravegna 2023; Biegel 2021; Houlsby 2011; Bickford Smith 2023; Ash 2020/2021; Hacohen 2022; Citovsky 2021; Sener 2018; Kirsch 2023; Prabhu 2021; Kothawade 2021; Bloodgood 2009; Beygelzimer 2009; Saerens 2002; Steel 2005; Pardi 2005; Menardo 2018 | Metadata V-v1; method descriptions from abstracts/known content, not re-read in v2 | refs.bib, `lit/crossref_verify.txt`, `lit/arxiv_verify.txt` |
| CRyPTIC is a major data source for WHO catalogue editions | V-v1 | `role1_tb_micro.md` note (earlier session) |
| Kulkarni 2025 SOLO-style regression grading | V-v1 (metadata) | refs.bib |
| User-proposal citations (AMR-GNN, Nair, Li, Cheon, ALPAR) | V-v1 | Appendix A, `lit/crossref_verify.txt` |
| "Recent systematic reviews" (user proposal) | **Unverified** | not identifiable |
| IEEE BIBM page limits and deadlines | **Unverified** | — |
| "No prior AL benchmark for AMR phenotype prediction under lineage shift" | Supported only for the sources reached; **Google Scholar, IEEE Xplore and Scopus not searched** | `lit/NOVELTY_AUDIT_LOG.md` |

## Appendix C. Files
- `USER_PROPOSAL.md`: user proposal text, with §6–10 verbatim.
- `PROPOSAL_6_10_DELTA.md`: comparison of §6–10 against v1.
- `PLAN_v1.md`: unchanged.
- `NOVELTY_FINAL.md`: closest papers, verdicts, kill conditions.
- `lit/NOVELTY_AUDIT_LOG.md`: queries, hit counts, dates, unreachable sources.
- `lit/audit/`: raw results, BASS-GWAS full text, abstracts.
- `refs.bib`: 77 entries, each verified at the level stated in its note.
- `data/`, `pilot/`, `lit/` as in v1.
- `build/`: scripts that produced this file from PLAN_v1 (reproducible edit trail).
