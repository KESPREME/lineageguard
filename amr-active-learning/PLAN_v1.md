# LineageGuard-AL — Improved research plan v1 (draft for Argon critique)

Prepared 15 Nov 2026 (IST) by Grok (research assistant). No AI is an author. Nobody was contacted. No data-access sign-up was made. No sealed LineageGuard label was opened. No active-learning (AL) result exists yet: every number below is a verified data count, a published figure with its source, or a timing measured on synthetic labels.

Inputs: `USER_PROPOSAL.md` (the user's t59u proposal, truncated at §6). Evidence logs: `lit/` (searches, Crossref/arXiv checks, Yu 2025 full text), `data/` (GitHub clone at commit 9445c16, Mendeley v3 file list, E. coli feature files with sha256 checked), `pilot/timing_log.txt`.

---

## 0. One-paragraph summary

The user's direction is sound: AL for which isolates to phenotype next under lineage shift. Our searches this session found no published AL study for isolate-level WGS-to-AMR phenotype prediction. But the three ingredients are each established (query-by-committee; uncertainty-weighted diversity under domain shift, e.g. CLUE; knowledge/rule-violation acquisition, e.g. KAL), so "combine the three" is a weak claim. The plan below keeps the user's frame. It changes the core contribution to an acquisition term that targets what actually breaks AMR models under lineage shift: **lineage–allele confounding**. Yu et al. 2025 report that models "conflate lineage-associated markers with genuine indicators of AMR". Our own Study G found that L2 false rescues trace to clade-marker *ethA* alleles. Uncertainty and diversity sampling do not, by design, pick isolates that separate an allele's effect from its lineage background. We add a **phylogenetically residualised D-optimal ("contrast") term** over catalogue-uncertain and unlisted variants. In practice it selects closely related isolates that differ at an uncertain allele, the phylogenetic pairwise-comparison idea (Maddison 2000) recast as batch acquisition. The term is monotone submodular, so the whole batch objective has a (1−1/e) greedy guarantee per round. The mechanism signal becomes a **three-state catalogue call** (graded-R / graded-neutral / uncertain-or-unlisted). Unlisted variants are never treated as neutral. A **leakage-free catalogue derived from source lineages only** is the primary mechanism prior. Evaluation is pre-registered, compares against strong baselines (including margin, EPIG, BADGE, PARNAS and "phenotype every VUS carrier"), and uses a frozen development pair for tuning.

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

**Intended contributions, if supported:**
1. The first pre-registered AL benchmark for WGS-AMR phenotype acquisition under lineage shift. "First" is provisional (§7.3).
2. LICA, a monotone-submodular batch objective that adds a phylogenetically residualised D-optimal contrast term over catalogue-uncertain variants to uncertainty-weighted phylogenetic facility location.
3. A three-state, source-derived (leakage-free) catalogue prior that never treats unlisted variants as neutral.
4. A TB link: how many target-lineage phenotypes are needed to repair the documented L2 ethionamide specificity failure (secondary, post hoc).

---

## 3. Method: LICA (Lineage-Informed Contrastive Acquisition)

### 3.1 Setting and notation
- Source labelled set L₀ = {(xᵢ, yᵢ)} from source clades; target clade c is split into pool U and test T (§5.2). y = 1 means resistant (R).
- Round r = 0…R−1: labelled set Lᵣ = L₀ ∪ Aᵣ, where Aᵣ ⊂ U holds the acquired target isolates. Choose a batch Sᵣ ⊂ U \ Aᵣ with |Sᵣ| = b. Primary b = 10 and R = 10, so B = 100.
- Committee: M = 6 members fitted on Lᵣ (5 LightGBM on bootstrap resamples plus 1 L2-logistic). pₘ(x) = P(y = 1 | x) for member m, and p̄ = mean.
- Phylogenetic distance dᵢⱼ: patristic distance on the released IQ-TREE tree pruned to U. Similarity sᵢⱼ = exp(−dᵢⱼ/σ), with σ = median pairwise pool distance.

### 3.2 Signals

**(a) Epistemic uncertainty** (BALD/mutual information via the committee; Houlsby et al. 2011):
I(x) = H(p̄(x)) − (1/M) Σₘ H(pₘ(x)), where H(p) = −p log p − (1−p) log(1−p).
We use I instead of entropy because MICs near the breakpoint give noisy phenotypes (aleatoric noise), and entropy chases those isolates.

**(b) Three-state catalogue call** K(x) ∈ {R⁺, N, U?}:
- R⁺: carries ≥1 determinant graded resistance-associated.
- N: every variant in the candidate genes is graded not-associated, and no determinant is detected.
- U?: carries ≥1 variant in a candidate gene that is graded uncertain *or is unlisted*, or a determinant call is missing or unobservable.

Unlisted variants are never mapped to N. This follows the user's rule against treating unlisted variants as neutral.

- **Primary catalogue: source-derived (leakage-free).** For each variant v in a pre-specified candidate gene list (frozen per drug from AMRFinderPlus or WHO gene lists before any target data are touched), compute on **source labels only**: the carrier count, the PPV among "solo" carriers (no other R⁺ determinant), and an exact binomial lower bound. Grading: R⁺ if the solo-carrier PPV lower 95% bound is >0.5 with ≥5 solo carriers; N if the solo-carrier PPV upper bound is <0.1 with ≥5 solo carriers; otherwise uncertain. Variants unseen in source are unlisted, hence U?. The thresholds are fixed now and loosely modelled on the WHO SOLO logic; they are not tuned.
- **Secondary catalogue: published.** AMRFinderPlus (database version frozen) for the Yu-benchmark pairs; WHO 2nd edition for TB (the version our paper used); WHO 3rd edition as a sensitivity arm. **Leakage caveat:** CRyPTIC is a major data source for the WHO editions (our verified note in `role1_tb_micro.md`), so published TB grades partly encode the pool's own labels. That is why the source-derived catalogue is primary.

**(c) Rule–model disagreement** for graded isolates: d(x) = |p̄(x) − π_K(x)|, where π_K is the source-estimated P(R | K) for K ∈ {R⁺, N}, and d = 0 for U?. A large d on an R⁺ isolate flags a model that is overriding a known determinant, either a lineage shortcut or genuine low penetrance in this background.

**(d) Contrast vector** for confounding:
- Let V be the set of uncertain or unlisted variants with ≥3 carriers in U, capped at the 200 with most target carriers.
- gᵢ ∈ {0,1}^|V| is isolate i's indicator vector.
- Φ is the n_U × k matrix of the top k = 10 principal coordinates of the pool distance matrix (unsupervised, pool genotypes only).
- Residualise: zᵢ = (I − Φ(ΦᵀΦ)⁻¹Φᵀ)ᵢ· G, where G stacks the gᵢ row-wise. Then scale columns by √(target carrier count) so that prevalent alleles count more.
- Fisher weight wᵢ = p̄ᵢ(1 − p̄ᵢ), the logistic information weight at the current fit.

### 3.3 Batch objective
For a candidate batch S (with Aᵣ the already-acquired set):

F(S) = FL(S) / FL* + β · D(S) / D*, where

- FL(S) = Σ_{j∈U} aⱼ · max_{i ∈ S ∪ Aᵣ} sᵢⱼ is uncertainty-weighted phylogenetic facility location, with weights aⱼ = I(xⱼ) · (1 + γ · d(xⱼ)).
- D(S) = log det(λI + Σ_{i ∈ Aᵣ ∪ S} wᵢ zᵢ zᵢᵀ) − log det(λI + Σ_{i ∈ Aᵣ} wᵢ zᵢ zᵢᵀ) is the residualised D-optimal contrast gain.
- FL* and D* are each term's maximum singleton value this round (positive constants).
- Fixed a priori: β = 1, γ = 1, λ = 1, k = 10, b = 10.

**Guarantee.** FL with nonnegative weights is monotone submodular (facility location). D is monotone submodular because log det(λI + Σᵢ wᵢ zᵢ zᵢᵀ) is monotone submodular in the added set (the log-det sensor-selection result; Shamaiah et al. 2010). A nonnegative sum of monotone submodular functions is monotone submodular, so lazy greedy reaches ≥(1−1/e)·OPT for each round's F (Nemhauser et al. 1978). **Scope of the claim:** this holds per round with fixed weights. We do not claim adaptive-submodular guarantees across rounds, because weights change after refits.

**Why D targets confounding, in plain terms.** If an allele occurs only in one sub-clade, its column is almost explained by Φ, so z is near zero and labelling carriers adds little information about the allele *beyond lineage*. D is largest for sets in which an allele varies *within* phylogenetic background, i.e. sister isolates that differ at the allele. This is the logic of phylogenetic pairwise comparisons (Maddison 2000) and of the overlap and identifiability argument in Causal-BALD (Jesson et al. 2021). Residualising on k principal coordinates only approximates Ds-optimality for the variant coefficients given lineage effects (Atkinson et al. 2007). We state it as an approximation.

**Refit.** At each round the committee is refitted on L₀ ∪ Aᵣ with the frozen source-tuned hyperparameters. Feature filtering (variance filter plus χ² top-5,000) is refitted on the labelled set only. Target labels carry sample weight 1 (primary). Importance weighting (Beygelzimer et al. 2009 style; domain classifier on genotypes) and prior-shift correction (Saerens et al. 2002) are ablations.

**Complexity.** For each candidate, the FL gain is O(|U|) and the D gain is O(|V|²) via rank-one updates. With |U| ≈ 350–1,400 and |V| ≤ 200, a batch takes seconds.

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
| **LICA** | §3.3 | this work |

Ablations of LICA (all on confirmatory units, reported as secondary except A1 for H4):
- **A1:** β = 0, γ = 0 (H4).
- **A2:** β = 0 only.
- **A3:** γ = 0 only.
- **A4:** no residualisation (z = g). This is the decisive test of the confounding claim.
- **A5:** published catalogue in place of source-derived.
- **A6:** feature-Jaccard similarity in place of phylogenetic distance.
- **A7:** aⱼ = 1 (no uncertainty weighting).
- **A8:** importance-weighted refit.
- **A9:** Saerens prior-shift correction.
- **A10:** b = 5 (R = 20).
- **A11:** RF added to the committee.

### 5.2 Splits and leakage controls (frozen)
1. **Pool/test split inside a target clade:** grouped by within-clade clusters (single-linkage on core-SNP distance, threshold fixed per species from the source-clade distance distribution, 5th percentile), 70% pool / 30% test. There are 20 seeds per unit (split plus bootstrap). Test isolates never enter the pool or any unsupervised step: Φ, σ, clustering and PARNAS use pool tips only.
2. Hyperparameters are tuned once per pair by grouped CV on **source clades only**, then frozen. No retuning in the loop.
3. All supervised preprocessing (variance/χ² filter, scaling, calibration) is refitted on Lᵣ only, every round.
4. The catalogue is derived from source labels only (primary). The published-catalogue circularity is disclosed.
5. Acquisition constants (β, γ, λ, k, b, σ rule, catalogue thresholds) are fixed in this document. Any change is allowed only on the development pair, logged, and completed before the freeze tag.
6. The ceiling (oracle trained on L₀ ∪ all of U) is computed for gap-closure reporting and for the K2 headroom gate. It never informs strategy choices.
7. Code, config and data hashes are git-tagged ("lgal-freeze1") before any confirmatory run. Every deviation goes in an amendments log (as in A1–A47).

### 5.3 Endpoints
- **Primary:** normalised area under the learning curve of target-test AUROC over budgets {0, 10, …, 100} (trapezoid, divided by 100), as the paired difference LICA − comparator.
- **Key secondary:**
  - AULC of the Brier score.
  - Gap closure at B = 100: (AUC_B − AUC_0)/(AUC_ceiling − AUC_0).
  - Labels needed to reach 50% gap closure.
  - Sensitivity and specificity at a probability threshold of 0.5 after Platt calibration on Lᵣ.
  - For TB: specificity among catalogue-negative target isolates.
- **Mechanistic secondary:** the share of acquired isolates that form within-sub-clade discordant pairs at a V allele (does D do what it claims?), and the post-acquisition error on carriers of top-20 V alleles.

### 5.4 Statistics
- **Unit:** pair × target clade (11 confirmatory units). Within a unit, average over the 20 seeds.
- **Test:** one-sided exact sign-flip permutation test on the 11 unit means (2¹¹ = 2,048 sign patterns). The 95% CI comes from a hierarchical bootstrap (units, then seeds; 10,000 draws).
- **Multiplicity:** Holm across H1–H4 at α = 0.05.
- **Minimal important difference** (declared now, to interpret CIs): ΔAULC-AUROC = 0.01.
- **Power:** estimated from development-pair seed and unit variance before the freeze. If the projected power for MID = 0.01 is below 0.6, we add units by raising b·R or adding a 4th pair, decided before freeze.
- **Reporting:** all arms, all units, learning curves with seed bands, and negative results as they fall. Reporting follows the AL-evaluation cautions of Munjal et al. 2022 and Lüth et al. 2023: tuned baselines, multiple seeds, and the same training pipeline for all arms.

---

## 6. Feasibility and compute
- **Model fits** (measured; synthetic labels; 1 core): one committee fit ≈ 5 × 2.1 s + 0.5 s ≈ 11 s. One run (10 rounds) ≈ 2 min including acquisition.
- **Confirmatory volume:** 11 units × 20 seeds × 15 arms ≈ 3,300 runs ≈ 110 core-h. Ablations (11 arms) add ≈ 80 core-h, and the development pair ≈ 30 core-h. **Total ≈ 220 core-h.** On the 8-core box that is ≈ 28 h wall time. Kaggle CPU sessions can share it. This is an extrapolation from one timing on E. coli; K. pneumoniae and S. enterica pools differ in size.
- **AMRFinderPlus:** E. coli BV-BRC 2,896 + K. pneumoniae ≤3,204 + S. enterica ≤3,924 genomes, about 5.5 MB each (one measured). Download is about 55 GB in total, streamed and deleted after annotation. Runtime per genome is **not yet measured**; benchmark 20 genomes in week 1. If it exceeds 3 min per genome, drop to two confirmatory pairs.
- **TB arm:** reuses the existing Stage-1 feature matrix and scorer. No downloads.
- **People:** 2 students. Student A owns data, the catalogue and AMRFinderPlus. Student B owns the AL engine, baselines and statistics. Both write.

## 7. Prior work and novelty

### 7.1 Closest prior work (searched 15 Nov 2026: Europe PMC title/abstract queries, arXiv API, web search; logs in `lit/`)
| Topic | Closest work found | Overlap with LICA |
|---|---|---|
| AL for isolate-level WGS→AMR phenotype | **None found** in Europe PMC, arXiv or web searches | — |
| AL for pathogen genotype→phenotype | Wu, Walsh & Rosenfeld 2010 (viral protein genotypic determinants, combinatorial filtering + AL; abstract not read) | Same broad problem class (viral); method details unknown. **Must read before any "first" claim** |
| TB variants of uncertain significance | FARM (Tasmin … Green 2026, preprint): ranks 4,525 WHO uncertain mutations and prioritises 696 for follow-up | Variant-level prioritisation, not an isolate-level AL loop; complementary (could be a prior for V) |
| AL in TB/antibiotics | Serrano … Farhat 2026 (preprint): AL for whole-cell compound screening, OOD generalisation | Different object (compounds) |
| AL in sequence/variant biology | Qian … de Boer 2026 (preprint, seq-to-expression AL benchmark: uncertainty best); Blee et al. 2021 (VUS interpretation by AL) | Analogies; no phylogenetic confounding term |
| Uncertainty-weighted diversity under shift | CLUE (Prabhu et al. 2021); Cluster-Margin (Citovsky et al. 2021); BADGE (Ash et al. 2020); SIMILAR (Kothawade et al. 2021) | High overlap with the FL term. **Not novel** |
| Target-distribution-aware acquisition | EPIG (Bickford Smith et al. 2023) | Included as baseline B6 and H3 |
| Phylogenetic representative selection | PARNAS (Markin et al. 2023; weighted, exact tree k-medoids with prior representatives); Treemmer (Menardo et al. 2018); greedy PD optimality (Steel 2005; Pardi & Goldman 2005) | High overlap with the diversity term. **Not novel**; PARNAS is baseline B10 |
| Knowledge/rule-guided acquisition | KAL (Ciravegna et al. 2023, rule-violation acquisition); Active WeaSuL (Biegel et al. 2021); Nashaat et al. 2018 (abstract not read) | Concept of rule-disagreement acquisition **not novel**; the three-state graded-catalogue instantiation for AMR found no match |
| Identifiability / spurious features in AL | Causal-BALD (Jesson et al. 2021; overlap-aware acquisition for treatment effects); Tamkin et al. 2022 (AL selects examples that disambiguate spurious attributes) | Same principle; **no AMR or phylogenetic-confounding instantiation found** |
| Classical design | D/Ds-optimal design (Atkinson et al. 2007); phylogenetic pairwise comparisons (Maddison 2000) | LICA's D term recasts these as submodular batch acquisition |
| Surveillance sampling | Nagy et al. 2026 (preprint, Bayesian sample size to capture lineage/plasmid/ARG diversity) | Diversity coverage for surveillance, not label acquisition for prediction |
| AMR models (not AL) | AMR-GNN 2026; ALPAR 2026; Cheon et al. 2026; Nair et al. 2026; Li et al. 2026; Lüftinger et al. 2021 | Predictor- and pipeline-side; motivate the shift to label acquisition |

### 7.2 Novelty-claim table (provisional)
| Claim | Verdict | Why |
|---|---|---|
| AL improves AMR prediction under lineage shift | **Partly novel (application)** | No prior found, but the search was not systematic (no Scopus/IEEE/Google Scholar export), and Wu et al. 2010 is unread |
| QBC + diversity + rule disagreement combined | **Not novel as a method** | CLUE, Cluster-Margin, KAL, Active WeaSuL |
| Residualised D-optimal contrast term over catalogue-uncertain variants, as a submodular AL batch term for genotype–phenotype labelling | **Candidate novelty (strongest)** | Principle shared with Causal-BALD, Ds-optimal design and Maddison 2000; no AMR, genomics or phylogeny instantiation found. Must survive A4 (no-residualisation ablation) to be claimed |
| Three-state, source-derived catalogue prior (unlisted ≠ neutral) | **Partly novel (design)** | SOLO-style grading exists (WHO; Kulkarni 2025); using it as a leakage-free acquisition prior was not found |
| TB: phenotypes needed to repair the L2 ETH failure | **Novel as a question; post hoc** | Extends our own Study G; not confirmatory |

### 7.3 What must happen before any "first" claim
1. Read Wu et al. 2010 and Nashaat et al. 2018 in full.
2. Run a systematic search (Google Scholar, IEEE Xplore and Scopus where accessible) for "active learning" × {antimicrobial, antibiotic, tuberculosis, genotype-phenotype, phylogen*}, with the records exported.
3. Get Argon's critique (prompt10).
4. Re-run this table after the results. A4 failing removes the main method claim.

## 8. Timeline (16 weeks)
| Wk | Deliverable | Gate |
|---|---|---|
| 1 | Environment; AMRFinderPlus organism-list check; 20-genome runtime benchmark; BV-BRC download script (public API) | K1 |
| 2 | Pair freeze; candidate gene lists per drug; development pair drawn | — |
| 3–4 | Download plus AMRFinderPlus for confirmatory pairs; source-derived catalogue; three-state calls; QC (call rate ≥95%) | K1 |
| 5 | AL engine: committee, refit, logging; B0–B4 | — |
| 6 | Headroom gate (source-only vs ceiling) on confirmatory units | K2, K3 |
| 6–7 | B5–B12; LICA implementation with unit tests (submodularity check by brute force on toy sets) | — |
| 8 | Development-pair runs; power estimate; constants frozen | K4 |
| 9 | **Freeze tag lgal-freeze1**; pre-registration document | — |
| 10–11 | Confirmatory runs (≈150 core-h) | — |
| 12 | Ablations; TB arm (post hoc) | — |
| 13 | Statistics; figures | — |
| 14–15 | Paper (IEEE, 5–6 pages) plus thesis chapter | — |
| 16 | Buffer; guide review | — |

## 9. Risks and kill criteria
| ID | Trigger (pre-specified) | Action |
|---|---|---|
| K1 | AMRFinderPlus cannot call the drug's point mutations for an organism, or call rate <95%, or runtime >3 min/genome | Replace the pair by the next eligible one in §4.2 order; if none, run 2 pairs and declare it |
| K2 | Headroom: source-only AUROC within 0.02 of the ceiling in ≥2 of a pair's target clades | Drop the pair (AL cannot show gains); replace per §4.2 |
| K3 | Random-sampling gap closure at B = 100 is <20% on the development pair | Raise B to 200 (b = 20) for all pairs, decided before freeze |
| K4 | On the development pair, LICA ≤ random on mean ΔAULC | Do not tune on confirmatory data. Either (a) report the negative result as the paper (AL under lineage shift with honest baselines), or (b) redesign once on the development pair only and log it |
| K5 | Any step would need a sealed INH/RIF outer label, an external sign-up or a paid source | Forbidden; stop and ask the user |
| K6 | A4 (no residualisation) ≥ LICA | Drop the confounding-specific method claim; report LICA as an engineering combination |

Other risks:
- **Few units (11):** limited power. The CI and MID make this transparent.
- **Phenotype heterogeneity:** labs and standards are mixed (`SIR_criterion`: missing 1,525, EUCAST 1,135, CLSI 288 among E. coli ciprofloxacin metadata rows, 1,716 blank); sensitivity analysis restricted to EUCAST-labelled isolates.
- **Simulation ≠ lab:** AL here simulates label acquisition from already-measured phenotypes. Real savings would need a prospective study. No clinical claim is made.
- **Predictive association ≠ causation:** D targets statistical identifiability of allele effects given lineage. It does not make any feature causal. The paper says "association after phylogenetic adjustment".

## 10. Hard rules restated (user's verbatim constraints apply)
No invented citations, results, sizes or statistics: every number here is sourced or marked unverified. No tuning on test sets. No suppression of every lineage-associated feature (lineage-associated features stay in the model; LICA changes which labels are bought, not which features exist). Unlisted variants are never neutral. No causal language for predictive associations. No clinical-validation claim.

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

## Appendix B. Files
- `USER_PROPOSAL.md`: user proposal text.
- `refs.bib`: verified references only (67 entries).
- `data/eligibility_table.txt`, `data/ecoli_cipro_bvbrc_subset.txt`: label-count audits.
- `data/AMR_prediction/` (clone) and `data/mendeley_ecoli/` (sha256-verified downloads).
- `pilot/timing.py`, `pilot/timing_log.txt`: timing on synthetic labels.
- `lit/`: search logs, Yu 2025 full text, Crossref/arXiv verification logs.
