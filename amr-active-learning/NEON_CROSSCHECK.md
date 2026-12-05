# Cross-check of the Neon (High) critique of PLAN_v2

Prepared 21 Nov 2026 (IST) by Grok. Source: `/workspace/gemini_ask/gemini_response11_neon.md` (Gemini chat https://gemini.google.com/app/7b740101b3c91784). Verdict given by Neon: "Reject (major redesign required)".

Tags: **ACCEPT** (adopt the fix), **PARTLY** (claim mixed or overstated; adopt a modified fix), **REJECT** (factually wrong or not a required change), **UNVERIFIABLE** (cannot be checked from our files or a reached source).

No sealed labels were opened. Nobody was contacted. No sign-up was made. No AL result exists yet.

---

## A. Quoted facts and citations

| Neon statement | Tag | Evidence |
|---|---|---|
| Yu et al. 2025: species datasets averaging ~2,700 genomes, 80% in 1,134–3,955 | **PARTLY** | The numbers are real, but they describe *organism–antibiotic combinations that passed Yu's filter* (≥1,000 genomes, neither class >80%), not species totals. Quote from `lit/yu2025.txt`: "The average number of genomes was ~2,700 with ~44% resistant strains, and 80% of the data was in the range of 1,134–3955 genomes, with 25%–71% resistant." Species post-CheckM totals are 3,204 / 3,924 / 3,796 / 7,188 / 5,836 (sum 23,948; mean 4,790). |
| Source sets of 1,000–3,000 isolates; acquired target points 0.3–5% under unweighted retraining | **PARTLY** | Order of magnitude is right for B = 10–100 if source is the non-target clades (e.g. E. coli–cipro BV-BRC, target clade_2 n = 504, source 2,392, so B = 100 is 4.0% and B = 10 is 0.4%). If source were only Yu's "training" clade (503), B = 100 would be 17%. The 5% cap is a little low at B = 100. |
| 11 units from 3 pairs, 2 resistance architectures (Enterobacterales FQ counted twice; K. pneumoniae gentamicin mostly plasmid AMEs) | **ACCEPT** | Confirmatory set in PLAN_v2 is exactly those 3 pairs. FQ architecture is shared by the two cipro pairs. Gentamicin is typically AME / 16S methyltransferase (plasmid-borne). |
| Conserved QRDR mutations transfer well, creating a severe B = 0 AUROC ceiling on cipro (example 0.94 vs gentamicin 0.68) where MID 0.01 is unreachable | **PARTLY** | Mechanism conservation is plausible, but the figures 0.94 and 0.68 are not a documented B = 0 result on our 70/30 target splits (those splits have not been scored; doing so would peek). Yu `schemeA_performance.tsv` LightGBM AUCs for E. coli–cipro have case-wise medians 0.932–0.975, but "case" is not our hold-out protocol (test class counts go to 0 in some cases, so the table is not a drop-in ceiling). S. enterica–cipro scheme A case 0 median is 0.553, so a high cipro ceiling is not universal. Headroom remains an empirical gate (K2), not a known 0.94 ceiling. |
| A barely eligible clade (40 R, 40 S, N = 80) yields pool 56 and test 24 | **PARTLY** | The arithmetic of a 70/30 split of N = 80 is correct, but **none of the PLAN_v2 units is that small**. The smallest v2 target clade is S. enterica–cipro clade_1 (n = 316, pool ≈ 221, test ≈ 95). The 40/40 rule is a floor, not a typical size. The exhaustion warning is still valid for B = 200 and for some other eligible pairs (e.g. S. aureus–erythromycin val, pool ≈ 97). |
| Flipping one test isolate on a 24-isolate test set shifts AUROC by 0.03–0.08 | **UNVERIFIABLE** | Plausible for a tiny, balanced test set, but we do not have that test size in v2, and we did not recompute AUROC influence functions. |
| 2^11 = 2,048; Holm first threshold 0.05/4 = 0.0125 | **ACCEPT** | Arithmetic is correct. |
| If 2 of 11 units have equal-magnitude negative differences, one-sided p ≥ 67/2048 = 0.0327, which fails 0.0125 | **ACCEPT** | 1 + 11 + C(11,2) = 67; 67/2048 = 0.032715. This is a real fragility of a 11-unit exact sign-flip under Holm. |
| t_10,0.9875 ≈ 2.63, t_10,0.80 ≈ 0.88, required d_z ≈ 1.06, so SD of paired differences must be ≤ 0.0094 for 80% power at MID = 0.01 | **ACCEPT** on the t arithmetic (standard values). | The implied SD cap follows from those t values and n = 11. |
| Cross-unit SD of AL gains "routinely" 0.02–0.05, hence power 15–30% | **UNVERIFIABLE** | No AL result exists in this project. The range is an assumption, not a measurement. Underpowered is still a fair qualitative conclusion given n = 11 and Holm. |
| ~16 methods + ~12 ablations ≈ 25–28 arms; 11 × 20 × 20 rounds ≈ 110,000 committee retrainings | **ACCEPT** as an upper bound if every arm, including ablations, is run to B = 200. | 11 × 20 seeds × 25 arms × 20 rounds = 110,000. PLAN_v2 already limited ablations to B = 100 and estimated ≈400 core-h from a 12 s/round timing. |
| 15 core-seconds per step → ~460 core-h confirmatory; 45–90 s → 1,400–2,800; total 2,500–6,000 (6–15× over budget) | **PARTLY** | 110,000 × 15 s = 458 h is consistent with that upper bound. Our measured committee fit is ≈11 s on 4,576 × 5,000 features (`pilot/timing_log.txt`), and a 10-round run was ≈2 min (12 s/round) *including* acquisition, on synthetic labels, E. coli only. EPIG, CDmean and PARNAS were not timed, and other species may be slower, so 45 s is a possible risk, not a measurement. The 6–15× claim assumes the upper counting and the slower timing together. It is a real warning, not a measured overrun. |
| BADGE and BAIT are defined for neural nets; a faithful LightGBM+logit version is ill-defined | **ACCEPT** | Both papers use last-layer / gradient embeddings of a neural classifier (Ash et al. 2020, 2021). Computing them only on the L2-logit head is a mismatched baseline. |
| BASS-GWAS DOI 10.64898/2026.08.26.747358 | **ACCEPT** | Already in `refs.bib`; full text read. |
| CLUE, Prabhu et al. 2021, ICCV, doi 10.1109/ICCV48922.2021.00839 | **ACCEPT** | Crossref: Prabhu, Chandrasekaran, Saenko, Hoffman; pages 8485–8494. Already in `refs.bib`. Neon is right that it was cited but not used as a baseline. |
| AADA, Su et al. 2020, WACV, pp. 739–748, arXiv 1904.07848 | **ACCEPT** (paper real). Pages are the CVF pagination; IEEE/OpenAlex lists 728–737, doi 10.1109/wacv45572.2020.9093390. Authors match. |
| TQS, Fu, Cao, Wang, Long, CVPR 2021, pp. 7272–7281, doi 10.1109/CVPR46437.2021.00719 | **PARTLY** | Paper is real (Crossref title, authors, DOI). Crossref pages are 7268–7277, not 7272–7281 (CVF vs IEEE pagination). |
| EADA, Xie, Yuan, Li, Liu, Cheng, Wang, AAAI 2022 | **ACCEPT** | OpenAlex/Crossref: *Proceedings of the AAAI Conference on Artificial Intelligence* 36(8):8708–8716, doi 10.1609/aaai.v36i8.20850, arXiv 2112.01406. |
| de Mathelin, Deheeger, Mougeot, Vayatis, ICLR 2022 | **ACCEPT** | ICLR 2022; arXiv 2103.03757. Official ICLR proceedings pagination not separately confirmed. |
| Wei, Iyer, Bilmes 2015, ICML, PMLR 37:1954–1963 | **ACCEPT** | Already in `refs.bib`. |
| SIMILAR, Kothawade et al. 2021, NeurIPS, arXiv 2107.00717 | **ACCEPT** | Already in `refs.bib`; cited in PLAN_v2 but not a baseline. |
| Jin et al. 2004, Genetics, doi 10.1534/genetics.104.027524, 168(4):2285–2293 | **ACCEPT** | Crossref confirmed. Already noted in the 15 Nov audit (PubMed C1). |
| Sen, Johannes, Broman 2009, Genetics, doi 10.1534/genetics.108.094607, 181(4):1613–1626, "explicitly formulates selective phenotyping via D-optimality" | **PARTLY** | Paper exists (Crossref). The D-optimality wording was not checked in the abstract or full text in this session (**claim unverified**). |
| Akdemir, Sanchez, Jannink 2015, GSE, doi 10.1186/s12711-015-0116-6 | **ACCEPT** | Crossref confirmed. |
| Rincent, Charcosset, Moreau 2017, TAG, doi 10.1007/s00122-017-2956-7, 130:2231–2247 | **ACCEPT** | Crossref confirmed. |
| Ou and Liao 2019, TAG, doi 10.1007/s00122-019-03387-0, 132:2781–2792 | **ACCEPT** | Crossref confirmed. |
| Akdemir, Rio, Isidro y Sánchez 2021, TrainSel, Front Genet, doi 10.3389/fgene.2021.655287 | **ACCEPT** | Crossref confirmed. |
| Fernández-González, Akdemir, Isidro y Sánchez 2023, TAG 136(3):30, doi 10.1007/s00122-023-04265-6 | **ACCEPT** (paper real). | Crossref did not return a page range; "30" is likely an article number, not a page. |
| Chen, Sung, Liao 2024, TAG 137(12):270, doi 10.1007/s00122-024-04766-y | **ACCEPT** (paper real). | Same caveat on "270" as an article number. |
| Markin et al. 2023 PARNAS, Syst Biol 72(5):1052–1063, doi 10.1093/sysbio/syad028 | **ACCEPT** | Already in `refs.bib`. |
| Bickford Smith et al. 2023, AISTATS, arXiv 2304.08151 (EPIG as a replacement for BALD) | **ACCEPT** (paper already in `refs.bib`). | The "drop-in replacement" wording is Neon's interpretation, not re-read here in full. |
| BAIT, Ash, Goel, Krishnamurthy, Kakade 2021, NeurIPS, arXiv 2106.09675 | **ACCEPT** | Already cited as B13 in PLAN_v2. |
| S3VAADA (Rangwani, Jain, Aithal, Babu, ICCV 2021) and LAMDA (Hwang, Lee, Kim, Ok, Kwak, ECCV 2022) and SDM (Xie et al., CVPR 2022) | Neon did not cite these three in the critique. We searched them because the task named them. All three exist. DOIs: S3VAADA 10.1109/iccv48922.2021.00742 (IEEE pages 7496–7505; CVF HTML lists 7516–7525); LAMDA 10.1007/978-3-031-19827-4_32, pages 549–566; SDM 10.1109/cvpr52688.2022.00783, IEEE pages 7983–7992, authors Ming Xie, Yuxi Li, Yabiao Wang, Zekun Luo, Zhenye Gan, Zhongyi Sun. |

---

## B. The five ranked flaws

### B1. Unspecified target-adaptation update rule (dilution)
**Tag: ACCEPT** (with a nuance).

PLAN_v2's *primary* refit gives target labels sample weight 1 ("Target labels carry sample weight 1 (primary)"). Importance weighting is only ablation A8. With thousands of source rows, 10–100 target rows can be drowned, and the learning curve can collapse toward random. That is a real design gap, not a wording nit.

Nuance: A8 and A9 already exist, so the plan did not "never mention" adaptation. It failed to *lock* a rule before confirmatory runs.

**Adopted rule (locked before freeze, tuned only on source-clade pseudo-target simulations and the development pair, never on confirmatory target-test labels):**
- Primary update: retrain the same committee on L₀ ∪ Aᵣ with source weight 1 and a single target weight W.
- W is chosen from the pre-specified grid {1, 5, 10, n_source / max(|Aᵣ|, 1)} (the last value equalizes total source and target mass at that round).
- Selection criterion on pseudo-targets: the smallest W such that random acquisition at B = 100 raises nAUPRC by at least 0.03 over B = 0 (a dilution / headroom gate). If no W meets the gate, try the residual adapter below before dropping the pair.
- Sensitivity arm (not a confirmatory comparator): residual adapter Ŷ_T(x) = Ŷ_S(x) + Δ_T(x), where Ŷ_S is the frozen source log-odds and Δ_T is an L2-regularised logit fitted on acquired target labels only.
- The locked rule is applied identically to every acquisition arm.
- Lineage-associated features are not dropped.

### B2. Pseudoreplication, too few pairs, core-tree vs plasmid mismatch
**Tag: PARTLY / ACCEPT the expansion and the inference change.**

- Treating 11 clades from 3 pairs as independent confirmatory units is weak. Units in a pair share source data and mechanism. A pair-level or hierarchical analysis is the right inferential unit. **ACCEPT.**
- "Only 3 pairs are possible" is **REJECT**. The released eligibility table (`data/eligibility_table.txt`) has **32** organism–drug pairs with ≥3 eligible target clades, **24** of which have ≥3 clades whose 70% pool is ≥250 isolates (the 2.5 × B=100 rule). Ten pairs have 5 eligible clades. The v2 restriction was the mechanism-prior / public-assembly gate (K1) and compute, not a lack of polymorphic clades.
- Core-patristic distance is a real misspecification risk for plasmid-borne traits. **ACCEPT** as a design change: for accessory-driven drugs, a composite core + pangenome-Jaccard kernel may be selected on source pseudo-targets. Jaccard remains a proxy, not a synonym of phylogenetic distance.
- Expanding to 6–8 mechanism-diverse pairs is **ACCEPT**, subject to K1 (AMRFinderPlus + public assemblies, no sign-up) and the pool-size rule. The exact set is frozen in week 2, not chosen after seeing confirmatory AL curves.

### B3. "Mathematically broken" LICA (FL*, D*, min-max, multiplicative wipeout)
**Tag: PARTLY.** Two of the four "errors" are overstated; two are real and are fixed in v3.

1. "FL* and D* are exact optima of NP-hard cardinality-constrained submodular problems." **REJECT.** PLAN_v2 already defines them as *each term's maximum singleton value this round*, not the batch optimum. Greedy (1−1/e) still applies to a nonnegative combination of monotone submodular terms with *fixed* positive multipliers. **ACCEPT** the related instability: if the singleton D* is near zero, D/D* inflates noise. **Fix:** rename to FL₁, D₁; use max(FL₁, ε_FL) and max(D₁, ε_D) with ε locked on pseudo-targets. If D₁ < ε_D, drop the D term for that round (weight 0), do not divide by a tiny number.
2. "Min-max scaling breaks submodularity." **PARTLY.** Min-max on the *item signals* I, d, N, with the scaled values frozen inside a round, leaves FL and D monotone submodular (nonnegative weights). Scaling *marginal gains* of F would break it. Cross-round comparability is a real issue. **Fix:** scale signals once per round from pool min and max, freeze them, and do not scale marginal gains.
3. Multiplicative wipeout a_j = BALD × (1 + γ|p̄ − π_K|) when the committee is confidently wrong (BALD ≈ 0). **ACCEPT.** This is the most important math fix. PLAN_v2 already sets d = 0 for U? (π_K is not used there), so "π_K is undefined for U?" is **REJECT** as stated, but the wipeout still kills disagreement on graded R⁺ isolates, which is exactly the case LICA claims to rescue. **Fix:** a_j = BALD(x_j) + γ · 1(K_j ≠ U?) · |p̄ − π_K|, all terms ≥ 0.
4. w_i = p(1−p) collapses on confident source false negatives. **ACCEPT.** **Fix:** w_i = max(p(1−p), w_min) with w_min ∈ {0, 0.05, 1} chosen on pseudo-targets (default w_min = 0.05 until that run).

### B4. Pool exhaustion and tiny test sets
**Tag: PARTLY.**

The N = 80 illustration is not our v2 sample. Exhaustion at B = 200 is real for several pools (S. enterica–cipro clade_1, 200/221 ≈ 90%; E. coli BV-BRC pools 50–57%). A 24-isolate test set is not in the v2 set.

**Adopt:** B_max = min(100, ⌊0.35 N_pool⌋); drop the 0–200 window; require N_pool ≥ 250 to use B_max = 100, otherwise use the proportional cap (or drop the unit). Publish exact N_pool, N_test, and cluster counts before the freeze tag.

### B5. Source-only catalogue bakes in confounding; U? may swallow the target
**Tag: ACCEPT** the risk; **do not** replace the three-state scheme or treat unlisted variants as neutral.

A source-only univariate PPV screen can label a source lineage marker as R⁺ and can leave almost every private target variant as U?. Feeding an unfiltered U? list into z would make D a private-variant / plasmid-size detector (see §C).

**Adopt:** the *primary* catalogue is a version-frozen external mechanistic database (AMRFinderPlus, database hash frozen in week 2; CARD as a documented sensitivity).
- R⁺: curated resistance-associated determinant for that drug.
- U?: unlisted or ungraded non-synonymous variant (or incomplete call) in a pre-specified candidate locus, or an unannotated mobile/accessory AMR-related gene passing a pool carrier floor (≥3 carriers, already in v2). Unlisted is never N.
- N: no R⁺ determinant and no U? variant in the candidate list.

The source-derived association screen becomes a sensitivity arm, and if used it must be structure-corrected on source only. Published WHO grades remain TB-only, with the CRyPTIC circularity caveat.

---

## C. Does D target confounding or rare-variant carriers?

**Tag: ACCEPT** as a failure mode; the term can be repaired, not discarded.

The first-round marginal, log(1 + w_i ‖z_i‖²), does grow with the number of residualised rare columns on isolate i. Identical presence-absence patterns (a plasmid or recombination tract) must be collapsed to one column, or D becomes a plasmid-size detector. Neon is also right that standardizing columns to unit variance would *worsen* rare-variant leverage. PLAN_v2 already scales columns by √(carrier count) so common alleles count more; that direction is kept. k = 10 PCoAs can miss fine structure or, on small pools, project out a clonally expanded resistance allele. Tiny V can saturate D; huge unfiltered V collapses to a private-variant DPP.

**Adopted guards (locked on pseudo-targets, not test data):**
- V is only U? variants in the pre-specified candidate loci, plus a MAF / carrier floor, cap 200, with identical patterns collapsed to one column.
- Keep √(carrier) column scaling. Do not unit-variance rare columns.
- k ∈ {5, 10, 15} chosen on pseudo-targets; default 10.
- If |V| < 3 or D saturates, D is switched off for that unit and the ablation A4 / B14 comparison is reported as inapplicable, not as a win.
- Mechanistic check already in the plan: share of acquired isolates that form within-sub-clade discordant pairs at a V allele. If that share is not above random, K6-style wording drops the confounding claim.

We still do not describe D as identifying causal variants.

---

## D. Metric, power, and leakage

### Primary metric
**Tag: PARTLY.**

Neon is right that raw AUPRC cannot be pooled across a 0.043–0.653 prevalence range (that was why v2 kept AUROC). Neon is also right that AUROC ignores base rate and treats false-susceptible and false-resistant errors equally, and that a flat 0–100 average can dilute early-budget gains. The "lethal in clinical AST" phrasing is a clinical claim we will not make; FSR is reported as a safety *metric in a retrospective simulation*, not as clinical validation.

**Adopt:** primary endpoint is the normalised AULC of prevalence-normalised AUPRC, nAUPRC = (AUPRC − π) / (1 − π), over B = 0 to B_max (trapezoid, divided by B_max), with π the target-test prevalence. This is used for cross-unit comparability, not as a claim that AUPRC is generally superior under imbalance (McDermott et al. 2024 still applies; Saito & Rehmsmeier 2015 is the counterpoint). Key secondaries: AUROC-AULC, FSR at a source-calibrated threshold *and* at a prior-shift-adjusted threshold, Brier / log-loss skill, ECE, MCC, labels-to-target. No clinical-validation language.

### Inference
**Tag: ACCEPT** the move off a 11-unit i.i.d. sign-flip as the confirmatory test.

**Adopt:** confirmatory inference is at the organism–drug *pair* level (6–8 pairs). A hierarchical paired model or pair-level cluster bootstrap supplies the global interval; per-pair estimates and intervals are reported. Clades remain the scientific grouping and are nested inside pairs. H1–H4 stay, with Holm at the pair-level summaries. MID = 0.01 on the primary nAUPRC-AULC is declared; power is estimated on the development pair before freeze (K4 family). The 15–30% power figure is not repeated as a fact.

### Leakage
| Point | Tag | Action |
|---|---|---|
| Joint Roary / IQ-TREE built on all genomes, including test | **ACCEPT** as a limitation | Disclose. Rebuilding every tree per split is not feasible in 16 weeks. σ, filters, FL, PARNAS/CDmean, TypiClust (if used), and min-max bounds already must use the pool only. |
| PCoA on the full target clade or on source+target | **ACCEPT** the risk, already forbidden in v2 | Keep the rule: Φ is fit on the target pool only. |
| π_K and p̄ both from source, so disagreement is univariate vs multivariate source overfitting | **PARTLY** | Real for a source-derived K. Less so for an external AMRFinderPlus prior. Primary K is now external. |
| Setting π_K(U?) to target prevalence would leak | **ACCEPT** the warning | Already not done (d = 0 for U?). Restate the prohibition. |
| Development pair must be species- and drug-disjoint | **PARTLY** | Disjoint species is the aim; if K1 leaves no disjoint species, the pair is drug-class-disjoint and the limitation is logged. No pair that shares a confirmatory species–drug is used for tuning. |
| Source-fixed FSR threshold is confounded by prevalence shift | **ACCEPT** | Report FSR at the source threshold and at a prior-shift-adjusted threshold (Saerens), both frozen from source/pseudo-target, never from target-test labels. |
| Eligibility conditions on known target polymorphism | **ACCEPT** | Frame the study as a *conditional* evaluation on polymorphic target clades, not as end-to-end triage of an emerging lineage with unknown label balance. |

---

## E. Novelty comments

| Neon on our verdict | Tag | v3 stance |
|---|---|---|
| C1 slightly too generous; 3 pairs is not a "benchmark" | **ACCEPT** the wording cut | Keep "partly novel (application)". Do not say "benchmark" unless 6–8 pairs actually run. Keep the BASS-GWAS distinction (prediction under lineage shift vs locus mapping). |
| C2 accurate (not novel) | **ACCEPT** | Unchanged. |
| C3 should be "not novel" (Ds-optimal, BAIT, genomic-selection design) | **PARTLY** | The *tools* are not novel. The residualised, catalogue-restricted, prediction-oriented use under bacterial lineage shift was still not found. Verdict stays **partly novel (narrow)**, with tighter wording and mandatory citation of BASS-GWAS, CDmean, BAIT, and ADA. A4 or B14 failure still kills the method claim. |
| C4 too generous unless K is a real mechanism database | **ACCEPT** | Primary K is now AMRFinderPlus. Wording: a leakage-free, frozen external three-state catalogue used as an acquisition signal; unlisted ≠ neutral. |
| C5 accurate (not novel) | **ACCEPT** | Unchanged. |
| ADA literature was missed; IEEE Xplore / Google Scholar still unsearched | **ACCEPT** | CLUE becomes a baseline. AADA, TQS, EADA, S3VAADA, LAMDA, SDM, and discrepancy-based AL are cited. They are deep, often adversarial, vision methods and are **not reproduced** on a LightGBM committee in 16 weeks. IEEE Xplore and Google Scholar remain a K8 gap. |

---

## F. Compute and cuts

**Tag: ACCEPT** that the v2 matrix is too large; **PARTLY** on "order of magnitude over budget".

Cuts adopted (Neon's order, with small changes):
1. Drop the 0–200 secondary window. Use B_max = min(100, ⌊0.35 N_pool⌋).
2. Cut acquisition arms to 9: source-only, random, phylo-stratified random, margin, EPIG, CLUE, one-shot CDmean, D-only (B14), LICA. Drop BALD, power-BALD, BADGE, BAIT, Coreset, TypiClust, VUS-carrier, Cluster-Margin, PARNAS (CDmean covers static design; PARNAS remains cited).
3. Cut ablations to 3 load-bearing arms: A1 (no D and no catalogue weighting, H4), A4 (no residualisation, K6), A_cat (no catalogue weighting only). Drop A12 and the rest from the confirmatory matrix.
4. Cut seeds from 20 to 10, paired on identical splits.
5. Transfer experiment is deferred until after H1–H4; not in the core 16-week compute.

Recomputed budget (planning numbers: 6 pairs, 24 clade-units, 9 arms, 10 seeds, 10 rounds, plus 3 ablations):
- Confirmatory: 24 × 10 × 9 × 10 rounds × 12 s ≈ 72 core-h at the measured E. coli timing.
- Ablations: 24 × 10 × 3 × 10 × 12 s ≈ 24 core-h.
- Pseudo-target + development: ≈ 40 core-h.
- **Total ≈ 140 core-h** at 12 s/round; **≈ 400 core-h** at 45 s/round if EPIG/CDmean or other species are slower.
- If 8 pairs (≈32 units) and 45 s/round, the budget is exceeded; pairs 7–8 are added only if week-6 timing allows.

---

## G. Overall verdict on Neon

Neon's "reject, major redesign before freeze" is **partly deserved**: the missing locked update rule, the multiplicative wipeout, the catalogue confounding risk, the 3-pair confirmatory set, the 11-unit sign-flip, and the bloated arm matrix needed changes before pre-registration. The "mathematically broken / NP-hard FL*" charge and the N = 80 pool-exhaustion illustration do not match the written plan or the actual clade sizes. The 6–15× compute overrun is an upper bound, not a measurement.

PLAN_v3 adopts the accepted fixes and the modified ones above. The study remains a retrospective simulation. It is not clinical validation.
