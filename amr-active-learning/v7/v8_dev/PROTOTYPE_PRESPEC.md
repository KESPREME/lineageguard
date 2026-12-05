# v8 exploratory prototype: pre-specification (written 2026-12-03 17:51:03 IST (UTC+05:30) before any prototype result exists)

Status: **exploratory development on the 2,259 genomes**. All 9 LOCO clusters' labels were already seen in v7 (and the D2 diagnostics in this folder were read before this file was written), so nothing here is a test. Locked PLAN v7.0 (sha256 dadd26ef…13be) is not touched. No external data. No clade_k / T' / sealed label is read.

## Arms
1. **M2-CS (censored-softmax distributional booster).** Per (drug, held-out cluster): cells = Turnbull-style partition from the finite interval endpoints of the *training-cluster* rows ((-inf,e0], (e0,e1], ..., (e_last, inf)). LightGBM multiclass with custom objective: row loss = -log sum_{j in S_i} p_j(x), S_i = cells inside the row's reported interval; grad_k = p_k - q_k (q = p restricted to S_i, renormalised), hess_k = max(p_k(1-p_k), 1e-6). Init score = log of the training NPMLE cell probabilities (Turnbull EM, intercept-only). P(MIC >= t) = sum of cells with lower edge >= log2 t - 1.
2. **M2-PO (boosted proportional-odds cumulative logit, free cut-points).** Cut-points theta_m = logit of the training NPMLE cumulative probabilities (fixed); eta(x) boosted with v7's `aft_obj.nll_gh` (logistic, sigma 1) on the cut-point-mapped interval.
3. **Target-batch prior-shift EM (Saerens et al. 2002), label-free:** batch = held-out-cluster rows with an MIC for the drug (labels never used). M2-CS+EM: EM over cells with source prior = training NPMLE. a1+EM, committee(a)+EM: binary EM per vector with source prior = decidable training prevalence (pihat_train from v7 bs_ref.json). Max 1000 iterations, tol 1e-8, no damping. Same rule for every arm, every cluster, every drug; no tuning.

## Shared settings (same as v7 D2/D3)
Features: the 398-unit LOCO matrix. LightGBM: lr 0.05, depth in {3, 5}, num_leaves min(15, 2^depth), min_child_samples 5, min_sum_hessian_in_leaf 0.5, colsample_bytree 0.5, reg_lambda 5, num_threads 1, deterministic. Inner CV: v7's 4 paired-cluster inner folds per held-out cluster; select (depth, rounds 1..500) by the unweighted mean over inner folds of the mean validation interval NLL; tuning seed 11; final fits seeds 11, 23, 37, 53, 71, probabilities averaged.

## Read-outs (exploratory)
Raw Brier (comparator minus model, positive favours the new model) and dAUROC vs a1, fair (b), committee (a), M1; primary set 8, 10, 11, 12, 15 with §5 averaging; drug-level sets as v7; per-vector tables; tobramycin mass at 4 mg/L; non-coherence rate p(>=8) > p(>=4); held-out interval NLL vs M1. Internal Go bar (Neon r29, chosen after seeing v7 results, so not a pre-registered test): tobramycin raw Brier (a1 - M2) >= -0.003; 3-drug raw Brier (a - M2) >= -0.002 and dAUROC >= -0.005; beats (b) on raw Brier. All results reported, including failures.

## Addendum A (written 2026-12-03 17:56:13 IST AFTER round-1 results were seen; post-hoc, exploratory)
Round 1 (results/summary.json): M2-CS fixed tobramycin shape but under-predicted amikacin (selected rounds 77-156 vs 160-430 elsewhere; mean p cluster 12 0.355); all EM variants collapsed (cluster 12 -> p = 1; other clusters much worse). Because these variants are chosen after seeing held-out results, they are a second forking path and are reported as such, with the number of variants tried (round 1: 4 new arms; round 2: 3 more).
Round-2 variants (same features, folds, LightGBM settings, seeds):
- **cs-bp**: censored softmax on a breakpoint-aligned grid: cell edges only at log2(t) - 1 for t in the drug's clinical breakpoint set (old + current CLSI and EUCAST R/S values on the 2-fold grid: gentamicin and tobramycin t in {2, 4, 8, 16}; amikacin t in {4, 8, 16, 32, 64}); label-free; rows become set-valued over these cells.
- **cs-sel**: the round-1 grid, but (depth, rounds) chosen by the inner-fold mean Brier over the drug's primary and old-CLSI vectors (gentamicin 4, 8, 16; tobramycin 4, 8, 16; amikacin 16, 64), training-cluster labels only.
- **cs-bp-sel**: both.
No EM variant is re-run.

## Addendum B (written 2026-12-03 18:00:52 IST, after rounds 1-2 were seen; post-hoc, exploratory)
- **stack50**: fixed equal-weight average of cs-sel and a1 probabilities per vector (no weight tuning), then per-genome monotone rearrangement across the drug's vectors (sort so P(>=4) >= P(>=8); Chernozhukov et al. 2010 rearrangement). Variant count now 8.

## Addendum C (written 2026-12-03 18:09:15 IST; after Neon r30 VERDICT STOP). Few-label lineage adaptation simulation (exploratory; variant count 9)
Not a new model fit. Uses saved held-out probabilities of a1, committee (a) and cs-sel only.
- For each primary vector and held-out cluster g: draw k genomes uniformly at random, without looking at labels, from that cluster's decidable rows (seeds 0..199; k in {5, 10, 20}). Only those k labels are used for adaptation.
- Adaptation = recalibration-in-the-large: one logit offset delta, fitted by MAP with a N(0, 1) prior on delta, using p clipped to [1e-4, 1 - 1e-4]. For cs-sel, the same rule is applied per vector. For tobramycin and gentamicin, P(>=4) >= P(>=8) is then restored by rearrangement.
- Evaluation is on the remaining (n - k) decidable genomes of that cluster: raw Brier of adapted vs unadapted, and vs the other arms adapted the same way. Averaged over 200 draws; primary set with v7 averaging; cluster 12 amikacin reported separately.
- The adaptation labels are counted (k per cluster per vector). No choice depends on held-out labels except the k drawn.

## Addendum D (written 2026-12-03 18:11:53 IST BEFORE running; variant 10; exploratory design check on the 2,259 only; no p-values)
Uses saved held-out probabilities only (cs-sel from results_round2; committee (a); a1). No model refit.
- Unit = genome. For each drug and held-out cluster, the candidate pool = held-out genomes with an MIC for that drug (selection never looks at labels). Choose k genomes (k in {5, 10, 20}). Each chosen genome's one MIC gives its label at every primary vector of that drug where it is decidable. Labels used = k genomes per drug per cluster (counted as genomes, not vector-labels).
- Selection rules: (R) uniform random, 200 seeds; (U) uncertainty sampling, deterministic: rank by mean over the drug's primary vectors of |p_cs-sel - 0.5| (unadapted), ascending, ties by genome_id; take the top k. The same selected genomes are used for every arm.
- Adaptation per vector: one logit offset, MAP with N(0,1) prior on the k labels (p clipped to [1e-4, 1-1e-4]); gentamicin and tobramycin then rearranged so P(>=4) >= P(>=8).
- Control (P): constant predictor = (sum y + 0.5)/(n_k + 1) over the selected genomes' labels at that vector.
- Scoring: decidable rows of the remaining genomes of the cluster at each vector. Arms: adapted cs-sel, adapted committee (a), adapted a1, unadapted versions, control P. Aggregation: primary set 8, 10, 11, 12, 15 with v7 averaging (within drug, then over drugs); cluster 12 amikacin reported separately; all-eligible-cluster partial-drug set as a secondary.

## Addendum E (written 2026-12-03 18:15:34 IST BEFORE looking at any association; mechanism diagnostic only; NOT a predictor; exploratory; no p-values reported as tests)
No model is fitted or scored on the LOCO holdout. No feature found here enters a predictor in this pass. Files: data/mendeley_kp/gene_presence_absence.Rtab.gz (all 73,561 genes), data/mendeley_kp/Klebsiella_pneumoniae.vcf.gz (all sites); pilot_v51 caches used only as a cross-check. Neither file has a split/clade column (checked headers only). Batch check uses metadata_checkm.csv with usecols limited to genome_id, antibiotic, laboratory_typing_method, laboratory_typing_platform, vendor, testing_standard, testing_standard_year, source, ST (no split column).
- Genotype groups: as in d2_calibration_mechanism.py (16S methylase; aac(6')-Ib; ant(2'')-Ia; aac(3)-II; other aac(3); aph(2'')). AME-negative = none of these. Amikacin label = state at 16 mg/L from interval MICs; straddlers dropped.
- Contrast 1: A1 = cluster-12 AME-negative R; B1 = training-cluster (≠12) AME-negative S. Contrast 2: A2 = cluster-12 aac(6')-Ib single-hit (exactly one aac(6')-Ib unit, no other AME/methylase) R; B2 = training single-hit S.
- Features: gene presence; SNP = presence of any non-reference, non-'*' ALT at a site (missing = absent). Keep features with frequency ≥0.20 in A.
- Statistic: d = freq(A) − freq(B). Multiplicity: 1,000 permutations of A/B labels over A∪B, max-|d| family-wise 95% threshold per feature set and contrast. Feature "separates" if d exceeds that threshold.
- Lineage guard (pre-declared): because A is all cluster 12 and B is not, any cluster-12 lineage marker will pass. A separating feature is called a candidate mechanism only if ALSO (i) freq in cluster-12 same-genotype S minus freq in cluster-12 same-genotype R ≤ −0.20 (i.e. enriched in R within cluster 12), or (ii) freq in training same-genotype R minus training same-genotype S ≥ 0.20. Otherwise it is labelled "lineage marker".
- Report: group counts; top 10 per set and contrast by d with freqs in A, B, c12-S, train-R, all-c12, all-train; annotation; batch cross-tab of A vs B. Any hit is exploratory and hypothesis-generating only.
- Clarification (added before running): contrast 2 is also run as 2b with single-hit defined exactly as in fewlabel_and_checks.txt (one aac(6')-Ib unit, other AMEs allowed), which is the definition behind the quoted 20.7% vs 91.6%.
