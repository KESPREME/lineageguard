# LineageGuard-BP: PLAN v7.0 (DRAFT r6, NOT LOCKED)

**Status: DRAFT r6**, 3 Dec 2026 (IST). Built from Neon (High) rounds 1 to 5 and the cross-checks `v7/NEON21_CROSSCHECK.md` to `NEON25_CROSSCHECK.md`. **Not locked.** There is no `PLAN_v7.0.lock`. Locking needs Nipun's explicit approval. Neon round 6 said: "Once fixes 1-2 are committed, lock r5 and run, no Round 7 needed." r6 commits both fixes. This remains a **pre-registered internal development study**. Prepared by Grok Bot (research assistant); no AI is an author. No model has been fitted on real data for this draft. Synthetic-only scripts (`v7/sim_r4/`, `v7/sim_r5/`) were run: interval-encoding check, power table, (b) unit and convention checks, and algebra checks on cluster sizes. No `clade_k` row, T' label or sealed outer label was read, and no per-cluster class count was computed. Cluster sizes (genome counts from `genome_id` and `fastbaps`) are metadata, not labels.

**What came before.** PLAN_v5.1 closed null (0/11). PLAN_v6.0 closed null (1/11, needed 3; `v6/screen_v60.json`, `PLAN_v6.0.lock`). Both stand as reported. v7.0 is a new question, not a re-analysis of v6.

## §0. Inferential status (fixed now)

- Every v7.0 run on the Kp genomes with AMRFinderPlus features is a **pre-registered internal development study**. The v5.1 and v6.0 screens already saw the labels of these genomes. The status is never upgraded after a run.
- Wording rule: "pre-registered development result". Never "confirmatory", "validated" or "clinically validated". Predictions are associations, never causes. No clinical-use claim.
- **Overlap statement.** Dev-856 (Kp genomes that are only `training`/`val` in every Yu split) is disjoint from the 2,259 evaluation genomes (checked 3 Dec 2026: none of the 856 has an AMRFinderPlus file). Dev-856 is never used for training, scoring or hyperparameter choice in §3 to §5.
- **Outcome-informed choices (disclosed).** The drug freeze (§2) and the control list were fixed after the v6 screens, which saw these genomes' labels (for example pip-tazo zero-shot AUROC 0.548). They are not blind. The direction is conservative: they remove drugs where both arms are near chance, which could pass a non-inferiority test trivially.
- A confirmatory claim would need fresh data (for example newer NCBI AST records), which needs the user's OK and a new pre-registration.
- Estimand: "performance of this pipeline, trained on the other lineage clusters of this deposit, on a held-out lineage cluster". It does not cover other datasets, species or clinical performance. Clusters are not independent draws from a population (§3).
- **Inference is approximate (stated up front).** The cluster-level t-interval uses df = G - 1 on leave-one-cluster-out scores whose training sets overlap (any two training sets share 7 of their 8 clusters), and clusters are not random draws. No unbiased variance estimator exists for K-fold cross-validation in general (Bengio & Grandvalet 2004, JMLR 5:1089-1105; title and pages checked on jmlr.org 3 Dec 2026). Reported p-values and intervals are approximate and are never described as exact Type I error control (§3, §6).

## §1. Questions

- **Claim A (portability, non-inferiority).** One censored-interval model M1, trained once on MIC intervals, is not worse than binary models retrained per breakpoint, on (A1) **ranking** (AUROC) and (A2) **probability** (Brier skill from M1's raw p(MIC >= r | x)), at the R thresholds of gentamicin, tobramycin and amikacin. Claim A is made only if A1 and A2 both pass.
- **Claim B (censoring handling, superiority).** The same model M1 has a higher Brier-skill difference (dBSS, §5) than a point regression on log2 MIC that substitutes each censored value by the nearest reported dilution inside its censored set (bound substitution, comparator (b); the as-stated variant (b-stated) is secondary, §4).
- **Audit (no claim): amikacin S <= 4.** Where a binary model must drop rows because the interval straddles the breakpoint, how much do the dropped rows matter? Descriptive, with bounds (§5).

Prior work: Shuaibu 2026 (Zenodo doi:10.5281/zenodo.23279195) did the censored likelihood on Kp MICs, with no breakpoint read-out and no lineage-cluster hold-out; manuscript **UNVERIFIED** (not found; deposit description only). Aselstyne et al. 2026 (bioRxiv doi:10.64898/2026.06.28.734076) relabelled to CLSI by bound substitution and dropped isolates between S and R. Both are cited; neither claim is repeated as ours. Whether Aselstyne used outdated Kp breakpoints is **UNVERIFIED** and is not stated.

## §2. Data

- Yu et al. Mendeley deposit (`doi:10.17632/zs2mbjv7dn.3`), Kp only, plus the v6 AMRFinderPlus outputs (v6 allowlist features, unchanged). No new outside data.
- **Frozen primary drugs (a priori):** gentamicin, tobramycin, amikacin. **Descriptive only, always run and reported:** piperacillin-tazobactam (excluded from the primary because both arms are expected near chance; see §0), and the unshifted controls meropenem, imipenem, cefepime (R >= 4, >= 4, >= 16). Controls' sources: FDA labels and notices, see `NEON22_CROSSCHECK.md` §3. Excluded, reported: cefoxitin (FDA STIC vs CLSI disagree) and tetracycline (current CLSI value UNVERIFIED).
- MIC rows: unit mg/L; non-disk methods; one row per genome; genomes with conflicting intervals dropped; off-grid values (Etest) rounded up to the next doubling dilution and flagged.
- Intervals on the log2 grid: reported k means latent Y in (k-1, k]; "<=k" is (-inf, k]; "<k" is (-inf, k-1]; ">k" is (k, inf); ">=k" is (k-1, inf). Hence P(reported >= r) = P(Y > log2 r - 1).
- **Label vectors are defined by threshold identity, never by dev counts.** Positive class = "reported MIC >= t" (mg/L). The full list is frozen here; nothing else is run as a primary vector.

| Role | Drug | t (mg/L) | Reading |
|---|---|---|---|
| Primary | gentamicin | 4 | EUCAST R and CLSI-current not-S |
| Primary | gentamicin | 8 | CLSI-current R |
| Primary | tobramycin | 4 | EUCAST R and CLSI-current not-S |
| Primary | tobramycin | 8 | CLSI-current R |
| Primary | amikacin | 16 | CLSI-current R and EUCAST R |
| Descriptive (stale CLSI R) | gentamicin, tobramycin, amikacin | 16, 16, 64 | old CLSI R (`desc_stats_v7r2_dev856.json`, `clsi_old` rows) |
| Descriptive control | meropenem, imipenem, cefepime | 4, 4, 16 | unshifted R (FDA sources, `NEON22_CROSSCHECK.md` §3; CLSI M100 itself UNVERIFIED) |
| Descriptive | piperacillin-tazobactam | 16, 32 | see §0 |
| Audit only | amikacin not-S | 8 | S <= 4 |

  That is 5 primary vectors, 3 drugs. On dev-856 the tobramycin vectors t = 4 and t = 8 are nearly the same label set (420 vs 418 positives of 543), so tobramycin is close to one vector. **Holm family = claims A and B on the 5 primary vectors only.** The unshifted controls (meropenem, imipenem, cefepime), pip-tazo, the old-CLSI R vectors and the audit are **outside the Holm family**: descriptive, no p-value gates anything. Control breakpoints are FDA-label values (`NEON22_CROSSCHECK.md` section 3); CLSI M100 itself is **UNVERIFIED** (paywalled), so no control can gate a claim. Excluded and reported: cefoxitin, tetracycline (§2 above).
- Platform and study are **never** features. They are used only for stratified reporting and one sensitivity fit (§5).

## §3. Clusters, splits and inference unit

- **Lineage clusters (label-free, fixed now).** The `fastbaps` cluster of each genome in the deposit metadata: **9 clusters covering all 2,259 genomes** (sizes 610, 576, 425, 217, 112, 96, 77, 77, 69; counted 3 Dec 2026 from `genome_id` and `fastbaps` only). Every genome is scored exactly once, out-of-cluster. Nothing is silently excluded. How the deposit built the `fastbaps` column and its link to Yu's 4 clades are **UNVERIFIED** (no README on the box; the 4-clade cross-tab needs `clade_k`, which is not read). Cluster 15 (425 genomes, 181 STs) is a heterogeneous "diverse remainder" cluster; it is kept as one unit and reported as such.
- **Sensitivity partition:** the 12 SLV-linked MLST groups with >= 20 genomes (1,839 genomes; the other 420 genomes, 359 of them in fastbaps cluster 15, are training-only and never scored there) and the Yu 4-clade leave-one-clade-out. Descriptive; no formal test.
- **Leave-one-cluster-out (LOCO):** train on all other genomes with a usable MIC; score the held-out cluster. No dev-856 genome is used.
- **Eligibility of a (cluster, vector) pair, one rule for every primary endpoint (A1, A2, B):** at least 10 positive and at least 10 negative decidable held-out rows. The rule uses only held-out labels, is identical for every arm, and is applied by the frozen script before any metric is computed. Number of eligible clusters per vector and per drug, and the reason for each exclusion, are reported before any test result. Clusters are never dropped for any other reason. **Not computed for this draft:** per-cluster class counts need held-out labels and are not read before lock. Expectation, not a measurement: dev-856 prevalence at the primary vectors is 40% to 77% (tobramycin t = 8: 418 of 543), so the smallest clusters (69 and 77 genomes, of which only some have an MIC) may fail the 10 / 10 rule for tobramycin.
- **Primary cluster set (pooling rule, frozen; r5): complete-case.** A cluster is in the **primary set** only if it is eligible on **every one of the 5 primary vectors**. Every primary cluster score is then the same 5-vector, 3-drug estimand. Training sets are not affected: the training pool of each fold always contains all other clusters, eligible or not. G' = number of primary clusters. **Floor (S2): G' < 6 means no formal test of claim A or B** (they share one cluster set); only per-cluster and per-drug descriptive tables are reported, and the claims are not made. The r4 partial-drug rule (average over the drug's eligible vectors, then over drugs with at least one) and a drug-level rule are **always reported as sensitivities, labelled exploratory**; if they disagree with the primary set, the primary set decides. Cost, stated plainly: complete-case may lower G', and G' is not knowable before the run.
- **Inference unit = the held-out cluster.** Per primary cluster and metric: average the per-vector difference within each drug, then over the 3 drugs (each drug weight 1). **One number per cluster and per metric.** Cross-drug and cross-fold dependence stay inside that number. Duplicated or near-duplicate vectors cannot add weight, because the average within a drug comes first.
- **Interval (approximate, see §0):** t-interval on the primary cluster-level differences with df = G' - 1. **Primary weights: equal per cluster** (estimand "a typical lineage cluster"; the smallest cluster has 69 genomes). **Always reported, same tables:** (i) **corrected-t sensitivity:** variance of the mean multiplied by c = 1 + sum over primary clusters g of rho_g, with rho_g = mean over the 3 drugs of n_gd / (N_d - n_gd), n_gd = rows with an MIC for drug d in cluster g, N_d = all rows with an MIC for drug d (all 9 clusters, because the training pool of every fold contains the ineligible clusters too). This is the Nadeau & Bengio (2003, Machine Learning 52:239-281; title and pages checked via Crossref) factor 1 + J n_test/n_train with J = G' and the actual per-fold ratio; it equals 1 + G'/(G' - 1) for equal clusters (2.125 at G' = 9). Illustration from cluster sizes alone (genome counts, not MIC rows; no labels): all 9 clusters give c = 2.249; 6 hypothetical primary clusters (the 6 largest) give 2.147. That it applies to leave-one-cluster-out with unequal clusters is UNVERIFIED, so c is a heuristic envelope, not a proof. (ii) **genome-count weights** w_g = n_g, the total genome count of cluster g from `genome_id` and `fastbaps` metadata (effective number of clusters 5.26 at G = 9), normalised over the G' primary (complete-case) clusters; a cluster with no MIC for a primary drug fails the 10 / 10 rule on that drug's vectors and is already outside G'; exploratory per-drug sets renormalise w_g over the clusters eligible for that drug, with a **delete-one-cluster jackknife t** (df = G' - 1; this estimator is a weighted mean, so the jackknife is not redundant for it); (iii) **pooled out-of-fold AUROC and Brier** (different estimand), with a delete-one-cluster jackknife SE; (iv) **exact sign-flip randomisation** of the cluster-level differences shifted by the margin (sensitivity only; it assumes symmetry about the boundary; with G' primary clusters the smallest one-sided p is 2^-G', so at G' = 6 it cannot reach 0.0125 and is reported as uninformative for Holm step 1); (v) r4-style partial-drug and drug-level sets (exploratory, §3 above). **Removed in r5:** the delete-one-cluster jackknife of the unweighted mean (algebraically identical to the naive s/sqrt(G'), checked: difference below 2e-16) and the percentile cluster bootstrap (variance factor (G' - 1)/G' times the naive one, and no t correction; anticonservative at G' <= 9). **Headline wording rule (r6, frozen):** a passing claim is labelled **"robust"** only if **(1)** the corrected-t sensitivity passes **its own independently re-run Holm step-down** at familywise one-sided alpha 0.025 (step 1 at 0.0125 on the smaller of p_A and p_B under corrected-t; if that is rejected, the other at 0.025; for claim A, p_A = max of its two legs under corrected-t) **and (2)** the genome-weighted estimator with jackknife-t passes **its own independently re-run Holm step-down** in the same way. The sensitivity methods do **not** inherit the primary test's realised threshold. Otherwise the sentence says "not robust to variance correction", "not robust to cluster weighting" or both, naming which. The label never changes the Holm decision. With about 9 clusters, intervals may under-cover; this is stated in every report.
- Held-out rows without an MIC are not scored; they are counted.
- The training pool is fixed; the interval reflects variation across held-out clusters, not across training sets (Bates, Hastie & Tibshirani 2024 describe that distinction; cited from memory, not re-checked this session: UNVERIFIED). Stated as a limitation.

## §4. Models (all fixed before any cluster is scored)

- **M1 (primary):** boosted interval-censored AFT on log2 MIC with one global scale sigma **per drug**. LightGBM (4.7.0, already installed in `lgal/.venv`) with a custom interval-censored objective (**decided 3 Dec 2026**, user delegated the open decisions in t97u; no XGBoost install). Implementation `v7/aft_lgb/aft_obj.py`: analytic gradient and Hessian of the interval-censored negative log-likelihood wrt the location T, for bounded, left-censored and right-censored intervals, normal and logistic. The gradient and Hessian are checked against finite differences before lock. Distribution (normal or logistic) and sigma are fixed per fit by the inner grouped CV below, by interval log-likelihood (never by Brier at a breakpoint, never on held-out clusters); the same sigma is used by all 5 seeds. **Interval encoding (checked, §7 (v)):** a reported value k means latent Y in (k - 1, k] on the log2 grid, and P(reported >= r | x) = P(Y > log2 r - 1 | x). **Scores:** average the location T(x) over the 5 seeds, then apply the common sigma. **AUROC is computed on T** (it equals AUROC on p for any breakpoint, because p is a strictly increasing function of T). Brier uses p with **no test-side recalibration and no per-vector recalibration**. A mean-p variant (average the 5 seed probabilities) is a secondary sensitivity; with sigma fixed, the two differ only through seed-to-seed spread of T, whose size is not measured here.
- **(a1) Matched binary comparator (primary):** single boosted binary model (same learner family, same inner folds and same grid size as M1), retrained per label vector on labels re-derived from the MIC intervals; undecidable rows dropped. Seed aggregation is symmetric with M1: the raw margin (log-odds) is averaged over the 5 seeds, then passed through the sigmoid. Rounds and depth by inner grouped CV on log-loss of its own vector.
- **(b) Point regression (primary for claim B):** LightGBM L2 on the reported value on the log2 grid. **Substitution (frozen, grid-aligned with M1):** each censored value is replaced by the nearest reported dilution inside its censored set: "<= c" -> c, "< c" -> c/2, ">= c" -> c, "> c" -> 2c (on the log2 grid: k, k - 1, k, k + 1). This is the same set boundary that M1's intervals use (reported k means latent Y in (k - 1, k]; §2). **(b-stated) secondary:** bound as stated ("> 16" -> 16), which is weaker for ">" values; the difference between (b) and (b-stated) is reported. **Probability mapping, fixed now:** P(reported >= r | x) = 1 - F((log2 r - 0.5 - yhat_b(x)) / s_b), where 0.5 is the half-dilution continuity offset (the same cut-off as M1's P(Y > log2 r - 1) once the location is shifted by 0.5), **F is the CDF of the family M1 selected in that fold and drug** (normal, or logistic with s_b = sigma_b x sqrt(3)/pi), so that claim B does not confound censoring handling with tail family; **(b-N) secondary:** F fixed normal. sigma_b is the **standard deviation of the inner grouped-CV out-of-fold residuals** at the chosen hyperparameters (never in-sample, never held-out). Seeds: mean of yhat_b over 5 seeds. **(b-cal) secondary:** the same with a monotone recalibration of yhat_b per vector fitted on inner OOF predictions, compared with M1-cal. Its AUROC is a function of one location score, so only Brier is a useful contrast.
- **M1-lin (secondary):** linear ridge interval-censored AFT (scipy L-BFGS), single score. **M1-E (exploratory, fixed definition, no role in any claim; never chosen after seeing results):** mean of the M1 and M1-lin probabilities (not a function of one score, so its ranking can differ by breakpoint).
- **M1-cal (secondary, not "zero retraining"):** M1 with a monotone recalibration of T per vector, fitted on inner-CV out-of-fold training predictions only. Reported so that a Brier failure of raw M1 can be read as "needs local recalibration" or not.
- **(a) Committee (secondary):** the v6 committee (5 LightGBM + 1 logistic regression, `lgal`), retrained per vector; undecidable rows dropped.
- **(c) Reference (descriptive audit only):** the v6 committee on recorded labels. Beating (c) at current breakpoints is partly by construction.
- **Tuning protocol (all arms; fixed now).** Nothing is tuned or early-stopped on a held-out cluster, and nothing is transferred from dev-856 (different features). Inside each training set (8 clusters), inner grouped CV uses the same cluster labels: **4 inner folds of 2 clusters each, paired deterministically (r5):** sort the 8 training clusters by genome count descending (ties by fastbaps id ascending) and pair rank 1 with 8, 2 with 7, 3 with 6, 4 with 5; fold order follows the smaller rank. No label is used. Grid, judgement values to be timed on dev before lock: max_depth in {3, 5}; learning rate 0.05 fixed; number of rounds = argmin of the mean inner validation loss with a cap of 500 (this is the only early stopping, and it uses inner folds only); M1 additionally sigma in {0.5, 0.75, 1, 1.5, 2} (log2 units) and normal or logistic. Selection loss: M1 = interval log-likelihood; a1 = log-loss of its own vector; (b) = squared error. Brier at a breakpoint is never a selection loss. Final fit: all 8 training clusters with the chosen setting. M1 and a1 get the same depth grid and the same inner folds.
- Seeds: 5 model seeds per fit. The grid sizes above are shared by M1 and a1.

## §5. Endpoints and tests

**Metrics, per cluster and vector, on decidable held-out rows.** Positive differences favour M1.
- **dAUROC** = AUROC(M1) - AUROC(comparator).
- **dBSS** = (BS_comparator - BS_M1) / BS_ref,g,v, where BS is the mean squared error of the probability on the decidable held-out rows of cluster g and vector v, and **BS_ref,g,v = pihat(1 - pihat)** with pihat the positive share among the decidable **training** rows (all clusters except g). It uses no held-out label (the r3 wording, a scalar pooled over held-out clusters, put held-out labels into the scale; this draft removes that). It is a reference variance, not the Brier score of the constant predictor on the held-out cluster. It is never zero in practice (training prevalence is neither 0 nor 1; checked at run time and reported).

**Claim A (portability), intersection-union:**
- A1: lower limit of the cluster-level mean dAUROC (M1 minus a1) > -0.02 (judgement, not clinical; sensitivity 0.015 and 0.03).
- A2: lower limit of the cluster-level mean dBSS (M1 minus a1) > -0.03 (judgement; sensitivity 0.02 and 0.05). Roughly: M1's Brier may be no more than a few percent worse than a1's, scaled by the reference. If BSS(a1) = 0.6 this allows BSS(M1) = 0.57.
- p_A = max(p_A1, p_A2). Both parts use the same unit and df. Both are required for claim A.

**Claim B (censoring handling), superiority:** lower limit of the cluster-level mean **dBSS** (M1 minus b; the same scale as A2, raw Brier differences are secondary only) > 0. Primary vectors and primary cluster set as in A.

**Familywise rule (explicit): Holm across the two claims at one-sided familywise alpha = 0.025.** The smaller of p_A and p_B is compared with 0.0125; if rejected, the other is compared with 0.025. No other primary test exists. A claim is the whole IUT or nothing.

**Positive result = claim A rejected, or claim B rejected.** Each is reported whatever the other shows. Claim A alone is "non-inferior ranking and probabilities for this pipeline on these drugs"; claim B alone is "better probabilities than bound substitution". Neither is a clinical claim. The reduced result "A1 passes, A2 does not" is reported as a **secondary** "ranking portability only" finding at unadjusted alpha 0.025, labelled as not familywise-controlled; claim A is then **not** made.

**Descriptive flag (never changes a result):** for each drug, "NI uninformative" if pooled AUROC(a1) < 0.60 or BSS(a1) <= 0.

**Amikacin S <= 4 audit (no claim, no gate; always run):**
1. Decidability map: share of rows undecidable by cluster and by platform (including unknown platform).
2. M1 vs (a1) on decidable rows, AUROC and Brier, with this stated limit: decidable rows are selected on panel and on outcome (on a panel with lowest dilution 8, only resistant isolates are decidable; dev-856: 191 of 585 rows undecidable, "<= 8" on 184 rows). Brier on this subset is biased against M1 by construction. The result is about isolates with decidable labels only.
3. **Sharp Brier-difference bounds over free completions of the straddling held-out rows:** for a row with scores p1 (M1) and p2 (comparator), d(0) = p1^2 - p2^2 and d(1) = (p2 - p1)(2 - p1 - p2) (checked numerically on synthetic p: d(1) - d(0) = 2(p2 - p1), max error 2e-16); the bounds on the **mean** Brier difference BS(M1) - BS(comparator) over the N held-out rows with an MIC (decidable and straddling) are (1/N) x the sums of row-wise minima and maxima; the **width is (2/N) x sum over straddling rows of |p1 - p2|** (r3 omitted the 1/N). Reported as an audit, not as a pass rule (worst-case superiority is near impossible).
4. A covariate-defined resolving stratum: rows from platforms whose training-pool rows are >= 90% decidable; M1 vs (a1) there, with a note that platform can be unknown for about a third of rows. Eligibility by rule; descriptive.
5. Approximate AUROC "sweep bounds" (all-S, all-not-S, score-threshold sweep). Not proven sharp.

**Other pre-registered secondaries (reported, not gating):**
1. M1-E, M1-lin, M1-cal vs a1 and vs the committee (a): dAUROC and dBSS with CI.
2. Calibration slope and intercept of p per arm; nAUPRC; interval log-likelihood vs an intercept-only null for M1, M1-lin and (b); essential agreement (+/- 1 dilution) on exact rows.
3. Descriptive drugs: pip-tazo and controls, dAUROC and dBSS (M1 minus a1) with the same margins. Outside the Holm family; no p-value gates anything.
4. Three-class S/I(SDD)/R ranked probability score, M1 vs a pair of binary models. Descriptive.
5. M1 vs (c) at current and old CLSI (descriptive audit).
6. Platform-stratified metrics; M1 refit on the largest single platform only (censoring sensitivity); per-ST error tables; panel bound x cluster Cramer's V (descriptive).
7. Wrong calls within 1 dilution of the threshold vs further (no assay-noise claim); very major / major error rates (descriptive).
8. Sensitivity of A1, A2 and B to the partition (SLV-12, Yu 4-clade), weights, margins, and leaving out cluster 15.

## §6. Power and feasibility (honest notes)

- Own arithmetic (noncentral t, scipy; `v7/sim_r4/power_r4.py`, rerun 3 Dec 2026; SD = between-cluster SD of the cluster-level difference, **unknown**). One-sided t test on G cluster-level numbers; k = (margin + true difference) / SD. **Single test at alpha .025, G = 9:** margin 0.02 AUROC, true difference 0: 0.75 / 0.42 / 0.18 at SD 0.02 / 0.03 / 0.05. **Holm first step (alpha .0125), same setting: 0.61 / 0.29 / 0.11** (r3 already listed these; r4 states them as the headline numbers). Table, power by k at alpha .0125 | .025: G = 9: k = 0.75: 0.37 | 0.51; k = 1: 0.61 | 0.75; k = 1.5: 0.93 | 0.97; k = 2: 1.00 | 1.00. G = 7: k = 1: 0.44 | 0.60; k = 1.5: 0.81 | 0.91. G = 6: k = 1: 0.35 | 0.51; k = 1.5: 0.69 | 0.83.
- **Brier-skill leg of claim A (margin 0.03), alpha .0125, G = 9, true difference 0:** 0.93 / 0.61 / 0.24 at SD(dBSS) 0.02 / 0.03 / 0.05 (alpha .025: 0.35 at SD 0.05). SD(dBSS) is **unknown** and no figure for it is claimed (Neon's "2 to 3 times the AUROC SD" and its BSS levels 0.40-0.90 for amikacin and gentamicin are asserted without a source: UNVERIFIED, not used).
- **Claim A is an intersection-union test:** its power is at most the smaller of its two legs. Example, both legs at SD 0.03: min = 0.29; if the legs were independent the joint power would be about 0.18 (the legs are not independent; the truth lies between).
- **If the corrected-t sensitivity (c about 2.1 to 2.25) were the decision rule instead,** power would fall to about 0.31 / 0.14 / 0.06 (AUROC leg, alpha .0125, c = 2.125) and 0.64 / 0.31 / 0.12 (Brier leg). It is not the decision rule; it is half of the "robust" label (the other half is the genome-weighted jackknife-t). A positive claim that is "not robust" is to be expected in many scenarios. **Complete-case cost:** if the primary set shrinks, power falls along the r4 table (G' = 7: 0.44 at k = 1, alpha .0125; G' = 6: 0.35).
- A paired difference of two highly correlated arms may have a small SD, but the correlation is **UNVERIFIED**. Dev-856 cannot measure it (different features).
- Expectation, stated plainly: the AUROC part of claim A has a fair chance if M1's ranking is close to a1's. The Brier part (A2) is the most likely to fail, because a1 directly fits each cut-off and M1 rests on a parametric tail with one global sigma. Claim B has a mechanism (bound substitution biases location near the tails) but no evidence from this deposit.
- **Claim B, synthetic illustration only (not evidence about this deposit; `v7/sim_r4/sim_b_censoring.py`, `v7/sim_r5/sim_b_unit_r5.py`):** with a correctly specified linear latent model, a fair (b) (OOF-style scale, half-dilution offset) is behind M1 by only 0.002 to 0.006 in dBSS when about 13% of values are censored, and by 0.013 to 0.21 when 46% to 52% are censored and the cut-off sits near the censoring bound. **r5 convention check (synthetic, 45% censored, panel 1..4 on the log2 grid, normal truth):** at the cut-off at the upper panel limit, dBSS of M1 over (b-stated) was 0.087 but over the grid-aligned (b) only 0.024; at the two interior cut-offs it was 0.101 and 0.013 (stated) vs 0.094 and 0.018 (aligned). So the substitution convention can inflate claim B several-fold at cut-offs at the panel limit; r5 uses the stronger, grid-aligned (b) as primary. Tail family (logistic truth, normal (b) vs logistic (b)) changed (b)'s Brier by at most 0.0014 (about 0.007 in dBSS units) in the same runs, so the family confound is small in these synthetic cases but is removed by design. Dev-856 censoring is heavy (gentamicin 60% non-exact, tobramycin 75%, amikacin 66%), but the gain depends on how close each primary vector is to the panel limits. A cross-cluster SD near the small-gain end would make claim B undetectable at G' = 9.
- **Nothing here guarantees a positive result.** A null on claim A, claim B or both is a real possibility. Fallbacks are pre-registered (§7, §8).
- Dev-856 shows (a1) keeps >= 98.8% of rows at every R threshold, so a superiority win of M1 over a1 at R thresholds is not expected; claim A is non-inferiority on purpose.
- Compute: one LOCO run = 9 clusters x 3 primary drugs x 5 primary vectors x 8 arms x 5 seeds, plus inner CV (4 folds x grid), plus the descriptive drugs. Timed on dev before lock; the grid in §4 is cut first if it does not fit S4.

## §7. Dev-only sanity check (after lock, before any cluster is scored)

- Data: dev-856 only, pan-matrix features (777 genomes; 0 of 856 have AMRFinderPlus output). The feature mismatch with §2 is a known limitation, so **no accuracy or SD threshold is tied to this check.**
- Split: 5-fold GroupKFold by MLST ST.
- Proceed to §3 to §5 only if all hold: (i) the M1 gradient check passes; (ii) on at least 2 of the 3 primary drugs, held-out interval log-likelihood of M1 beats the intercept-only null (Shuaibu's LOSO scores for these drugs were near 0 nats); (iii) the pooled calibration slope of p(MIC >= r) at the primary vectors for M1 is in [0.7, 1.3]; (iv) a1 vs M1 AUROC and Brier on dev are computed and reported (no threshold); (v) the **interval-alignment unit test** passes: on synthetic two-fold-dilution data with known latent location and sigma, M1's Brier at P(Y > log2 r - 1) is within 0.001 of the oracle Brier and its calibration slope is within [0.97, 1.03] at 4 cut-offs (the 0.001 and the slope band are judgements; a software check on synthetic data only, no claim about real data) (`v7/sim_r4/sim_interval_alignment.py`; draft run: oracle 0.0904 / 0.1077 / 0.0900 / 0.0528 vs fitted aligned 0.0904 / 0.1077 / 0.0900 / 0.0528, slopes 0.996 to 1.004; the misaligned cut-off P(Y > log2 r) gave 0.168 / 0.186 / 0.143 / 0.078). **(v-b) (b) unit test (r5):** on the same synthetic data with **zero censoring**, (b) with the half-dilution offset and the matched family must be within 0.001 of the oracle Brier at the same 4 cut-offs (draft run `v7/sim_r5/sim_b_unit_r5.out`: gaps 0.0001 to 0.0003); with censoring, the grid-aligned substitution is applied as in §4 and the dBSS of M1 over (b) is reported at each cut-off (software check, no claim). The numbers "2 of 3" and [0.7, 1.3] are judgements, not derived. **(v-b, r6) logistic family:** the same zero-censoring parity test is run with logistic truth and the moment-matched logistic (b) (s_b = residual SD x sqrt(3)/pi). Draft run `v7/sim_r6/unit_logistic.out`: matched gap to oracle Brier +0.00003 to +0.00006 at 4 cut-offs; without moment matching +0.0076 to +0.0106. Extreme-value is not in M1's grid (normal or logistic only), so no extreme case is needed. Synthetic data only, no claim about real data.
- If the check fails: **fallback (pre-registered):** an audit paper on label staleness, censoring structure and partial-identification bounds, descriptive only, no model-superiority claim. No cluster is scored.
- **Decided 3 Dec 2026 (user t97u delegated):** dev-856 is annotated with AMRFinderPlus from BV-BRC public assemblies (802 of 856 available), and the dev check uses those AMRFinderPlus features, the same family as §2. The 54 dev genomes not on BV-BRC are left out of the dev check and counted in the report.

## §8. Stop rules

- S1: dev check fails: fallback in §7; no cluster is scored.
- S2: fewer than 6 primary clusters (G' < 6; complete-case set, §3): no formal test of claim A or claim B; descriptive tables only; the claims are not made. Eligibility counts are reported first.
- S3: the M1 gradient check fails, or XGBoost cannot be installed and the fallback is not ready: fix before lock; never after.
- S4: peak RSS > 2.5 GiB: fewer threads; arms and seeds never change.

## §9. Deviations policy

- Any change after lock goes to `v7/DEVIATIONS.md` with time (IST), reason and the affected sections, before any affected result exists.
- After any cluster prediction exists, only bug fixes are allowed. Both the original and the fixed results are reported.
- No tuning on held-out clusters. No change of thresholds, margins, drugs, clusters, weights or metrics after seeing results.
- Unlisted variants are never treated as neutral. No feature family is dropped because it is lineage-associated.

## §10c. What changed from r4 to r5 (Neon round 5 and `NEON25_CROSSCHECK.md`)

*Historical table. The "robust" row below records r5. r6 replaced it: each sensitivity method re-runs its own Holm step-down (§3, headline wording rule).*

| Item | r4 | r5 |
|---|---|---|
| Pooling | partial-drug averaging (drug-level mean over eligible vectors, then over drugs with at least one); complete-case a sensitivity | **complete-case primary** (eligible on all 5 primary vectors); partial and drug-level sets exploratory; floor G' < 6 means no formal test |
| (b) substitution | bound as stated ("> 16" -> 16) | grid-aligned (">c" -> 2c, "<c" -> c/2); as-stated is (b-stated), secondary |
| (b) tail family | fixed normal | same family as M1 in that fold and drug; (b-N) secondary |
| Claim B scale | dBSS in section 5, "Brier skill" in section 1 | dBSS everywhere; raw Brier secondary |
| (b) unit test | M1 only | + (b) zero-censoring parity test (section 7 (v-b)) |
| Jackknife | delete-one on the unweighted mean (redundant) | removed; jackknife only for genome-weighted and pooled OOF |
| Bootstrap | percentile cluster bootstrap | removed; exact sign-flip as sensitivity |
| Corrected-t factor | 1 + G'/(G' - 1) | 1 + sum rho_g from actual sizes, training = all other clusters |
| "robust" | corrected-t only, threshold unstated | corrected-t AND genome-weighted jackknife-t at the Holm threshold the claim passed; names what failed (historical; superseded in r6 by independent Holm per sensitivity method) |
| Inner fold pairing | "4 folds of 2 clusters" | deterministic: size rank 1-8, 2-7, 3-6, 4-5 |
| Controls | descriptive | explicitly outside the Holm family; CLSI values UNVERIFIED |


## §10. What changed from r3 to r4 (Neon round 4 and this cross-check)

| Item | r3 | r4 |
|---|---|---|
| Inference wording | t-interval, df = G - 1 | stated approximate; corrected-t, jackknife, bootstrap, pooled-OOF always reported; "robust" flag in every claim sentence |
| Eligibility | AUROC 10/10, Brier >= 20 rows (cluster sets could differ) | one 10/10 rule for A1, A2 and B; counts reported first |
| BS_ref | scalar pooled over held-out clusters | pihat(1 - pihat) from training rows of each fold; no held-out label |
| Tuning | inner grouped CV, grouping unstated | 4 inner folds of 2 clusters; fixed grid; rounds by inner CV; nothing from dev; Brier never a selection loss |
| (b) probability | normal with residual SD "estimated in training" | normal, inner-OOF residual SD, half-dilution offset; (b-cal) secondary |
| Seeds | T averaged (M1) | unchanged for M1; a1 averages log-odds; mean-p sensitivity; M1-E exploratory, fixed definition |
| Vector list | 5 primary + controls in prose | table; old CLSI R vectors added as descriptive |
| Interval encoding | stated | stated and checked on synthetic data (unit test in §7 (v)) |
| Power | one table, alpha .025 headline | Holm step-1 headline, Brier leg, IUT, corrected-t numbers |
| C1 bound | sum, no 1/N | mean, width (2/N) sum of abs differences |

## §10b. What changed from r2 to r3

| Item | r2 | r3 |
|---|---|---|
| Unit | 12 SLV groups (1,839 genomes); 420 never scored | 9 fastbaps clusters, all 2,259 genomes scored out-of-cluster |
| Primary metric | AUROC only | AUROC (on T) and Brier skill (raw M1 probabilities), IUT for portability |
| Superiority | C1 (amikacin S <= 4, decidable subset, gated by straddle share) | demoted to an audit with sharp Brier bounds; new claim B: M1 vs (b) Brier |
| Familywise rule | implicit, one pooled number | explicit: Holm across claims A and B at 0.025 |
| Margin | 0.03 AUROC | 0.02 AUROC and 0.03 Brier skill |
| Gate | test-fold AUROC(a1) >= 0.70 | a priori drug freeze (outcome-informed, disclosed) plus a descriptive flag |
| Vectors | merged by dev counts | threshold identity; within-drug average first |
| Estimator | unweighted t-interval | equal weights primary; genome-weighted, jackknife, bootstrap always reported |
| Seeds / ties | scores averaged | T averaged over seeds; AUROC on T |
| Fixed sequence | M1 vs (b) behind C1 and C2 | M1 vs (b) is its own claim under Holm |

## §10d. Decisions on the open items (3 Dec 2026, user t97u: "do the best or whatever is needed for best results")

1. **Software: LightGBM custom interval-censored objective** (no XGBoost install). Gradient/Hessian check `v7/aft_lgb/aft_obj.py`, 20,000 synthetic rows, sigma in {0.5, 0.8, 2}, normal and logistic, bounded/left/right censoring: max |analytic - finite difference| 3.4e-09 (gradient) and 7.9e-08 (Hessian); no negative Hessian. Synthetic recovery `v7/aft_lgb/fit_check.py` (50% censored): correlation of predicted vs true location 0.9915 (normal) and 0.9785 (logistic); mean bias about +0.18 log2 units in both, not yet explained (possible causes: boosting shrinkage, censoring mix); to be checked in the §7 unit test before any cluster is scored.
2. **Dev-856 features: annotate with AMRFinderPlus** from BV-BRC public assemblies (same public API and AMRFinderPlus 4.2.7 `--plus` settings as the 2,259 evaluation genomes, `v51/fetch_annotate.sh`). 802 of 856 dev genomes are on BV-BRC; 54 are not (`v7/dev856_annot/dev856_bvbrc_ids.txt`). Dev-856 stays disjoint from the 2,259 (checked: 0 overlap). The dev check (§7) then uses the same feature family as §2.
3. **Cluster list frozen (label-free):** `v7/cluster_list_fastbaps_2259.tsv` (genome_id, fastbaps; 2,259 rows; 9 clusters 610, 576, 425, 217, 112, 96, 77, 77, 69).
4. **E. coli: not added.** Not part of the Neon-approved r6.
5. fastbaps documentation stays UNVERIFIED; no `clade_k` cross-tab.

## §11. Open items before lock

1. Neon round 6 (separate blocking from editorial flaws).
2. User OK to install XGBoost (software only) or use the LightGBM fallback.
3. User decision on annotating dev-856 with AMRFinderPlus (BV-BRC assemblies; t80u scope to confirm).
4. Check the documentation of the deposit's `fastbaps` column (UNVERIFIED). A descriptive cross-tab with Yu's 4 clades needs reading `clade_k` and the user's explicit OK; not planned.
5. Freeze the cluster list and script (sha256) at lock.
6. Optional, needs the user's OK: a second species (E. coli aminoglycosides, same deposit) to add clusters. Not part of this draft.
