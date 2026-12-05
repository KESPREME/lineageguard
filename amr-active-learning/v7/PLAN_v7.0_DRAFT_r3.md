# LineageGuard-BP: PLAN v7.0 (DRAFT r3, NOT LOCKED)

**Status: DRAFT r3**, 3 Dec 2026 (IST). Built from Neon (High) rounds 1 to 3 and the cross-checks `v7/NEON21_CROSSCHECK.md`, `NEON22_CROSSCHECK.md`, `NEON23_CROSSCHECK.md`. **Not locked.** There is no `PLAN_v7.0.lock`. Locking needs Nipun's explicit approval and a Neon round 4 that ends in VERDICT: OK or a stated residual risk. Prepared by Grok Bot (research assistant); no AI is an author. No model has been fitted for this draft. No `clade_k` row, T' label or sealed outer label was read.

**What came before.** PLAN_v5.1 closed null (0/11). PLAN_v6.0 closed null (1/11, needed 3; `v6/screen_v60.json`, `PLAN_v6.0.lock`). Both stand as reported. v7.0 is a new question, not a re-analysis of v6.

## §0. Inferential status (fixed now)

- Every v7.0 run on the Kp genomes with AMRFinderPlus features is a **pre-registered internal development study**. The v5.1 and v6.0 screens already saw the labels of these genomes. The status is never upgraded after a run.
- Wording rule: "pre-registered development result". Never "confirmatory", "validated" or "clinically validated". Predictions are associations, never causes. No clinical-use claim.
- **Overlap statement.** Dev-856 (Kp genomes that are only `training`/`val` in every Yu split) is disjoint from the 2,259 evaluation genomes (checked 3 Dec 2026: none of the 856 has an AMRFinderPlus file). Dev-856 is never used for training or scoring in §3 to §5.
- **Outcome-informed choices (disclosed).** The drug freeze (§2) and the control list were fixed after the v6 screens, which saw these genomes' labels (for example pip-tazo zero-shot AUROC 0.548). They are not blind. The direction is conservative: they remove drugs where both arms are near chance, which could pass a non-inferiority test trivially.
- A confirmatory claim would need fresh data (for example newer NCBI AST records), which needs the user's OK and a new pre-registration.
- Estimand: "performance of this pipeline, trained on the other lineage clusters of this deposit, on a held-out lineage cluster". It does not cover other datasets, species or clinical performance. Clusters are not independent draws from a population (§3).

## §1. Questions

- **Claim A (portability, non-inferiority).** One censored-interval model M1, trained once on MIC intervals, is not worse than binary models retrained per breakpoint, on (A1) **ranking** (AUROC) and (A2) **probability** (Brier skill from M1's raw p(MIC >= r | x)), at the R thresholds of gentamicin, tobramycin and amikacin. Claim A is made only if A1 and A2 both pass.
- **Claim B (censoring handling, superiority).** The same model M1 has better Brier skill than a point regression on log2 MIC that substitutes censored bounds as exact values (bound substitution, comparator (b)).
- **Audit (no claim): amikacin S <= 4.** Where a binary model must drop rows because the interval straddles the breakpoint, how much do the dropped rows matter? Descriptive, with bounds (§5).

Prior work: Shuaibu 2026 (Zenodo doi:10.5281/zenodo.23279195) did the censored likelihood on Kp MICs, with no breakpoint read-out and no lineage-cluster hold-out; manuscript **UNVERIFIED** (not found; deposit description only). Aselstyne et al. 2026 (bioRxiv doi:10.64898/2026.06.28.734076) relabelled to CLSI by bound substitution and dropped isolates between S and R. Both are cited; neither claim is repeated as ours. Whether Aselstyne used outdated Kp breakpoints is **UNVERIFIED** and is not stated.

## §2. Data

- Yu et al. Mendeley deposit (`doi:10.17632/zs2mbjv7dn.3`), Kp only, plus the v6 AMRFinderPlus outputs (v6 allowlist features, unchanged). No new outside data.
- **Frozen primary drugs (a priori):** gentamicin, tobramycin, amikacin. **Descriptive only, always run and reported:** piperacillin-tazobactam (excluded from the primary because both arms are expected near chance; see §0), and the unshifted controls meropenem, imipenem, cefepime (R >= 4, >= 4, >= 16). Controls' sources: FDA labels and notices, see `NEON22_CROSSCHECK.md` §3. Excluded, reported: cefoxitin (FDA STIC vs CLSI disagree) and tetracycline (current CLSI value UNVERIFIED).
- MIC rows: unit mg/L; non-disk methods; one row per genome; genomes with conflicting intervals dropped; off-grid values (Etest) rounded up to the next doubling dilution and flagged.
- Intervals on the log2 grid: reported k means latent Y in (k-1, k]; "<=k" is (-inf, k]; "<k" is (-inf, k-1]; ">k" is (k, inf); ">=k" is (k-1, inf). Hence P(reported >= r) = P(Y > log2 r - 1).
- **Label vectors are defined by threshold identity, never by dev counts.** "Reported MIC >= t" as the positive class. Primary vectors: gentamicin t = 4 and t = 8; tobramycin t = 4 and t = 8; amikacin t = 16. (Gentamicin t = 4 is EUCAST R and CLSI-current not-S; t = 8 is CLSI-current R. Tobramycin t = 4 is EUCAST R and CLSI-current not-S; t = 8 is CLSI-current R. Amikacin t = 16 is both CLSI-current and EUCAST R.) Descriptive pip-tazo: t = 16 and t = 32. Audit vector: amikacin not-S, t = 8 (S <= 4). Breakpoint source table: `NEON21_CROSSCHECK.md` §2.
- Platform and study are **never** features. They are used only for stratified reporting and one sensitivity fit (§5).

## §3. Clusters, splits and inference unit

- **Lineage clusters (label-free, fixed now).** The `fastbaps` cluster of each genome in the deposit metadata: **9 clusters covering all 2,259 genomes** (sizes 610, 576, 425, 217, 112, 96, 77, 77, 69; counted 3 Dec 2026 from `genome_id` and `fastbaps` only). Every genome is scored exactly once, out-of-cluster. Nothing is silently excluded. How the deposit built the `fastbaps` column and its link to Yu's 4 clades are **UNVERIFIED** (no README on the box; the 4-clade cross-tab needs `clade_k`, which is not read). Cluster 15 (425 genomes, 181 STs) is a heterogeneous "diverse remainder" cluster; it is kept as one unit and reported as such.
- **Sensitivity partition:** the 12 SLV-linked MLST groups with >= 20 genomes (1,839 genomes; the other 420 genomes, 359 of them in fastbaps cluster 15, are training-only and never scored there) and the Yu 4-clade leave-one-clade-out. Descriptive; no formal test.
- **Leave-one-cluster-out (LOCO):** train on all other genomes with a usable MIC; score the held-out cluster. No dev-856 genome is used.
- **Eligibility of a (cluster, vector) pair**, applied at run time by rule: for **Brier**, >= 20 decidable held-out rows (no class-count rule); for **AUROC**, >= 10 positive and >= 10 negative decidable rows. Counts of ineligible pairs are reported.
- **Inference unit = the held-out cluster.** Per cluster, per metric: average the per-vector difference over the drug's eligible vectors, then over drugs with at least one eligible vector (each drug weight 1). **One number per cluster and per metric.** Cross-drug and cross-fold dependence stay inside that number. Duplicated or near-duplicate vectors cannot add weight, because the average within a drug comes first.
- **Interval:** t-interval on the cluster-level differences with df = (eligible clusters - 1). **Primary weights: equal per cluster** (estimand "a typical lineage cluster"; the smallest cluster has 69 genomes). **Sensitivity, always reported:** genome-count weights (effective number of clusters 5.26 under these weights), delete-one-cluster jackknife, cluster bootstrap. With about 9 clusters, intervals may under-cover; this is stated in every report.
- Held-out rows without an MIC are not scored; they are counted.
- The training pool is fixed; the interval reflects variation across held-out clusters, not across training sets (Bates, Hastie & Tibshirani 2024 describe that distinction; cited from memory, not re-checked this session: UNVERIFIED). Stated as a limitation.

## §4. Models (all fixed before any cluster is scored)

- **M1 (primary):** boosted interval-censored AFT on log2 MIC with one global scale sigma. XGBoost `survival:aft` if the user approves installing XGBoost; otherwise LightGBM with a custom interval-censored objective. The gradient and Hessian are checked against finite differences before lock. Distribution (normal or logistic) and sigma are chosen by inner grouped CV on the real features inside each training set, by interval log-likelihood (never by Brier at a breakpoint, never on held-out clusters). **Scores:** average the location T(x) over the 5 seeds, then P(MIC >= r | x) = P(Y > log2 r - 1 | x) with the common sigma. **AUROC is computed on T** (it equals AUROC on p for any breakpoint, because p is a strictly increasing function of T; computing on T avoids float ties at 0 or 1). Brier uses p with **no test-side recalibration and no per-vector recalibration**.
- **(a1) Matched binary comparator (primary):** single boosted binary model (same learner family and grid size as M1), retrained per label vector on labels re-derived from the MIC intervals; undecidable rows dropped. Hyperparameters by inner grouped CV on log-loss of its own vector.
- **(b) Point regression (primary for claim B):** LightGBM L2 on log2 MIC with censored bounds used as exact values; P(R) from a normal with residual SD estimated in training. Its AUROC is also a function of one location score, so only Brier is a useful contrast.
- **M1-lin (secondary):** linear ridge interval-censored AFT (scipy L-BFGS), single score. **M1-E:** mean of the M1 and M1-lin probabilities. Note: M1-E is not a function of one score, so its ranking can differ by breakpoint.
- **M1-cal (secondary, not "zero retraining"):** M1 with a monotone recalibration of T per vector, fitted on inner-CV out-of-fold training predictions only. Reported so that a Brier failure of raw M1 can be read as "needs local recalibration" or not.
- **(a) Committee (secondary):** the v6 committee (5 LightGBM + 1 logistic regression, `lgal`), retrained per vector; undecidable rows dropped.
- **(c) Reference (descriptive audit only):** the v6 committee on recorded labels. Beating (c) at current breakpoints is partly by construction.
- Grids: one small grid per learner, same size for M1 and (a1), chosen in the inner CV. Seeds: 5 model seeds per fit.

## §5. Endpoints and tests

**Metrics, per cluster and vector, on decidable held-out rows.** Positive differences favour M1.
- **dAUROC** = AUROC(M1) - AUROC(comparator).
- **dBSS** = (BS_comparator - BS_M1) / BS_ref,v, where BS is the mean squared error of the probability and BS_ref,v is one fixed scalar per vector: the Brier score of the training-prevalence constant predictor, pooled over all held-out clusters. Using a fixed scalar avoids unstable per-cluster denominators.

**Claim A (portability), intersection-union:**
- A1: lower limit of the cluster-level mean dAUROC (M1 minus a1) > -0.02 (judgement, not clinical; sensitivity 0.015 and 0.03).
- A2: lower limit of the cluster-level mean dBSS (M1 minus a1) > -0.03 (judgement; sensitivity 0.02 and 0.05). Roughly: M1's Brier may be no more than a few percent worse than a1's, scaled by the reference. If BSS(a1) = 0.6 this allows BSS(M1) = 0.57.
- p_A = max(p_A1, p_A2). Both parts use the same unit and df. Both are required for claim A.

**Claim B (censoring handling), superiority:** lower limit of the cluster-level mean dBSS (M1 minus b) > 0. Primary vectors as in A.

**Familywise rule (explicit): Holm across the two claims at one-sided familywise alpha = 0.025.** The smaller of p_A and p_B is compared with 0.0125; if rejected, the other is compared with 0.025. No other primary test exists. A claim is the whole IUT or nothing.

**Positive result = claim A rejected, or claim B rejected.** Each is reported whatever the other shows. Claim A alone is "non-inferior ranking and probabilities for this pipeline on these drugs"; claim B alone is "better probabilities than bound substitution". Neither is a clinical claim. The reduced result "A1 passes, A2 does not" is reported as a **secondary** "ranking portability only" finding at unadjusted alpha 0.025, labelled as not familywise-controlled; claim A is then **not** made.

**Descriptive flag (never changes a result):** for each drug, "NI uninformative" if pooled AUROC(a1) < 0.60 or BSS(a1) <= 0.

**Amikacin S <= 4 audit (no claim, no gate; always run):**
1. Decidability map: share of rows undecidable by cluster and by platform (including unknown platform).
2. M1 vs (a1) on decidable rows, AUROC and Brier, with this stated limit: decidable rows are selected on panel and on outcome (on a panel with lowest dilution 8, only resistant isolates are decidable; dev-856: 191 of 585 rows undecidable, "<= 8" on 184 rows). Brier on this subset is biased against M1 by construction. The result is about isolates with decidable labels only.
3. **Sharp Brier-difference bounds over free completions of the straddling held-out rows:** for a row with scores p1 (M1) and p2 (comparator), d(0) = p1^2 - p2^2 and d(1) = (p2 - p1)(2 - p1 - p2); the bounds are the sums of row-wise minima and maxima; the width is 2 * sum |p1 - p2| over straddling rows. Reported as an audit, not as a pass rule (worst-case superiority is near impossible).
4. A covariate-defined resolving stratum: rows from platforms whose training-pool rows are >= 90% decidable; M1 vs (a1) there, with a note that platform can be unknown for about a third of rows. Eligibility by rule; descriptive.
5. Approximate AUROC "sweep bounds" (all-S, all-not-S, score-threshold sweep). Not proven sharp.

**Other pre-registered secondaries (reported, not gating):**
1. M1-E, M1-lin, M1-cal vs a1 and vs the committee (a): dAUROC and dBSS with CI.
2. Calibration slope and intercept of p per arm; nAUPRC; interval log-likelihood vs an intercept-only null for M1, M1-lin and (b); essential agreement (+/- 1 dilution) on exact rows.
3. Descriptive drugs: pip-tazo and controls, dAUROC and dBSS (M1 minus a1) with the same margins.
4. Three-class S/I(SDD)/R ranked probability score, M1 vs a pair of binary models. Descriptive.
5. M1 vs (c) at current and old CLSI (descriptive audit).
6. Platform-stratified metrics; M1 refit on the largest single platform only (censoring sensitivity); per-ST error tables; panel bound x cluster Cramer's V (descriptive).
7. Wrong calls within 1 dilution of the threshold vs further (no assay-noise claim); very major / major error rates (descriptive).
8. Sensitivity of A1, A2 and B to the partition (SLV-12, Yu 4-clade), weights, margins, and leaving out cluster 15.

## §6. Power and feasibility (honest notes)

- Own arithmetic (noncentral t, scipy 1.18.1; SD = between-cluster SD of the pooled difference, **unknown**; margin 0.02 AUROC; true difference 0 / -0.01): G = 9: alpha .025: 0.75 / 0.26 at SD 0.02; 0.42 / 0.14 at SD 0.03; 0.18 / 0.08 at SD 0.05. At alpha .0125 (Holm first step), true difference 0: 0.61, 0.29, 0.11. Margin 0.03 at G = 9, alpha .025, true difference 0: 0.97, 0.75, 0.35. In SD units k = (margin + true difference) / SD, G = 9: power 0.26, 0.51, 0.75, 0.97 for k = 0.5, 0.75, 1.0, 1.5. Fewer than 9 eligible clusters (for AUROC) lowers these numbers; G = 6 at margin 0.02, SD 0.03: 0.26.
- A paired difference of two highly correlated arms may have a small SD, but the correlation is **UNVERIFIED**. Dev-856 cannot measure it (different features).
- Expectation, stated plainly: the AUROC part of claim A has a fair chance if M1's ranking is close to a1's. The Brier part (A2) is the most likely to fail, because a1 directly fits each cut-off and M1 rests on a parametric tail with one global sigma. Claim B has a mechanism (bound substitution biases location near the tails) but no evidence from this deposit.
- **Nothing here guarantees a positive result.** A null on claim A, claim B or both is a real possibility. Fallbacks are pre-registered (§7, §8).
- Dev-856 shows (a1) keeps >= 98.8% of rows at every R threshold, so a superiority win of M1 over a1 at R thresholds is not expected; claim A is non-inferiority on purpose.
- Compute: one LOCO run = <= 9 clusters x 3 primary drugs x <= 2 label vectors x 8 arms x 5 seeds, plus inner CV, plus the descriptive drugs. Timed on dev before lock.

## §7. Dev-only sanity check (after lock, before any cluster is scored)

- Data: dev-856 only, pan-matrix features (777 genomes; 0 of 856 have AMRFinderPlus output). The feature mismatch with §2 is a known limitation, so **no accuracy or SD threshold is tied to this check.**
- Split: 5-fold GroupKFold by MLST ST.
- Proceed to §3 to §5 only if all hold: (i) the M1 gradient check passes; (ii) on at least 2 of the 3 primary drugs, held-out interval log-likelihood of M1 beats the intercept-only null (Shuaibu's LOSO scores for these drugs were near 0 nats); (iii) the pooled calibration slope of p(MIC >= r) at the primary vectors for M1 is in [0.7, 1.3]; (iv) a1 vs M1 AUROC and Brier on dev are computed and reported (no threshold). The numbers "2 of 3" and [0.7, 1.3] are judgements, not derived.
- If the check fails: **fallback (pre-registered):** an audit paper on label staleness, censoring structure and partial-identification bounds, descriptive only, no model-superiority claim. No cluster is scored.
- If annotating dev-856 with AMRFinderPlus is approved first (needs BV-BRC assemblies), the check uses those features. The choice is made before lock.

## §8. Stop rules

- S1: dev check fails: fallback in §7; no cluster is scored.
- S2: fewer than 6 eligible clusters for an endpoint: that endpoint is descriptive only, and its claim is not made.
- S3: the M1 gradient check fails, or XGBoost cannot be installed and the fallback is not ready: fix before lock; never after.
- S4: peak RSS > 2.5 GiB: fewer threads; arms and seeds never change.

## §9. Deviations policy

- Any change after lock goes to `v7/DEVIATIONS.md` with time (IST), reason and the affected sections, before any affected result exists.
- After any cluster prediction exists, only bug fixes are allowed. Both the original and the fixed results are reported.
- No tuning on held-out clusters. No change of thresholds, margins, drugs, clusters, weights or metrics after seeing results.
- Unlisted variants are never treated as neutral. No feature family is dropped because it is lineage-associated.

## §10. What changed from r2 to r3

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

## §11. Open items before lock

1. Neon round 4 (blocking flaws only).
2. User OK to install XGBoost (software only) or use the LightGBM fallback.
3. User decision on annotating dev-856 with AMRFinderPlus (BV-BRC assemblies; t80u scope to confirm).
4. Check the documentation of the deposit's `fastbaps` column (UNVERIFIED). A descriptive cross-tab with Yu's 4 clades needs reading `clade_k` and the user's explicit OK; not planned.
5. Freeze the cluster list and script (sha256) at lock.
6. Optional, needs the user's OK: a second species (E. coli aminoglycosides, same deposit) to add clusters. Not part of this draft.
