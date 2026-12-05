# NEON23_CROSSCHECK: independent statistical cross-check of Neon (High) round 3 on PLAN_v7.0 DRAFT r2

Prepared 3 Dec 2026 (IST) by Grok Bot (research assistant). No AI is an author. Nobody was contacted. No model was fitted, nothing was installed, no outside data was downloaded, no account was used. Positive results cannot be promised, and nothing below promises one.

Inputs: `gemini_ask/gemini_response23_neon.md` (Neon round 3, VERDICT: REVISE; layout rebuilt from the page, a few math fragments may be off), `v7/PLAN_v7.0_DRAFT_r2.md`, `v7/NEON22_CROSSCHECK.md`, `v7/clusters_labelfree.json`, `v7/desc_stats_v7r2_dev856.json`, `NEON21_CROSSCHECK.md`.

## 0. Data-access statement (honest)

- Label-free counts: read only `genome_id`, `ST`, `fastbaps` and the 7 MLST allele columns for the 2,259 Kp genomes that have AMRFinderPlus files (same columns as `clusters_labelfree.py`). No AST column, no split column, no `clade_k`, no T' label, no sealed outer label was read or joined.
- Assembly and VCF check: file names only (count of `kp_*.fna`, sample names in the VCF header). No sequence was read.
- v6 report: only the per-pair aggregate medians (`med_zs_auroc`, `med_zs_nauprc`) of the closed `v6/screen_v60.json` for tobramycin, pip-tazo, amikacin, gentamicin. No rows. These labels were already seen by the v5.1 and v6.0 screens (r2 section 0). Not used to tune anything; used only to state what is already known.
- Dev-856: read from the existing JSON only.
- Power arithmetic: scipy 1.18.1 in `lgal/.venv` (noncentral t). Not a model fit.

## 1. Neon's four flaws

| # | Neon's flaw | Our verdict | One-line reason |
|---|---|---|---|
| F1 | AUROC primary is "vacuous" for breakpoint portability | **PARTLY** | The math is right (AUROC of M1 and of (b) is breakpoint-free). "Vacuous" and "fatal" are overstated: AUROC still tests whether one ranker can match per-breakpoint rankers. What it cannot test is the cut-off location. Fix: add Brier as co-primary. |
| F2 | C1 scored on a biased decidable subset; group collapse; ambiguous gate | **AGREE on the bias (sharper than Neon said), PARTLY on the rest** | Decidability depends on panel and on the outcome. Brier on decidable rows is biased against M1 by construction. The collapse and gate points are real for r2 but moot after the changes below. C1 is demoted to an audit. |
| F3 | 420 genomes unaccounted; df collapse; unweighted estimator | **PARTLY** | The 420 are stated as training-only, never scored. But the coverage cut is real (359 of the 420 sit in one diverse fastbaps cluster). Class-count dropout is real for AUROC and absent for Brier. A 100%-coverage label-free partition already exists on the box. |
| F4 | multiplicity unspecified; margin; post-selection gate; dedup; fixed sequence | **Mixed: DISAGREE on multiplicity, AGREE on dedup, a priori freeze, fixed sequence; PARTLY on margin and post-selection** | r2 section 3 already defines one number per group. See section 7. |

## 2. Neon's four fixes

| Fix | Our verdict |
|---|---|
| 1. Co-primary Brier + AUROC with raw M1 probabilities | **AGREE.** It is the only way to test the cut-off part of the claim. Risk: Brier is where M1 is most likely to lose (section 3.5). |
| 2. Exact familywise rule, freeze drugs a priori, proportional margin | **PARTLY.** Familywise rule: already one pooled number per group; r3 makes it explicit and adds Holm across two claims. Freeze drugs: agree (with an honest disclosure that the freeze is outcome-informed). Margin: AUROC margin 0.02 and Brier-skill margin 0.03 (both judgements). |
| 3. Balanced core-genome / Mash clusters, weighted estimator, Brier over all clusters | **PARTLY.** Use the deposit's fastbaps clusters (9, all 2,259 genomes). "Balanced" is not wanted (it would cut clonal lineages). Mash is not installed; not needed. Brier over all clusters: agree. Weighted: sensitivity only (section 5). |
| 4. Repair C1 or demote; M1 vs (b) as superiority; worst-case bounds | **AGREE to demote C1 to an audit and to make M1 vs (b) Brier a primary claim. DISAGREE that M1 must win on worst-case bounds** (near impossible; section 4). |

## 3. Item 1: the AFT monotonicity claim, with math

**Setup.** Latent log2 MIC Y = T(x) + sigma*Z, Z with CDF F (normal, logistic or extreme value; strictly increasing), global scale sigma > 0. Grid convention: reported k means Y in (k-1, k]. Then reported MIC >= r means k >= log2 r, which is Y > log2 r - 1. So

p(r | x) = P(Y > log2 r - 1 | x) = 1 - F((log2 r - 1 - T(x)) / sigma).

**3.1 Is Neon's claim correct? Yes.** For fixed r and sigma > 0, p(r | x) is a strictly increasing function of T(x). AUROC depends only on the ranking of scores, so AUROC(p(r | .), y_r) = AUROC(T, y_r) for every r. Neon wrote ln b without the grid offset; the offset (-1 in log2 units) is a constant, so the conclusion does not change. The statement "a model shifted by +10 dilutions has the same AUROC" is also true.

**3.2 Does it make AUROC unable to test portability? Partly.**
- What AUROC at breakpoint r tests for M1: how well the single ranker T(x), learned from all MIC intervals, separates the classes at r.
- What it cannot test: whether the cut-off location (T, sigma) is right at r. That is the "no retraining at a new breakpoint" part.
- But M1 versus (a1) is still a contrast of different rankers: (a1) is retrained per vector, so its ranking can differ for each breakpoint (for example a feature that matters at 4 mg/L but not at 8). So the AUROC NI test asks "can one ranker serve all breakpoints as well as breakpoint-specific rankers". That is a real claim: **ranking portability**. Neon's "vacuous" is overstated; "cannot support the cut-off portability claim" is correct.

**3.3 Does it apply to (b), bound substitution?** Yes. (b) gives P(R) = 1 - Phi((c - mu_hat(x))/s) with a global residual SD s, so it is also a strictly monotone function of mu_hat(x), for every breakpoint. AUROC(M1 vs b) compares the two location functions T and mu_hat only. Bound substitution mostly distorts location and scale near the censored tails, which shows up in probabilities. So M1 vs (b) on AUROC is a weak contrast (Neon is right), and Brier is the better metric.

**3.4 Do ridge AFT and the ensemble M1-E change it?**
- M1-lin (ridge AFT, global scale): same property.
- **M1-E (mean of the two probabilities) breaks it.** With T1, sigma1 and T2, sigma2 the mean is 0.5*(F((T1-c)/sigma1) + F((T2-c)/sigma2)), which is not a function of one score. Its ranking depends on c, so its AUROC can differ across breakpoints.
- **Seed averaging breaks it a little.** r2 averaged "scores" over 5 seeds. If the probabilities are averaged, the ranking varies slightly by breakpoint. r3 fixes this: average T over seeds, then convert to p with the common sigma (sigma is chosen once per training set).
- **Saturation.** Float32 probabilities can tie at 0 or 1. r3 computes AUROC on T, not on p.
- A heteroscedastic AFT (sigma depending on x) would also break exact monotonicity. Not planned.

**3.5 Consequence for the design.** Brier uses p(r | x) and so tests T and sigma at each breakpoint. Honest expectation: a1 directly minimises a loss at each cut-off, while M1's probabilities rest on a parametric tail with one global sigma. MIC distributions are often bimodal (susceptible and resistance-mechanism modes), which a single normal or logistic scale fits poorly. So **the Brier NI test is the one most likely to fail.** That is information, not a flaw in the design. r3 adds a secondary M1-cal (training-side monotone recalibration per vector, clearly not "zero retraining") so the paper can still say something useful if raw M1 fails.

## 4. Item 2: C1 evaluation-subset bias, and partial-identification bounds

**Is the bias real? Yes, and the mechanism is sharper than Neon's.**
- Dev-856 amikacin (CLSI cur): 585 rows; S 126, not-S 268, undecidable 191. Left-censored bounds: "<= 8 mg/L" on 184 rows (of 298 left-censored), "<= 16" on 7. Platform: BD Phoenix 329, Vitek 2 54, unknown 202. V (platform x straddle) = 0.563; V (ST group x straddle) = 0.596 (`desc_stats_v7r2_dev856.json`).
- On a panel whose lowest dilution is 8, a susceptible isolate is reported "<= 8" (undecidable), while a resistant isolate (>= 16) is decidable. So on such panels **only resistant rows are decidable**. Decidable S rows come only from low-LLOQ panels. (Inference from the bound counts; no row-level cross-tab of bound by class was read, so the per-platform split is UNVERIFIED.)
- So the decidable subset D is selected on the outcome and on panel. Platform is never a feature, but lineage correlates with panel, so a model trained on D (a1) learns the D-specific mix. M1 trains on all rows and meets covariate shift when scored on D.
- **Brier on D is biased against M1 by construction**: the not-S prevalence in D is higher than in the population that M1's probabilities describe, so M1 is mis-calibrated on D while (a1) is calibrated on D. AUROC is prevalence-free but is still affected by the class-conditional panel shortcut.
- **Direction.** The bias is against M1, so a C1 superiority pass would be conservative. The danger is the reverse: a C1 null cannot be read as "M1 does not help". Whatever C1 shows is a statement about isolates with decidable labels only.

**Partial-identification bounds.**
- Feasible, and they need no label for the straddling rows. For a straddling held-out row i with scores p1 (M1) and p2 (comparator), the Brier difference d_i(y) = (p1 - y)^2 - (p2 - y)^2 takes d_i(0) = p1^2 - p2^2 and d_i(1) = (p2 - p1)(2 - p1 - p2); d_i(0) - d_i(1) = 2(p1 - p2). With free completions, the sharp bounds on the summed difference are the sums of the row-wise min and max. The width is 2 * sum |p1 - p2| over straddling rows.
- Consequence: if 33% of rows straddle and the arms differ by 0.1 on average there, the width on the mean Brier difference is about 0.066, usually larger than the effect. **Requiring M1 to win on worst-case bounds is near impossible** (the worst case sets every row where M1 is more extreme to the wrong class). Bounds are the right tool for an audit ("how much does the conclusion depend on the unscored rows"), not for a pass rule. Neon's option (a) as a pass criterion: DISAGREE.
- AUROC bounds over completions are not closed-form; the r2 "sweep bounds" stay approximate and secondary.
- A tighter bound needs an assumption (for example, not-S share among straddling rows within a lineage x platform stratum equals the share among decidable rows). That is a sensitivity analysis, not identification.
- Stratified alternative (Neon's option (a), second half): score only rows from platforms whose training-pool rows are >= 90% decidable. This is defined by covariates, not outcome. Limit: 35% of dev rows have an unknown platform, so the stratum may be small. Kept as an audit with eligibility by rule.

**Other C1 points.**
- Gate ambiguity: r2 says "straddling share in the training pool". That is global, read at run time from MIC strings, not per fold. Neon is right that it reads label structure; anchoring on panel metadata is not possible for the 35% unknown-platform rows. r3 removes the gate: the audit always runs and no claim hangs on it.
- Group collapse: with SLV groups of 20 to 40 genomes, an S >= 10 rule would drop many groups. Moot in r3 (fastbaps clusters have >= 69 genomes; Brier needs no class count).

## 5. Item 3: the 420 genomes, clusters, weights

**Confirmed from the plan.** r2 section 3: "Genomes in smaller groups, and the 46 genomes with unassigned ST, are always training-only." `clusters_labelfree.json`: 2,259 genomes, 12 SLV groups with >= 20 genomes, 1,839 genomes (156 SLV groups in total, 46 unassigned ST). 2,259 - 1,839 = 420 genomes, always in the training pool of every fold, **never scored out-of-group**. So Neon's second alternative ("retained in every training fold") is what r2 does. Training-only genomes are not leakage into any test group. But the estimand is then "large clonal groups only".

**Where the 420 are (label-free, this session).** In the deposit's fastbaps clusters: cluster 15: 359; cluster 14: 34; cluster 8: 15; clusters 12 and 10: 4 each; cluster 11: 3; cluster 13: 1. So **85% (359 of 420) sit in the diverse fastbaps cluster 15** (425 genomes, 181 distinct STs). Neon's "discarding rare/diverse lineages" is true in effect.

**A 100%-coverage partition already exists.** The deposit's `fastbaps` column: 9 clusters covering all 2,259 genomes, sizes 610, 576, 425, 217, 112, 96, 77, 77, 69. Label-free. 14 of the 15 STs with >= 20 genomes fall wholly inside one fastbaps cluster, and the largest SLV groups line up with the largest fastbaps clusters. Caveats: (i) how the deposit built the column (method, level) is UNVERIFIED (no README on the box; the existing notes only say "fastbaps cluster in the deposit"); (ii) the link to Yu's 4 clades is UNVERIFIED (checking needs `clade_k`, which we do not read); (iii) cluster 15 is a heterogeneous "everything else" unit.

**Feasibility of Neon's "balanced core-genome or Mash clusters".**
- Assemblies: 2,259 of 2,259 Kp assemblies are on the box (`pilot_v51/assemblies/fna/kp_*.fna`; the folder has 3,876 files, 17 GB, including 1,617 S. aureus). Nothing needs to be downloaded.
- The deposit's core-SNP VCF (`Klebsiella_pneumoniae.vcf.gz`, 3,205 samples) contains all 2,259 genome ids, so a core-genome distance clustering is possible with no assembly.
- Mash, skani and fastANI were not found on the box. Installing is not done.
- **"Balanced" is not wanted.** Kp is dominated by a few clonal lineages (the three biggest fastbaps clusters hold 71% of genomes). Forcing balance would cut a lineage into several test units and put its siblings in training, which weakens the hold-out. Unequal sizes are the population, not a defect.

**Weights and effective number of clusters (arithmetic, 3 Dec).**
- fastbaps-9 with genome-count weights: effective number of clusters = (sum n)^2 / sum n^2 = 5.26. SLV-12: 4.46.
- Hanley-McNeil single-arm AUROC SE: 10 per class: 0.04 (AUROC .97), 0.09 (.85), 0.12 (.70). 20 per class: 0.03, 0.06, 0.08. 200 per class: 0.009, 0.019, 0.026. So Neon's "0.07 to 0.10 vs 0.01" holds roughly for a 20-genome group; for a 69-genome group the SE is about 0.05 to 0.08.
- A paired difference between two highly correlated arms has a smaller SE than a single arm. If the correlation were 0.9 the factor is sqrt(2 * 0.1) = 0.45. This is an assumption, UNVERIFIED.
- r3 primary = equal-weight cluster mean (the estimand "a typical lineage cluster"); with all clusters >= 69 genomes the 20-genome noise problem is mostly gone. Genome-weighted, delete-one-cluster jackknife and cluster bootstrap are sensitivity analyses, reported always. With about 9 clusters, intervals may under-cover; stated in every report.
- Brier needs only decidable rows, not both classes, so every cluster counts for Brier. AUROC keeps a >= 10 per class rule (eligible clusters reported).

## 6. Item 4: assay-sensitivity gate, post-selection, pip-tazo

- **Post-selection bias.** Conditioning on high AUROC(a1) on the test fold and then estimating AUROC(M1) - AUROC(a1) on the same fold gives the difference a negative bias: Cov(error of the difference, error of a1) = Cov(e_M1, e_a1) - Var(e_a1), which is zero only if the two errors are perfectly correlated. Real in principle. Likely small here: arms share rows and features, the gate uses the drug-level pooled AUROC (smaller error), and drugs far from 0.70 are not affected. It matters only for a drug near the threshold. Either way a gate that reads test results is a researcher degree of freedom and is removed.
- **Is excluding pip-tazo a priori outcome-informed? Yes.** The v6.0 screen (closed report) gave zero-shot AUROC 0.548 and nAUPRC 0.068 for Kp pip-tazo on these same genomes' labels. Any freeze based on that is informed by outcomes on the evaluation genomes. Honest handling: disclose it. The direction is conservative: a drug where both arms are near chance would pass NI trivially, so excluding it lowers the chance of a spurious positive. Pip-tazo is still run and reported descriptively.
- Known v6 aggregate AUROCs (committee, recorded labels, clade hold-out; a different setup from v7): gentamicin 0.972, tobramycin 0.917, amikacin 0.847, pip-tazo 0.548. Two of the three retained drugs sit near the ceiling.
- Brier: a gate is also needed for the Brier NI (two near-null predictors pass trivially). r3 uses the same a priori drug freeze plus a descriptive test-side flag ("NI uninformative: pooled AUROC(a1) < 0.60 or BSS(a1) <= 0"), which never changes the result.

## 7. Item 5: multiplicity

r2 section 3: "For C2, per group: average ΔAUROC over the drug's eligible vectors, then over drugs with an eligible vector (each drug weight 1). One number per group." r2 section 5 tests "the group-level mean ΔAUROC". That is one test, one alpha, no per-vector claim. It is the same as Neon's first option. **DISAGREE that it was unspecified**, but r2 section 5 text mentioned "the 6 R vectors", which can be misread. r3 states it in section 5 and adds:
- Two primary claims (portability; M1 vs (b)) with Holm at familywise one-sided 0.025.
- A caveat: a pooled mean can hide one drug failing while others compensate. Claim wording is "on average over these drugs". Per-drug intervals are descriptive.

## 8. Item 6: margin 0.03 AUROC and gentamicin

Neon's arithmetic is right: at AUROC 0.97 a drop of 0.03 doubles 1 - AUROC (0.03 to 0.06). The margin applies to the pooled mean across drugs, not per drug, so one drug cannot "double its error" unseen; but a ceiling effect is real, and two of three retained drugs are near it. r3: AUROC margin 0.02 (inside Neon's 0.015 to 0.02 range) and Brier-skill margin 0.03. Both are judgements with no clinical derivation, stated as such, with sensitivity at 0.015 and 0.03 (AUROC) and 0.02 and 0.05 (BSS). Relative-error (ratio) margins are reported descriptively, not used as the test, because 1 - AUROC is unstable in near-perfect clusters.

Power (noncentral t, alpha one-sided; effect in AUROC units; true difference 0 or -0.01):

| G | margin | alpha | SD 0.02 | SD 0.03 | SD 0.05 |
|---|---|---|---|---|---|
| 9 | 0.02 | .025 | .75 / .26 | .42 / .14 | .18 / .08 |
| 9 | 0.02 | .0125 | .61 | .29 | .11 |
| 9 | 0.03 | .025 | .97 / .75 | .75 / .42 | .35 / .18 |
| 12 | 0.02 | .025 | .88 / .35 | .56 / .18 | .24 / .09 |
| 6 | 0.02 | .025 | .51 / .17 | .26 / .10 | .12 / .06 |

(Pairs show true difference 0 / -0.01. SD = between-cluster SD of the pooled difference, **unknown**.) In SD units, with k = (margin + true difference) / SD: power at G = 9 is 0.26, 0.51, 0.75, 0.97 for k = 0.5, 0.75, 1.0, 1.5; at G = 12 it is 0.35, 0.66, 0.88, 1.00. Neon's G = 6, margin 0.03, SD 0.03 figure (about 0.49) matches ours (0.51).

## 9. Item 7: dedup of tobramycin vectors

**AGREE.** r2 merged the tobramycin >= 4 and >= 8 vectors because dev-856 had 2 rows differing (418 vs 420), which uses empirical counts to decide the design. r3 defines vectors by exact threshold identity (a vector per distinct threshold, regardless of counts). Duplicates cause no double counting because r3 averages over vectors inside a drug first, then over drugs (each drug weight 1).

## 10. Item 8: Shuaibu 2026 and Brier

Source: `NEON21_CROSSCHECK.md` section 1.1 (deposit README only; the manuscript was **not found, UNVERIFIED**; not re-checked this session). LOSO interval-model scores for our drugs (nats vs null, linear / boosted): amikacin 0.005 / -0.028; gentamicin 0.068 / 0.013; pip-tazo -0.106 / 0.081; tobramycin -0.007 / 0.042. **Still relevant, more for Brier than for AUROC**: probability-scale metrics absorb the intercept shift between held-out groups, and near-zero nats means the model's probabilities were barely better than the prior under study shift. Two consequences: (i) Brier skill may be near zero for both arms, so NI could pass because both are near null (hence the a priori freeze and the descriptive flag); (ii) the dev check (r2 section 7) stays as a gate on M1's likelihood and calibration, with no accuracy threshold. Clusters and studies are confounded in this deposit, so a cluster hold-out inherits part of that shift. Shuaibu's setting differs (BV-BRC, gene presence/absence, 41 drugs), so the numbers are a warning, not a forecast.

## 11. Recommended r3 design (details in `PLAN_v7.0_DRAFT_r3.md`)

1. **Unit:** the 9 deposit fastbaps clusters; all 2,259 genomes scored once, out-of-cluster; SLV-12 as sensitivity.
2. **Co-primary metrics for portability (claim A, intersection-union):** AUROC NI (margin 0.02, on T) and Brier-skill NI (margin 0.03, raw M1 probabilities, no test-side or per-vector recalibration). Pooled per cluster (vectors within drug, then drugs), t-interval, df = clusters - 1.
3. **Claim B (censoring):** M1 vs (b) bound substitution, Brier-skill superiority, same unit. Holm across A and B at familywise 0.025.
4. **C1 demoted to a pre-registered audit** (amikacin not-S >= 8): decidability map, sharp Brier bounds, covariate-defined resolving stratum; no superiority claim.
5. **Drugs frozen a priori:** gentamicin, tobramycin, amikacin (pip-tazo and controls descriptive); outcome-informed freeze disclosed.
6. **Vectors by threshold identity.** Seed averaging on T. AUROC on T.
7. **Sensitivity always reported:** genome-weighted, jackknife, bootstrap, SLV-12, margins.

**Chance of a positive result (honest).** Claim A needs both parts to pass; the Brier part is the likeliest to fail. Claim B has a mechanism (bound substitution biases location near the tails) but no evidence from this deposit. With about 9 clusters and unknown SD, power is 0.2 to 0.75 for the AUROC part under a true difference of 0. A null is a real possibility, and nothing here promises a positive result. Fallbacks, both pre-registered: "ranking portability only" (reported as secondary, not familywise-controlled) and the audit paper (label staleness, censoring structure, bounds).

## 12. Open items (nothing done)

1. Neon round 4 (blocking flaws only).
2. User OK: install XGBoost or use the LightGBM fallback.
3. User decision on dev-856 AMRFinderPlus annotation.
4. Documentation of the deposit's `fastbaps` column (UNVERIFIED); optional descriptive cross-tab with Yu's clades, which needs reading `clade_k` and the user's explicit OK.
5. Lock only after Neon's reply and the user's approval. Nothing is locked.
