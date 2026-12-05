(a) Are the Close-Out Numbers Read Correctly?

Mostly yes—with four sharp corrections or caveats you need to note in the close-out record:

S2 and §9 compliance: Clean. Keeping sha256 unchanged, reporting G'=5 as NOT TESTED, and adding raw Brier beside dBSS without altering locked rules are all valid.

Sign-convention hazard: Item 1 defines positive as favouring M1 (a1 - M1), whereas Item 2 defines BS(M1) - BS(a1) where negative favours M1. Standardize one sign convention across every table before anyone else reads this.

Amikacin's BS_ref sign reversal is even sharper than stated: Across the 5 amikacin clusters, M1 actually beats a1 on raw Brier (+0.0067), while locked dBSS reports -0.1193. Because Cluster 12 alone contributes -0.104 raw (0.168 - 0.272), the other 4 amikacin clusters average +0.0344 raw Brier in M1's favour ((5 × 0.0067 + 0.104) / 4). The training-only BS_ref denominator (0.088) didn't merely inflate variance—it flipped the sign of the drug-level mean.

Reference (c) contradiction requires a provenance audit: Your conclusion ("stale recorded labels fail at current breakpoints is not supported here") is factually right for data/mendeley_kp/train_test_split_{drug}.tsv (94.6–99.6% agreement with current breakpoints, only 79.7–82.5% with old CLSI). Why did Dev-856 match OLD CLSI (96.7–99.3%) while mendeley_kp matches CURRENT breakpoints? Almost certainly Yu et al.'s Mendeley split already carries reinterpreted/post-2023 SIR labels, whereas Dev-856 held raw legacy BV-BRC SIRs. Verify that file provenance before citing (c). Notice also the mirror result: when (c) is scored off its training standard (old CLSI vectors), M1 beats (c) by +0.3400 dBSS—the exact same breakpoint-mismatch penalty, just tested current -> old instead of old -> current.

Committee (a) erases M1's AUROC edge: Against single-model a1, M1 led by +0.0127 AUROC; against committee (a) (-0.0019) and committee (c) (+0.0007), that edge disappears. Any future v8 comparator must match architectures (committee vs. committee, or single vs. single).

(b) Is Anything Here an Honest Positive Result?

For M1 as a deployable model: No. Be blunt with the user:

Claims A and B were not tested (G'=5 < 6).

Descriptively, M1 loses on primary raw Brier to all four comparators (a1: -0.0024; (b): -0.0042; (a): -0.0049; (c): -0.0094), loses on tobramycin in 7 of 7 clusters (-0.0216), loses on both resolving-platform amikacin clusters, and loses on Cluster 12 amikacin t=8 under every completion ([+0.062, +0.088]).

Two honest non-null findings do exist—neither is a "M1 wins" claim:

Methodological (publishable now): On amikacin S <= 4 (t=8), 52.0% (874/1,682) of held-out rows straddle. Pooled sharp Brier bounds span [-0.102, +0.122] (width 0.224, including zero) and sweep dAUROC spans [-0.027, +0.020], while restricting to resolving platforms collapses eligibility to 2 tiny clusters (35 and 47 rows). Complete-case benchmarking at current CLSI amikacin S <= 4 is provably unidentifiable on this cohort.

Proof-of-concept signal (justifies v8, not a claim): M1 tracks committee (a) on AUROC (-0.0019) from one fit, beats (c) by +0.3400 dBSS under breakpoint mismatch (old CLSI), beats a1 on 4 of 5 amikacin clusters in raw Brier, and beats a1 under every completion on Cluster 10 t=8 ([-0.052, -0.017]). That is strong enough to motivate fixing M1's calibration in v8, not strong enough to claim a win.

(c) Tobramycin Shape Story & Cluster-12 Shift Story: Supported or Over-Read?
Tobramycin: Half-supported, half over-read (you missed the bigger piece)

What IS strongly supported: Observed prevalence drops by only 0.017 from t=4 (0.665) to t=8 (0.648), matching the near-empty bin at MIC = 4 (26/1,621 = 1.6%). Yet M1's mean predicted probability drops 0.136 (0.728 at t=4 to 0.592 at t=8)—8× the true drop. That directly proves a homoscedastic single-scale AFT forces too much density into the 4 mg/L valley. Your wording discipline (avoiding "bimodal latent distribution" because of tail censoring) is right; call it low empirical interior mass at 4 mg/L.

What IS over-read if you stop there: Look at the oracle intercept-only shift on t=4: it moves M1 BS only from 0.158 to 0.151, fixing just 0.007 of the 0.031 gap (23%) against a1 (0.127), even though resolution is nearly identical (0.104 vs. 0.107). Moving a single cut-point cannot close the remaining 0.024 reliability gap. That residual gap comes from conditional probability shape—either (i) global-σ dispersion flattening M1's calibration slope toward 0.5, (ii) heteroscedasticity across genotypes, or (iii) non-proportional feature effects between t=4 and high-MIC dilutions. You must check M1's calibration slope and bin reliability curve on tobramycin t=4 before assuming free cut-points alone will fix it.

Cluster 12 (ST258) Amikacin: Supported for total error, over-read for the M1 vs a1 gap

What IS supported: Total calibration collapse is classic clonal prior shift (87.1% R held out, 373/402 = 92.8% in ST258, vs. 9.8% R in training). M1's oracle slope is 0.97 and an intercept-only shift drops M1 BS from 0.272 to 0.083, matching a1 (0.082) and nearly (b) (0.073).

What IS over-read: Prior shift affects a1, (b), and M1 identically (all trained on 9.8% R). It does not explain why M1's mean prediction (0.459) sits 0.151 below a1 (0.610) and 0.118 below (b) (0.577). That extra downward pull is M1-specific (likely left-censoring shrinkage from the 90%-S training pool or global-σ smearing near t=16). Also note that equal-width 10-bin Murphy decomposition (Murphy 1973, J. Appl. Meteorol. 12:595–600) can artificially depress M1's apparent RES (0.024 vs. 0.038) when predictions are compressed into middle bins, explaining why M1 had higher AUROC (+0.0584) yet lower binned RES.

(d) Critique of the v8 Design
Is a Discrete-Dilution Interval-Censored Cumulative-Link Model (CLM) Reasonable?

Yes as the primary candidate—with two architectural risks you must test exploratorily on the 2,259 genomes first:

Free ordered cut-points directly fix the 4 mg/L valley via exact discrete interval likelihood log[F(α_U_i − η(x_i)) − F(α_L_i − η(x_i))] (McCullagh 1980, J. R. Stat. Soc. B 42:109–142), and by decoupling cut-point spacing α_{k+1} − α_k from a rigid 1/σ, they remove AFT's forced σ inflation across wide MIC gaps.

Risk 1 — Proportional-odds rigidity: A single-index CLM (η(x) − α_k) still assumes identical feature weights and dispersion across all dilutions. If the residual 0.024 tobramycin t=4 gap is driven by heteroscedasticity or threshold-specific determinants (e.g., low-level vs. high-level AMEs), plain proportional-odds CLM will underperform a1 on tobramycin too. Compare plain CLM against a location-scale CLM (free α_k plus covariate-dependent scale σ(x)) or a monotone discrete-hazard / multi-cutpoint model during exploratory dev.

Risk 2 — Cut-point identifiability & external generalization: Unlike continuous AFT, a free cut-point α_k is unidentifiable if a dilution boundary has near-zero observed crossings in training, and cannot interpolate to a brand-new external dilution below the training LLOQ. You need either weak spacing regularization or a pre-specified rule restricting scored cut-points to dilutions supported in training.

Risk 3 — Cluster 12: Free cut-points are still learned at 9.8% training prevalence; they will not produce an oracle intercept shift on an 87%-R unseen clone. Check on the 2,259 exploratory cohort whether CLM eliminates the -0.151 gap relative to a1.

Proposed v8 Endpoint & Eligibility

Raw Brier difference + AUROC difference (margins in Brier units): Strong improvement. Raw Brier eliminates the BS_ref denominator trap (notice your v7 primary raw-Brier SD was 0.0254 vs. 0.2059 for dBSS—an 8× variance reduction). Keep one caveat: raw Brier scales with π(1−π), so anchor the Brier NI margin to preserve a clear fraction of comparator skill (e.g., 0.010–0.015 raw Brier, not 0.03).

Non-complete-case eligibility: Essential fix. Never let one sparse drug (amikacin 16, 5 clusters) cancel tests on drugs with 7–8 eligible clusters. Use per-drug cluster-level tests with Holm across the 3 drugs, or a pre-specified weighted hierarchical / drug-stratified primary score using all clusters eligible per drug.

Must Be Frozen in PLAN v8.0 Before Touching Any External Labels

External cohort query, date cutoff, and deduplication rule: Exact accession filter, zero overlap with the 2,259 Yu et al. genomes (BioSample/assembly IDs and core-genome/ST near-duplicate screening), and MIC/panel cleaning rules.

Locked model artifact (preferred) or locked training pipeline: If evaluating train on 2,259 -> zero-shot external cohort, freeze the exact trained v8 weights (sha256) before downloading/reading external labels. Match comparator architecture (v8 vs. matched (a1) AND matched committee (a)), plus fair (b) passing the zero-censoring synthetic unit test.

Frozen breakpoint table & censored-test handling: Exact CLSI/EUCAST cut-points, minimum training-crossing rule for free cut-points, primary evaluation on decidable rows plus sharp partial-identification bounds for any vector with >10% straddling.

Statistical protocol: Exact non-complete-case eligibility floor per drug (min pos/neg, min G per drug), exact Brier + AUROC NI margins, variance estimator (accounting for phylogenetic cluster correlation in external data), one-sided α = 0.025, and Holm/IUT rules.

Pre-external Go/No-Go gate on the 2,259 exploratory set: Do not ask for or spend external data unless v8 clears a hard internal bar first.

(e) Next Concrete Step (Aims at a Positive Result, Zero §9 Breach, Zero New Data Until User OK)

Execute a strictly exploratory v8 diagnostic & prototyping pass on the 2,259 genomes (with PLAN v7.0 permanently closed and archived):

Close two 15-minute v7 diagnostic holes first:

Audit why mendeley_kp SIRs match current CLSI (94.6–99.6%) while Dev-856 matched old CLSI (96.7–99.3%).

Compute M1's calibration slope and bin-by-bin reliability on tobramycin t=4 and t=8, and compare M1 vs. a1 predicted probability distributions on Cluster 12 amikacin. This tells you immediately whether plain proportional-odds CLM can close the 0.024 residual tobramycin gap and the -0.151 Cluster 12 gap.

Prototype v8 exploratorily on the 9-cluster LOCO (explicitly labeled v8 model development, zero formal p-values or claims):

Fit (i) boosted interval-censored proportional-odds CLM (v8-CLM) and (ii) location-scale / discrete-hazard variant (v8-LS or v8-DH) using the exact same AMRFinderPlus features and inner grouped CV, plus a committee version matching (a).

Apply a hard internal Go/No-Go bar before asking the user to approve external data:

Eliminate the 7/7 tobramycin deficit: exploratory mean raw Brier (a1 - M_v8) >= -0.003 on tobramycin (currently -0.0216).

Overall 3-drug exploratory mean raw Brier (a - M_v8) >= -0.002 and dAUROC >= -0.005 against committee (a), while beating (b) on raw Brier and maintaining positive held-out interval log-likelihood.

Branch cleanly at the gate:

If v8 passes the internal Go bar: Present the exploratory evidence to the user, request OK to download an unseen external K. pneumoniae cohort, lock PLAN v8.0 + frozen model hashes before reading external labels, and run the positive validation study.

If v8 fails the internal Go bar: Tell the user bluntly that single-model continuous/ordinal MIC portability does not match per-breakpoint binary calibration on AMRFinderPlus features alone, do not pull external data to hunt for a win, and write up the v7 methodological paper (52% amikacin straddling partial-identification bounds + calibration failure under clonal shift).

VERDICT: NEXT — Close v7.0 permanently, run the two calibration/provenance checks, and execute an exploratory v8 CLM vs. location-scale prototype on the 2,259 genomes with a hard Go/No-Go gate before requesting user OK for external validation data.

Archive PLAN v7.0 unchanged (fix the sign-convention mismatch across Tables 1 and 2, and verify mendeley_kp vs. Dev-856 SIR provenance before referencing (c)).

Diagnose the residual 0.024 tobramycin t=4 gap (calibration slope + bin curve) and the -0.151 Cluster 12 probability gap so v8 targets the actual failure mechanism rather than only cut-point spacing.

Prototype v8-CLM (proportional-odds) vs. v8-LS / discrete-hazard exploratorily on the 2,259 genomes (matched against committee (a), a1, and fair (b) on raw Brier and AUROC; zero formal claims).

Enforce a hard internal Go/No-Go bar (wipe out the 7/7 tobramycin Brier deficit and match committee (a) within -0.002 raw Brier) before asking the user for external data and locking PLAN v8.0 ahead of external labels.
