1. What This Result Means (Plain Words)

For Claims A and B: Formally, neither claim was tested (G′=5 fell below the pre-registered floor of 6 before any model ran). You cannot report p-values, CIs, or pass/fail verdicts.

What the data actually show (do not sugarcoat it): Even if S2 had not triggered, the result splits sharply in half:

Ranking portability looks real: A single censored AFT model (M1) matched or beat per-breakpoint binary models (a1) on AUROC across the 5 primary clusters (+0.0127, SD 0.0285; genome-weighted +0.0148; no cluster worse than -0.0088). Held-out interval log-likelihood also beat the intercept-only null decisively across all 3 drugs (+0.281 to +0.560 nats/genome).

Raw probability portability failed: M1 lost to a1 on Brier in all 7 tobramycin-eligible clusters (-0.1021), lost on 4 of 5 vectors in Dev §7, and collapsed on Cluster 12 amikacin (0.272 vs. 0.168 for a1 and 0.187 for b). Neither isotonic calibration (-0.1708) nor linear AFT (-0.1363) rescued it.

For novelty: The clean positive story — "train one homoscedastic AFT model once and deploy calibrated probabilities at any future breakpoint without retraining" — is dead on this model class. Your real, defensible novelty has shifted to a discrimination–calibration decoupling finding: a single censored-MIC model preserves (or improves) ranking across unseen lineages and shifted breakpoints, yet fails on raw probability calibration under clonal prevalence shift and rigid homoscedastic tail assumptions, alongside the amikacin straddling-censoring and stale-label audit.

2. What to Do Next, in Order
(a) Steps Inside Locked PLAN v7.0 (Do First)

Freeze the v7.0 record verbatim: Lock the 14:06:58 IST eligibility artifact, the S2 stop, the descriptive primary and drug-level tables, and Deviations D1–D4 as the permanent record of PLAN v7.0. Report raw Brier alongside dBSS in the descriptive tables (never replacing dBSS) so the BS_ref leverage effect is transparent.

Run only the high-value, constraint-safe pre-specified secondaries (detailed in §3): reference (c), amikacin audit items 3–5, platform/ST tables, and committee (a).

Run a post-hoc diagnostic error decomposition (explicitly labeled exploratory, outside v7.0 claims): Apply the Murphy (1973, J. Appl. Meteorol. 12:595–600) Brier decomposition (reliability vs. resolution) and inspect predicted vs. empirical MIC CDFs on tobramycin (7/7 failure) and Cluster 12 amikacin (+0.0584 AUROC gain vs. +0.104 raw Brier loss). You need to separate location shift (prior shift / clonal shrinkage) from scale/shape failure (homoscedastic unimodal AFT trying to fit bimodal bacterial MICs) before deciding whether a v8.0 model is worth building.

(b) Steps Requiring a New Pre-Registration (PLAN v8.0)

Critical rule: You have now seen LOCO outcomes across all 9 fastbaps clusters on these 2,259 genomes. You cannot pre-register a new model on these same 2,259 genomes and claim an independent test — any new model run on this cohort is strictly exploratory development.

To pursue a genuine positive modeling result under a new pre-registration (PLAN v8.0):

Use the 2,259 Kp genomes strictly as the development/training benchmark to build a breakpoint-invariant model that actually fixes the diagnosed Brier failure — specifically, a discrete-dilution interval-censored cumulative-link or discrete-hazard model (modeling exact probability mass on the 2-fold MIC grid rather than forcing a single homoscedastic normal/logistic σ onto bimodal MIC distributions, plus explicit handling of interval likelihood).

Fix the BS_ref denominator flaw (see §5) and design the cluster eligibility structure so a single sparse drug does not collapse G′.

Request user approval to bring in genuinely unseen external validation data (e.g., newer NCBI/BV-BRC Kp genomes outside Yu et al. 2025, or an unseen external cohort with shifted breakpoints) and lock PLAN v8.0 before touching those external labels.

(c) Steps That Would Break §9 (Forbidden Inside PLAN v7.0)

Dropping amikacin t=16 from the primary set to raise G′ from 5 to 7.

Lowering the class floor from >=10 to >=5 (rescuing clusters 13, 14, and 7 to push G′ to 8).

Dropping Cluster 12 as an "outlier" to flip the 4-cluster dBSS means positive (+0.0257 vs. a1, +0.0229 vs. b).

Changing BS_ref inside v7.0 from training variance to held-out climatology Brier or raw Brier to shrink Cluster 12's -1.185 jump.

Splitting Claim A to report a formal NI test on dAUROC alone while discarding the Brier leg.

Running sign-flip randomisation or computing p-values/CIs on G′=5 as hypothesis tests.

Reading clade_k, T-prime, or sealed outer labels (violates your hard constraints as well as §9).

3. Triage of Unrun Pre-Specified Secondaries
Unrun Secondary | Verdict | Reason
Amikacin audit items 3–5 | RUN | Highest unique methodological value left in v7.0 (partial-identification bounds on the 32.6% straddled cohort). Not mere description.
Reference (c) (stale labels) | RUN | Essential baseline anchoring the breakpoint-drift problem. Without it, you cannot quantify the real-world cost of legacy labels.
Platform & ST tables | RUN | Documents informative censoring and clonal prevalence concentration (mechanistic context for Cluster 12 and S2).
Committee (a) | RUN (low effort) | Prevents reviewers asking whether single-model a1 underperformed your earlier committee; strictly descriptive.
Yu-clade partition | DO NOT RUN | Requires clade_k, which is explicitly off-limits under your hard constraints.
Sign-flip randomisation | DO NOT RUN | Violates S2 (no formal tests at G′=5) and is mathematically uninformative (2^-5=0.03125 cannot clear α=0.025).
M1-E | SKIP | Exploratory variant on a stopped primary run invites post-hoc optics when M1, M1-cal, and M1-lin all failed Brier.
SLV-12 partition | SKIP (default) | Adds only descriptive bulk and risks looking like partition-shopping after fastbaps hit G′=5. Only touch if strictly confined to a supplemental table explicitly labelled descriptive.

4. Is There an Honest Path to Novelty or a Positive Result?

For a positive "M1 passes NI / beats (b)" claim on this dataset: No. Be blunt with the PI/user: on these 2,259 genomes, M1 is not calibration-competitive with a1 or (b), and no honest statistical rule can turn that into a win.

For genuine novelty without new data (stays inside Neon/v7.0): Yes — as a negative/diagnostic methods paper. You have three concrete, honest contributions that neither Shuaibu 2026 nor Aselstyne 2026 provide:

Proof that stale-label benchmarks fail under current CLSI/EUCAST (c) and that straddling censoring requires partial-identification bounds on amikacin S<=4.

Empirical proof that a single censored AFT model transfers ranking across breakpoints and lineages (dAUROC +0.0127, held-out likelihood +0.28 to +0.56 nats/genome) yet fails probability calibration under clonal prevalence shift and bimodal MIC structure, and that post-hoc isotonic recalibration worsens calibration under shift (-0.1708).

A clean, transparent pre-registration case study showing why clonal prevalence concentration breaks complete-case cluster power (G′=5) and breaks training-variance BS_ref scaling.

Venue reality: Strong fit for Bioinformatics, Microbial Genomics, or PLOS Computational Biology; not a "method wins" Nature Communications pitch.

For a genuinely positive modeling result (stays inside Neon, requires user OK for external data): Yes — via PLAN v8.0. Use the v7.0 diagnostics to replace homoscedastic AFT with a discrete-dilution interval-censored hazard / cumulative-link model (which does not assume unimodal constant-σ tails), freeze it on the 2,259 Kp genomes, and pre-register a clean test on external unseen genomes.

5. Five Things You Are Misreading (or Under-Reading)

"Cluster 12 alone pulls both dBSS means negative" is arithmetically true for the 5-cluster mean, but scientifically misleading.

Excluding Cluster 12 does flip the 4-cluster averages positive (+0.0257 vs. a1; +0.0229 vs. b, with 4/5 clusters positive vs. b).

Why you cannot wave Cluster 12 away: (i) On tobramycin, M1 loses to a1 on 7 out of 7 clusters (-0.1021), and on Dev §7, M1 already lost on 4 of 5 vectors — calibration failure is systematic, not a one-cluster fluke. (ii) Cluster 12 has at least 459 genomes (~20% of the entire cohort) and contains the dominant amikacin-resistant clone (87% R vs. 9.8% in the rest of the cohort). Failing on the largest resistant lineage is the exact failure mode LOCO exists to catch.

You misattributed the 0.19–0.21 SD of dBSS solely to model variance — it is heavily amplified by a BS_ref denominator trap (and I share blame for recommending π̂_train(1−π̂_train) in Round 4).

On Cluster 12 amikacin t=16, the raw Brier difference is -0.104 (0.168 - 0.272) vs. a1 and -0.085 (0.187 - 0.272) vs. b. Dividing by training variance π̂_train(1−π̂_train)=0.088 multiplies that gap by 11.3$\times$ to -1.185 — and weighted by 1/3 across 3 drugs, that one vector alone contributes -0.395 of Cluster 12's -0.4246 vs. a1 (93%) and -0.322 of -0.3915 vs. b (82%).

In proper skill-score definitions (Murphy 1973; Gneiting & Raftery 2007, JASA 102:359–378), the held-out reference Brier of a constant training-prevalence forecast π̂_train=0.098 on an 87.1%-resistant cluster is 0.871(1−0.098)^2+0.129(0.098)^2=0.710 — 8$\times$ larger than 0.088. Under that reference, Cluster 12 amikacin dBSS would be -0.146, not -1.185.

Do not alter BS_ref inside v7.0 (§9), but do not mistake an 11.3x denominator artifact for a purely 10-fold worse model — report raw Brier beside dBSS, and fix BS_ref in any future v8.0.

You under-read the single most informative number in your output: Cluster 12's sign reversal (dAUROC +0.0584 vs. raw Brier -0.104).

M1 out-ranked a1 by nearly 6 AUROC points inside the hardest shifted cluster while getting crushed on Brier. That proves the genomic signal in M1 is intact (even superior to a1 under shift); the failure is strictly in the probability mapping (shrinkage / global σ / intercept under prior shift).

M1-cal isotonic failure (-0.1708) is expected, not mysterious.

Isotonic regression overfits skewed finite training calibration curves (Niculescu-Mizil & Caruana 2005, ICML 22:625–632) and cannot extrapolate calibrated probabilities when an unseen cluster shifts prevalence from 9.8% to 87%. That kills 1D post-hoc recalibration as an easy patch.

Do not over-interpret the +0.281 to +0.560 nats/genome log-likelihood gain against Shuaibu's ~0 nats without checking parity.

That is a genuine positive check against an intercept-only null on your cohort, but before citing it as a direct contrast to Shuaibu 2026, verify that both use the same feature family, censoring encoding, and null definition (LOSO vs. fastbaps LOCO).

VERDICT: NEXT

Close out PLAN v7.0 cleanly inside §9: Keep S2 intact (zero p-values, CIs, or altered rules), add raw Brier columns next to dBSS in the descriptive tables, and run only the four high-value unrun secondaries: amikacin audit items 3–5, reference (c), platform/ST tables, and committee (a). Do not run Yu-clade (clade_k off-limits), sign-flip, M1-E, or SLV-12.

Run a post-hoc Brier reliability/resolution diagnostic on tobramycin (all 7 clusters) and Cluster 12 amikacin to verify whether M1's calibration loss is driven by homoscedastic unimodal tail shape (global σ on bimodal MICs) versus location shrinkage under clonal prior shift.

Present the PI/user a clean two-option decision gate (no manufacturing positives):

Option A (No new data — write up now): Publish the honest methodological/diagnostic paper (Bioinformatics / Microbial Genomics) centered on (i) legacy-label failure + amikacin partial-identification bounds, and (ii) the discrimination–calibration decoupling of homoscedastic censored AFT under clonal shift.

Option B (Positive modeling aim — ask user OK for external data + lock PLAN v8.0): Use the diagnostic output to replace homoscedastic AFT with a discrete-dilution interval-censored cumulative-link / discrete-hazard model trained on the 2,259 Kp genomes, fix BS_ref (use held-out climatology Brier or raw Brier), and pre-register PLAN v8.0 on genuinely unseen external genomes before touching their labels.
