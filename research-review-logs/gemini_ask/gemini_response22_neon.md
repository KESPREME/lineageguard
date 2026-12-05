PLAN_v7.0 has five blocking flaws—most critically, an invalid N=16 power/inference model and a primary endpoint (R vs not-R) that erases your own novelty.

Blocking Flaws
1. Cell Dependence & Invalid N=16 Inference (Fatal Statistical Blocker)

4 clades × 4 drugs ≠ 16 independent units. Gentamicin, tobramycin, and amikacin are evaluated on the same genomes and share aminoglycoside-modifying enzymes / 16S rRNA methyltransferases; MDR plasmids co-carry β-lactamases (pip-tazo) with AMEs. In addition, leave-one-clade-out (LOCO) training folds overlap by 2/3 of clades, inducing cross-fold correlation (Bengio & Grandvalet 2004, JMLR 5:1089–1105).

True cluster count is G=4 clades (df=3), not N=16 (df=15). Your power calculation (0.82 at SD 0.03, 0.45 at SD 0.05) assumes 16 independent cells and is severely anticonservative. Aggregated to G=4 clades, even a one-sided paired t-test (t0.95,3=2.353; FDA-standard one-sided α=0.025 / two-sided 95% CI uses t0.975,3=3.182, per FDA 2016 Non-Inferiority Guidance) with SD=0.03 across clade means (SE=0.015) has power <0.35 at Δ=−0.02 (and <0.15 at α=0.025). A crossed mixed model (1|clade) + (1|drug) with 4 levels per factor will routinely hit singular variance boundaries.

Redundant IUT & ambiguous α. On standard two-fold dilution panels, CLSI M100-Ed33 amikacin R≥16 and EUCAST R>8 (≥16) are identical label vectors; EUCAST gentamicin/tobramycin (R>2≡≥4) and pip-tazo (R>8≡≥16) equal CLSI current non-susceptible (I/SDD+R). While an Intersection-Union Test preserves Type I error under dependence (Berger 1982, Technometrics 24:295–300), it tests heavily overlapping labels on the same 4 clades—and you do not state whether "lower 95% CL" is one-sided α=0.05 or two-sided 95% CI (α=0.025). [PMC - NIH]

2. Statistical Validity (Metric, Cutoff, Confounding, & Shuaibu Failure)

Balanced accuracy at fixed p≥0.5 is invalid for NI. Balanced accuracy is threshold-dependent and improper; its Bayes-optimal cutoff is class prevalence π, not 0.5 (Menon et al. 2013, ICML). When π≠0.5 and varies across clades (notably amikacin R), fixing p≥0.5 turns M1-a into a prevalence-calibration lottery and injects discontinuous threshold variance that inflates SD.

Architectural confounding (M1 vs a). M1 is a single boosted AFT, whereas (a) is a LightGBM+logit committee. Linear/logit models extrapolate differently than trees across unseen clades; if M1 misses NI, you cannot separate interval-AFT loss from committee ensembling.

H1 (M1-c >= +0.05) is a strawman; (b) is untested. Showing a current-breakpoint model beats a stale-label model at current breakpoints is partly circular and proves only label drift. Meanwhile, bound-substitution regression (b)—the direct "train once, score any breakpoint" rival—has no formal test.

Unaddressed Shuaibu ~0 nats red flag. Demoting log-likelihood to secondary does not fix M1 if the AFT location/scale (μ̂(x), σ̂) is miscalibrated under shift. Because M1 derives P(MIC≥b|x) = 1−F((log2 b−μ̂(x))/σ̂), a broken scale parameter directly corrupts probabilities away from the training median.

3. Margin Choice & Assay-Sensitivity Failure (Biocreep)

Unanchored Δ=−0.02 fails assay sensitivity. Non-inferiority requires proving the active comparator (a) substantially outperforms chance and anchoring Δ to a preserved fraction of (a)'s effect (FDA 2016 Guidance; Schumi & Wittes 2011, Trials 12:106). On pip-tazo (v6.0 zero-shot AUROC 0.548), M1 and (a) can both sit near 0.52 balanced accuracy and pass M1-a > -0.02 by failing equally. On gentamicin (AUROC 0.972), -0.02 balanced accuracy tolerates a ~40% relative jump in error rate.

Dual gate (lower 95% CL > -0.02 AND point >= -0.01) is incoherent. Whenever SE≥0.005 (guaranteed at your SDs), clearing -0.02 on the lower 95% CL forces the point estimate above -0.01; if SE<0.005, the point gate silently shrinks the margin without adjusting power.

4. Leakage, Dev-Test Mismatch, & Informative Censoring

Partition & reuse ambiguity. If the 4 LOCO clades include Dev-856 or overlap the clades already inspected in v5.1/v6.0, test-set independence is broken. Selecting only 2 controls (meropenem, cefoxitin) out of 5 unshifted Kp drugs—after cefoxitin was the lone v6.0 PASS—looks outcome-selected, and control CLSI values remain unverified (a hard pre-registration blocker).

Dev check does not calibrate the test. Running the dev stop rule on pan features + ST GroupKFold while running the real study on AMRFinderPlus + LOCO clade hold-out breaks both thresholds (M1-a >= -0.01, SD <= 0.04): ST GroupKFold leaks within-clade phylogeny (artificially shrinking SD), and pan features change the baseline accuracy floor.

Informative censoring violation (V=0.60 vs ST, V=0.56 vs platform). Standard interval-censored AFT assumes non-informative censoring (L,U) ⊥ Y | X. Strong ST/platform confounding means censoring mechanism shifts across clades, biasing AFT MLEs unless diagnosed or controlled.

5. Novelty Collapse Under R vs not-R

Your Dev-856 audit killed the data-retention rationale for R vs not-R: 98.8–100% of rows are decidable at every R threshold, so relabelled binary (a) loses virtually nothing.

Retraining a LightGBM+logit classifier on 2,259 genomes takes seconds. A paper arguing "one interval-AFT model is within 2% of retraining a 5-second binary classifier when no rows are dropped" will be desk-rejected at Nat Commun / Bioinformatics.

Your actual novelty lives at S vs not-S (Non-Susceptible: I/SDD + R vs S)—where amikacin S≤4 loses 32.6% of rows to straddling censoring, where Aselstyne's pipeline fails doubly (drops I, inflating binary scores by deleting borderline isolates, and uses outdated Kp aminoglycoside breakpoints), and where censored-MIC modeling + partial-identification bounds solve a real, unsolved problem.

VERDICT: REVISE

Change the primary endpoint to S vs not-S (Non-Susceptible vs Susceptible, with R vs not-R secondary) and switch the primary metric from fixed-0.5 balanced accuracy to a threshold-free proper/ranking pair: Brier Skill Score (or calibrated Brier score) + nAUPRC (or prevalence-matched balanced accuracy / Youden's J calibrated strictly inside training folds). That puts the 32.6% straddling amikacin cohort and Aselstyne's drop-I flaw at the center of the paper.

Fix the unit of inference and stop claiming N=16 power: Either increase independent phylogenetic clusters (e.g., ≥10–12 distinct clonal groups / ST-complex clusters via hierarchical core-genome clustering instead of 4 coarse clades) OR abandon formal pooled N=16 hypothesis testing and pre-register per-drug paired genome-level cluster-bootstrap / nested-CV CIs (Bates, Hastie & Tibshirani 2024, JASA) with an explicit assay-sensitivity gate (exclude any drug where active comparator (a) fails a pre-set floor, e.g., AUROC <0.70, from the NI claim—preventing pip-tazo biocreep). Specify one-sided α=0.025 (two-sided 95% CI) and drop the redundant point >= -0.01 rule.

Match model architectures and fix the hypothesis hierarchy: Pair an AFT committee (boosted AFT + regularized parametric linear AFT) against the binary committee (a), or compare single boosted models only. Demote M1-c (stale labels) to a descriptive audit; make M1 vs (b) (bound-substitution regression) a primary superiority test (proving interval censoring actually matters) alongside M1 vs (a) NI across CLSI current, EUCAST, and 3-class S/I(SDD)/R (RPS).

Diagnose Shuaibu's ~0 nats on Dev-856 before locking M1: Verify on Dev-856 whether survival:aft achieves positive log-likelihood gain vs null once aft_loss_distribution (normal/logistic/extreme) and aft_loss_distribution_scale are tuned strictly inside dev—and check calibration of P(MIC≥b|x) under platform/ST censoring confounding (V=0.56–0.60). If AFT scale calibration fails on dev, do not run test clades; pivot to a benchmark/audit paper on label staleness + partial-identification bounds.

Eliminate leakage and align the dev gate: Explicitly lock Dev-856 out of all test evaluation folds (or disclose v5.1/v6.0 exposure if clades overlap and treat those analyses as exploratory/post-hoc). Run the dev stopping check using the exact same feature set (AMRFinderPlus) and clade-level splitting as the main experiment. Verify CLSI/EUCAST breakpoints for all 5 unshifted Kp controls (not cherry-picked meropenem + cefoxitin) before freezing PLAN_v7.0.
