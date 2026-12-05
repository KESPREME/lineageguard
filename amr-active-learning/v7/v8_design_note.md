# LineageGuard-BP v8: design note (NOT a plan, NOT locked, NOT run)

Written 3 Dec 2026 (IST) by Grok Bot (research assistant) after the v7 close-out (`v7/loco/next_steps/NEXT_STEPS_REPORT.md`). User t101u asked to aim for a positive result. This note only describes a design that could be pre-registered later. No v8 model has been fitted, on real or synthetic data. No external data has been searched for or downloaded.

## 1. Where v7 stands (unchanged by this note)

- **v7 claims A and B remain NOT TESTED.** G' = 5 < 6 (plan §3, S2). No p-value, CI or Holm step exists for either claim, and none will be computed. Locked plan sha256 `dadd26ef…13be` is unchanged.
- Everything run on the 2,259 Kp genomes after the LOCO run (raw Brier, audit bounds, committee (a), reference (c), platform/ST tables, the Murphy diagnostic) is descriptive or exploratory development. None of it can be re-labelled as a test.
- Any new model fitted on these 2,259 genomes, including a v8 model, is **exploratory development, not an independent test**. The LOCO labels of all 9 clusters have been seen. Tuning a new model on held-out clusters and then calling those LOCO numbers confirmatory is ruled out.

## 2. What the v7 diagnostics suggest a v8 model must fix (exploratory evidence)

- **Tobramycin (shape/scale):** M1's Brier loss is reliability, not resolution (pooled t = 4: REL 0.040 vs a1 0.011, RES 0.104 vs 0.107). Calibration-in-the-large flips sign between t = 4 (+0.063) and t = 8 (−0.056) while observed prevalence barely changes (0.665 vs 0.648), so one location plus one global sigma (normal 2.0, the grid edge, in 5 of 9 folds) cannot put almost no mass at 4 mg/L. Reported values: only 26 of 1,621 rows are exactly 4 mg/L; most rows are ≤ 2 or ≥ 8, but much of that mass is censored at panel limits, so a bimodal latent distribution is suggested, not shown.
- **Cluster 12 amikacin (location/prevalence shift):** M1 mean p 0.459 vs observed 0.871; its oracle recalibration slope is 0.97 (scale fine), and an oracle intercept shift alone would bring Brier to about 0.08 for all three arms. All arms under-predict; M1 most. A better link shape will not by itself fix a clone-level prevalence shift.

## 3. Proposed v8 model (design only)

**M2: discrete-dilution interval-censored cumulative-link model.** Latent MIC on the two-fold grid k = …, −1, 0, 1, …; P(Y ≤ k | x) = F(θ_k − η(x)) with **free ordered cut-points θ_k per drug** (no global sigma, so the predicted CDF can be flat between 4 and 8 mg/L), F logistic (or probit; fixed before external labels are seen). η(x) = boosted trees (LightGBM custom objective, same interval-likelihood machinery as `v7/aft_lgb/aft_obj.py`) or a ridge-linear predictor. Interval likelihood for a reported interval (lo, hi]: F(θ_hi − η) − F(θ_lo − η), with ±∞ for censored ends. Breakpoint read-out without retraining: P(MIC ≥ r | x) = 1 − F(θ_{log2 r − 1} − η(x)). Variant to pre-specify as secondary: **discrete-hazard** parameterisation h_k(x) = P(Y = k | Y ≥ k, x), with the same interval likelihood. A scale term (location-scale cumulative link, log-scale γ(x)) is an optional secondary for the cluster-12-type problem; it is not expected to fix a pure prevalence shift.

## 4. What would be frozen before any external label is seen

1. Model class (M2), link F, cut-point grid per drug (from the 2,259's reported grid; label-free), η learner, hyperparameter grid, inner-CV rule (fastbaps clusters of the 2,259 only), seeds.
2. **One final fitted artifact per drug**, trained on all 2,259 genomes, with its sha256. Comparators frozen the same way: a1 per vector, (b) bound substitution, committee (a), and v7's M1, each refit once on the 2,259 with v7's settings.
3. Features: the AMRFinderPlus unit vocabulary (same AMRFinderPlus version and database, or a pre-declared re-annotation rule).
4. Vectors: gentamicin 4, 8; tobramycin 4, 8; amikacin 16 (current CLSI/EUCAST), same reading as v7 §2.
5. **Endpoints (fixing v7's BS_ref leverage):** primary = raw Brier difference (comparator minus M2) and AUROC difference, with margins stated in Brier units. If a skill score is kept, its reference must be fixed in the plan, for example the held-out climatology Brier, never π̂_train(1 − π̂_train) alone. Calibration-in-the-large and slope reported.
6. **Unit and eligibility:** an external unit structure (e.g. study/source or lineage cluster of the external genomes, label-free) and an eligibility rule that cannot be collapsed by one sparse drug (per-drug or per-vector analysis sets fixed in advance, not complete-case across all 5 vectors).
7. Power: from the v7 descriptive SDs (cluster-level raw Brier SD about 0.02 to 0.03; dBSS SD about 0.2), stated as assumptions.
8. External data inclusion rules (Kp; genomes not in the Yu et al. deposit and not near-duplicates of the 2,259 by accession and a pre-declared genomic distance; non-disk MIC in mg/L; platform recorded) and a sealed-label procedure. **Collecting these data needs the user's explicit OK first.**

## 5. What is allowed before then

- Exploratory development of M2 on the 2,259 (labelled as such), for example LOCO with inner-only tuning, so long as its numbers are never reported as a test.
- A tiny synthetic check of the M2 likelihood (gradient vs finite difference, recovery of known cut-points). Not run in this pass.

## 6. What this note does not do

- It does not lock v8, fit M2, download or search for external genomes, or change any v7 file other than adding this note.
- It does not promise a positive result. On v7's evidence, a shape fix may help tobramycin; a clone-level prevalence shift like cluster 12 may still defeat any model trained on these data.
