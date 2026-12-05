# Study E2 development result

Development folds only. `sealed_files_opened` is false in `outputs/stage10/EMB.json`, `outputs/stage10/MXF.json`, and `outputs/stage10/LEV.json`. No sealed file was opened and no outer prediction was written. This is not a result on a sealed lineage. It is not a clinical claim. Association is not causation.

The comparison was fixed in `prereg/StudyE2_Plan.md` and `config/studye2.yaml` before any Study E2 fit. The ethambutol test on L2 and L4 is a selected comparison: the baseline and the candidate are chosen on those same scores. It is not a clean confirmation. L3 is labelled **already seen in Study E, not a clean confirmation**.

Every number below is copied from `outputs/stage10`. Intervals in the arm tables are seed bootstraps of the 20 per-seed means, seed 20261114, 2000 replicates. The primary interval is the wild-cluster interval, reported separately.

## Fixed choices

- Primary drug ethambutol. Moxifloxacin and levofloxacin use the same rules and are reported separately. A secondary-drug result is not an ethambutol success.
- ECOFF values stay the Stage 6 plate rule: ethambutol 4.0 mg/L, moxifloxacin 1.0 mg/L, levofloxacin 1.0 mg/L. They were not re-estimated.
- The cohort, the de-duplication, the k grid {10, 25, 50, 100}, and seeds 1–20 are the Study E rules. A draw is kept only with at least two ECOFF-resistant, two ECOFF-susceptible, and two MIC bins. No draw was skipped: 240 of 240 rows per drug have status `ok`. Every scored arm has `n_dropped_no_call` 0, so ranked probability score, ECOFF Brier, essential agreement, and the error rates use the same evaluation isolates.
- The plate designs share one log2 grid, the sorted union of the finite UKMYC5 and UKMYC6 wells. A UKMYC6 indicator is added after the source-only carrier filter. The likelihood is the interval-censored proportional-odds likelihood. A `<=` well remains an interval to negative infinity. Study E already did that, and it already froze the L2-SP thresholds.
- Reference A0 is the unadapted source ordinal model. It is not eligible to be the strongest baseline.
- Equal-information baselines, fit on the same k labels: A1 refits every threshold with slopes frozen; A2 fits an intercept and one calibration slope; A3 fits location, slope, and dispersion; pooled refits source plus k with source weight 1 and k weight omega; k-only fits an ordinal model on the k rows alone, starting at zero.
- Candidates: A4 is Study E ordinal L2-SP, thresholds frozen, one location shift, slope penalty `0.5 * lambda * ||beta - beta_source||^2`; PPO adds two non-parallel slope vectors at the cuts adjacent to the ECOFF, and the predicted CDF is made nondecreasing before scoring; ECOFF-weighted uses `(1 - rho) * interval NLL + rho * ECOFF log-loss`.
- Omega is one value per drug, from leave-one-source-lineage-out on L1, L2, and L4 only, one k=50 draw per held-out lineage, seed sequence `[20261115, 1, 50, lineage]`. Rho is on