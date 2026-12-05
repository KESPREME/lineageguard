# Study E development result

Development folds only. `sealed_files_opened` is false in `outputs/stage9/EMB.json`, `outputs/stage9/MXF.json`, and `outputs/stage9/LEV.json`. No sealed file was opened and no outer prediction was written. This is not a result on a sealed lineage. It is not a clinical claim. Association is not causation.

The success test was fixed in `prereg/StudyE_Plan.md` and `config/studye.yaml` before any Study E fit. It applies to ethambutol only.

## Fixed choices

- Primary drug ethambutol. Moxifloxacin and levofloxacin use the same rules and are reported separately. A secondary-drug difference is not an ethambutol success.
- ECOFF values are the Stage 6 plate rule: ethambutol 4.0 mg/L, moxifloxacin 1.0 mg/L, levofloxacin 1.0 mg/L. They were not re-estimated.
- Cohort: day-14 UKMYC5 or UKMYC6, phenotype quality HIGH, trusted phenotypes, not a duplicated image, *M. tuberculosis*, fewer than two lineage calls, not the mixed call, lineage L1–L4, parseable MIC. Subject de-duplication is the existing `data_build.dedup.deduplicate` rule. That function counts discordant pairs and still keeps the earliest isolate.
- Each isolate is a target once. Selection lineages are L2 and L4. The confirmation lineage is L3. L1 is descriptive. L3/L2 and L4/L2 are not two copies of L2.
- k is 10, 25, 50, or 100, with seeds 1–20. The draw is uniform. It is kept only with at least two ECOFF-resistant, two ECOFF-susceptible, and two MIC bins. Lambda, the shift, and tau are fit without the evaluation rows.
- Model (i) is a proportional-odds model on B0 features, source MICs only, L2 penalty `0.5 * ||beta||^2`. Model (ii) freezes those slopes and thresholds and fits one shift on the k MICs. Model (iii) moves the slopes under `0.5 * lambda * ||beta - beta_source||^2` with lambda in {0.01, 0.1, 1, 10, 100}, chosen by 3-fold stratified inner CV on the k ECOFF labels, seed `20261114 + seed`.
- Comparators, which cannot win: mode MIC for the same binary feature pattern, the source interval-censored Gaussian, a one-shift Gaussian, and the binary frozen head with its intercept refit on the k ECOFF labels. The binary head is scored only by Brier.
- Primary metric: censoring-masked ranked probability score. Success, ethambutol only, k = 50, confirmation lineage, selected arm versus model (i): relative reduction at least 0.05, and the 95% site-cluster lower bound greater than 0.05. The absolute margin is 0.05 times the confirmation ranked probability score of model (i).
- The site interval draws the confirmation sites once per replicate, applies that draw to every seed, and averages the seeds. Seed 20261114, 2000 replicates. If fewer than five sites have evaluation isolates, the interval falls back to a seed bootstrap. The three-lineage resample of L2, L3, and L4 is descriptive and is not the success test. `lineage_means` is stored in that order.
- The borderline zone is the ECOFF well. Tau is the smallest of 0.2, 