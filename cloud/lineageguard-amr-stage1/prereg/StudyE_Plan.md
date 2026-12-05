# Study E plan

Fixed before any Study E fit. Development lineages only. This is not an outer registration.

The two attached notes are claims to check, not facts. Their guessed effect sizes are not targets and are not copied into this plan.

## Drugs and labels

Ethambutol is the primary drug. Moxifloxacin and levofloxacin are secondary. The research ECOFFs are the Stage 6 plate-boundary values: ethambutol 4.0 mg/L, moxifloxacin 1.0 mg/L, levofloxacin 1.0 mg/L. They are not re-estimated.

UKMYC MIC intervals are the ordinal endpoint. A parsed interval may be exact, left-censored, or right-censored. Plate-boundary censoring is the `<=` lowest well and the `>=` highest well of the plate that was read. UKMYC5 and UKMYC6 keep their own wells. The ordinal grid is the sorted union of the finite concentrations in `PLATE_LAYOUT` for that drug. A well that one plate does not contain is a gap, and an observation on that plate is censored across the gap. The cutpoints are read from the file and recorded. They are not tuned.

The CRyPTIC Consortium, European Respiratory Journal 2022, doi:10.1183/13993003.00239-2022, is the citation named for the two plate layouts. That paper was not re-read for this plan. The wells used are the ones in the v3.4.1 plate-layout table.

## Quality filters

Day-14 read. Plate design UKMYC5 or UKMYC6. `PHENOTYPE_QUALITY` HIGH. Trusted phenotypes. Not a duplicated image. Species *M. tuberculosis*. One lineage, and that lineage in L1–L4. A parseable MIC. Subject de-duplication is the existing `deduplicate` routine, with the ECOFF call as the phenotype key.

An interval that straddles the ECOFF stays in the ordinal cohort. It is dropped only from binary Brier and from the triage denominator.

## Targets

Each isolate is evaluated once. For a target lineage T in {L2, L3, L4}, the source is every other L1–L4 isolate. L1 is never a target. L2 is not entered twice, so the Study D pair L3/L2 and L4/L2 is not averaged as two targets.

Selection targets are L2 and L4. The confirmation target is L3. L1 is descriptive. This split is fixed here. It is not chosen from a Study E score.

## Models

The feature columns are the B0 drug-locus columns: the source-only carrier filter, the same allele-frequency rule as the binary pipeline, and the WHO graded list. The ordinal slope penalty is L2, `0.5 * ||beta||^2`, not the binary elastic net. That limitation is recorded.

- (i) `ordinal_source`. Proportional-odds model fit on source MICs. No adaptation.
- (ii) `ordinal_shift`. Source slopes and thresholds stay frozen. One scalar is added to the linear predictor and fit on the k target MICs.
- (iii) `ordinal_l2sp`. On the k MICs, slopes move under `0.5 * lambda * ||beta - beta_source||^2`. The scalar shift is free. Thresholds stay at the source values. Lambda is in {0.01, 0.1, 1, 10, 100}, chosen by 3-fold inner CV on the k ECOFF labels. The inner score is masked RPS. If every fold fails, lambda 10 is used and the fallback is recorded.

(ii) and (iii) are the only arms that can win. A tie goes to (ii).

Comparators, which cannot win:

- Mode MIC among source isolates with the same binary feature pattern. Ties go to the lower concentration.
- The Stage 8 interval-censored Gaussian, source only, mapped onto the ordinal grid. A one-shift version on k is reported and cannot win.
- The binary frozen-head intercept refit. It is scored with binary Brier. It is not given an RPS.

k is {10, 25, 50, 100}. Seeds are 1–20. The draw is uniform in the target lineage and is rejected unless it has at least two ECOFF-resistant, two ECOFF-susceptible, and two distinct MIC bins. Evaluation rows are the rest of that lineage. They are not used to choose lambda or the scalar.

## Primary metric

The primary metric is the censoring-masked ranked probability score. At each cutpoint c, the term is `(F_pred(c) - I(MIC <= c))^2`. A cutpoint that falls inside a censoring interval is masked. The score divides by the number of unmasked cutpoints.

The relative reduction is `(RPS of (i) - RPS of the arm) / RPS of (i)`. It is recomputed inside each bootstrap replicate.

Success, for ethambutol only, at k = 50, on the confirmation lineage, for the arm selected on L2 and L4: the relative reduction is at least 0.05, and the 95% site-cluster bootstrap lower bound is greater than 0.05. The absolute margin is 0.05 times the confirmation point RPS of model (i). That is the same 5% rule in RPS units. It is not a second bar and it is not an expected effect size.

The confirmation interval resamples sites inside L3, 2000 times, seed 20261114, and averages the seeds inside each replicate. If fewer than five sites have evaluation isolates, the interval is a seed bootstrap and the fallback is recorded. A three-lineage resample of {L2, L3, L4} is reported as descriptive. It includes the selection lineages and is not the success test.

Secondary metrics, on every drug and k: essential agreement within one dilution, binary Brier at the ECOFF, and the three-zone triage. The zones are below the ECOFF well, the ECOFF well, and above it. The call abstains when the predicted probability of the ECOFF well is at least tau. Tau is the smallest value in {0.2, 0.3, 0.4, 0.5} whose source-holdout very-major-error rate is at most 0.05, else 0.5. The holdout is 20% of the source, seed 20261114. Target labels are not used. Very major error is true ECOFF-resistant called susceptible, among true resistant isolates that received a call. Abstention is the share of ECOFF-called evaluation isolates that were abstained.

Moxifloxacin and levofloxacin use the same rules and are reported separately. A secondary-drug difference is not an ethambutol success.

## Side arm

A separate arm estimates the binary prior from unlabelled target genotypes. This amendment says those genotypes may be used. The estimator does not see target labels.

Bias-corrected calibration fits a temperature and a bias on a 20% source holdout. Maximum-likelihood label shift then runs on the calibrated scores of every target-lineage genotype. Black-box shift estimation uses the calibrated hard predictions, the calibration confusion matrix, and the target prediction frequencies. The names follow Alexandari, Kundaje and Shrikumar 2020 and Lipton, Wang and Smola 2018. Those papers were not re-read for this plan. The score is binary Brier against the unadapted source model and against calibration that does not use target genotypes. This arm is not the ranked-probability success rule.

## What is not done

No file under `data/sealed` is read. The sealed outer run waits for Freeze 1 and Dr Singh's sign-off. No coefficient is tuned on an evaluation draw. Baselines are not weakened. No LLM is used. Association is not causation. There is no clinical claim.
