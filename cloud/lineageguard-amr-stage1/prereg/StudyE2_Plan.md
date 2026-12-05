# Study E2 plan

Fixed before any Study E2 fit. Development folds only. This is not an outer registration.

The two attached notes are claims to check, not facts. Their guessed recovery shares and their guessed small-k rankings are not targets and are not copied here. Study E's committed numbers stay in `outputs/stage9/` and `prereg/StudyE_DevResult.md`. They are not restated here as a new result.

## What Study E already did

`parse_mic_interval` maps a leading `<=` to `(-inf, bound)` and a leading `>` to `(nextafter(bound), +inf)`. The ordinal likelihood is the interval probability between those bounds. Study E2 keeps that parser.

Study E's ordinal L2-SP froze the source thresholds, moved the slopes under an L2 anchor penalty, and fit one location shift on the k MICs. It did not refit the threshold vector. The one-parameter shift is not the free-threshold model, and it is not a calibration slope.

The Study E very-major-error rate divided by resistant isolates that received a call. Abstention used the probability of the ECOFF well. Those two definitions are retired for Study E2.

## Cohort, grid, plate

The cohort, ECOFF values, de-duplication, and k draws are the Study E rules in `config/studye.yaml`. Ethambutol is primary. Moxifloxacin and levofloxacin are secondary and use the same rules. A secondary-drug result is not an ethambutol success.

Categories are the sorted union of the finite UKMYC5 and UKMYC6 wells in `PLATE_LAYOUT`. That union is one log2 grid. A plate that does not have a union well censors across the gap. A UKMYC6 indicator is appended after the carrier filter. It is known for every isolate, including the evaluation rows. It is not a mutation feature.

The source for a target lineage is every other L1–L4 isolate. L1 is not a target. L2 and L4 are the selection lineages. L3 is scored and labelled "already seen in Study E, not a clean confirmation". Nothing is retuned on L3.

## Arms

Every arm except A0 sees the same k target MICs. A0 sees none. Lambda, omega, and rho are not fit on an evaluation row.

| Id | Role | What is fit on k |
|---|---|---|
| A0 | Reference. Not eligible to be the strongest baseline. | Nothing. |
| A1 | Baseline. | All ordered thresholds. Slopes, including plate, stay at the source values. |
| A2 | Baseline. | Location and one calibration slope. Thresholds and slopes stay frozen. |
| A3 | Baseline. | Location, calibration slope, and a positive dispersion. Thresholds and slopes stay frozen. |
| pooled | Baseline. | Full ordinal model on source rows (weight 1) plus the k rows (weight omega). |
| k-only | Baseline. | Full ordinal model on the k rows only, with the same L2 slope penalty as the source model. |
| A4 | Candidate. | Study E ordinal L2-SP. Thresholds frozen. |
| PPO | Candidate. | Location shift, plus a penalised non-parallel slope that turns on at the cut below the ECOFF and at the ECOFF cut. |
| ECOFF-weighted | Candidate. | Source fit with a mixture of the interval likelihood and the ECOFF log-loss, then an A4-style update on k under that same mixture. |

Omega is in {1, 2, 5, 10, 20}. Rho is in {0, 0.25, 0.5, 0.75, 1}. Lambda is in {0.01, 0.1, 1, 10, 100}.

Omega is chosen once per drug by leave-one-lineage-out on {L1, L2, L4}. Each left-out lineage contributes one k=50 draw with seed key `[20261115, 1, 50, lineage code]`, which is not an evaluation draw. The remainder of that lineage is the score. L3 is neither a fold nor a training row in this search. The smallest omega wins a tie.

Rho is chosen once per drug on the same three lineages, with no k draw: fit on two, score the third. L3 is excluded. The smallest rho wins a tie.

The L2 penalty on slopes is `0.5 * ||beta||^2` for the source model and for the k-only model. It is not reduced. Pooled fits start from the source solution and stop at 20 L-BFGS iterations. That cap is fixed here.

Predicted PPO cumulative probabilities are made nondecreasing before any score. The penalty on the non-parallel slope is the same lambda grid as A4, chosen by masked ranked probability score on inner folds of k.

## Selection and the primary test

At k=50, the selection statistic is the unweighted mean of the L2 and L4 mean masked ranked probability scores.

The strongest baseline is the lowest statistic among A1, A2, A3, pooled, and k-only. A tie follows that order. The chosen candidate is the lowest statistic among A4, PPO, and the ECOFF-weighted model. A tie follows A4, then PPO, then the ECOFF-weighted model.

The primary test, ethambutol only, is that pair, on L2 and L4, at k=50. The relative reduction is `(RPS of the baseline - RPS of the candidate) / RPS of the baseline`. It has to be at least 0.05, and the wild-cluster 95% lower bound has to be greater than 0.05. The absolute margin is 0.05 times the L2/L4 point ranked probability score of the strongest baseline.

L2 and L4 are also the lineages that choose the pair. A pass there is a selected comparison. The interval does not include that selection. It is not a clean confirmation.

The wild cluster interval uses 2000 replicates and seed 20261114. Each site gets one Rademacher weight, shared across seeds. Site sums are recentered, multiplied by that weight, and added back to the site mean. A seed is skipped inside a replicate when the weighted baseline sum is not positive. The leave-one-site-out range is the minimum and maximum of the same reduction after dropping one site. It is reported beside the interval. The pass rule uses the wild-cluster lower bound. Fewer than five sites falls back to a seed bootstrap, and that fallback does not pass the wild-cluster rule.

## Co-primary non-inferiority

The margin is 0.005 on the Brier scale. It is the protocol's absolute delta floor. The protocol clause that can raise delta to 5% of a source Brier is not used, so this margin cannot move after a fit.

On the same evaluation isolates, and only on rows with an ECOFF-resistant or ECOFF-susceptible call, the difference is the candidate's ECOFF Brier minus the binary model's ECOFF Brier. Non-inferiority versus one binary model means the wild-cluster 95% upper bound of that difference is at most 0.005. The co-primary passes only when this holds against both binary models:

- the frozen head: elastic-net logistic, C=1, l1 ratio 0.5, 200 iterations, intercept refit on the k ECOFF labels;
- binary L2-SP: slopes under the same anchor penalty, free intercept, lambda chosen on the k labels by Brier.

Ranked probability score, ECOFF Brier, essential agreement, very-major error, major error, and abstention are computed on the evaluation isolates. A binary metric drops a row only when that row has no ECOFF call, and the drop count is reported.

The ranked probability score is also reported as a per-cut mean squared error, on the rows where that cut is unmasked.

## Errors and triage

Very-major error is the number of resistant isolates called susceptible, divided by all resistant isolates. Major error is the number of susceptible isolates called resistant, divided by all susceptible isolates. An abstention stays in the denominator. This is the definition named for Humphries et al. 2018 in the request. That paper was not re-read for this plan. No FDA acceptance percentage is used.

The triage score is `P(MIC > ECOFF)` from the arm's own CDF. The call is susceptible at or below `t_S`, resistant at or above `t_R`, and abstention strictly between them. Alpha and beta are both 0.05. The thresholds come from leave-one-source-lineage-out predictions of the unadapted ordinal model. A row is scored only by a fit that did not train on its lineage. The target lineage is not used. `t_S` is the 0.05 quantile of those probabilities among resistant calibration isolates. `t_R` is the 0.95 quantile among susceptible calibration isolates. If `t_S` is at least `t_R`, `t_R` is raised to `t_S` and the crossing is recorded. The same two thresholds are applied to every arm. They are not moved after a target score.

## Diagnostics

The share of the A4 gain recovered by A1, A2, and A3 is `(RPS(A0) - RPS(arm)) / (RPS(A0) - RPS(A4))` on L2 and L4 at k=50, when the A4 gain is positive. Otherwise the share is undefined. This is descriptive.

The proportional-odds check fits a separate L2 binary model at each cumulative cut on the source, on rows where that cut is unmasked. It reports the cut-specific coefficient minus the ordinal coefficient for the plate column and for the mutation columns below. No cutoff is declared as a rejection.

The interaction model is plate-adjusted and interval-censored. For ethambutol the mutation indicator is any `embB` column at amino acid 306. For the fluoroquinolones it is any `gyrA` column at amino acid 90 or 94. The indicator is on if any matching column is on. Lineage terms are L2, L3, and L4 against L1, each with a mutation product. The coefficients are association only. They do not choose an arm. If the column is absent, the fit is skipped and the absence is reported.

The Study E MLLS and BBSE side arm is rerun as a negative-control diagnostic. It is not a candidate.

## Sealed run, not executed

Clean confirmation waits for Freeze 1 and for Dr Singh's sign-off. The spec, and only the spec, is: one custodian run of the protocol outer loop; the candidate, the baseline, omega, rho, the lambda rule, and the triage rule stay at the values frozen by this development plan; k=50; the same metrics and the same wild-cluster interval; no retune. Whether the L1 outer fold is run stays the protocol's open descriptive question. This study does not open a sealed file and does not write an outer prediction.

## Solver caps

Source fits stop at 40 L-BFGS iterations. The k-only model stops at 40. Pooled fits stop at 20 and start from the source solution. These caps are not changed after a score.

No LLM is used.
