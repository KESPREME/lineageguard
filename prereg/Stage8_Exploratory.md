# Stage 8 exploratory result

This round is exploratory. The development pseudo-targets had already been seen in Study D. It is not a registration, it does not change δ = 0.005, and it does not open a sealed file. Ethionamide and moxifloxacin were not run.

The confirmation design was fixed in `config/stage8.yaml` and `prereg/Stage8_Plan.md` before any Stage 8 fit. Selection uses outer fold L3 and pseudo-targets L2 and L4. Confirmation scores the one selected arm once on outer fold L4 and pseudo-targets L2 and L3. k = 50. Seeds 1–20. The Group 1/2 scaling arm and the site check cannot win.

## Answers to the four checks

1. Fold L3's lineage 2 evaluation set and fold L4's lineage 2 evaluation set are the same 3832 isolates (`l2_id_sets_equal` is true, intersection 3832). The k = 50 draws are not the same draws. `k50_draws_identical` is false. The mean number of shared isolate ids across the 20 paired seeds is 0.4. The seed includes the fold code, so this is the expected stream. The four-target macro-average still gives lineage 2 two of the four slots. The lineage-deduplicated macro mean, which averages the two lineage-2 Briers first, is in `outputs/stage8/verification.json`. At k = 50 the deduplicated editor mean is 0.0905622476681946 and the deduplicated frozen-head mean is 0.09055761566603805. The four-target editor mean is 0.09306874319079197, which matches the committed Study D mean.

2. An ECE-alone veto means some candidate strictly improved inner-CV Brier, every such candidate worsened 10-bin ECE, and the gate kept no-edit. At k = 50 that happened on 1 of 80 confirmatory draws. For k at most 50 it happened on 1 of 240 draws. At k = 100 it happened on 12 of 80. The Study D count of 66 no-edit decisions out of 80 at k = 50 is a different event. Most no-edit decisions were not ECE-alone vetoes.

3. `eval/studyd.py` `museamr_frozen_head` refits the intercept on the k rows only. `prereg/StudyD_Plan.md` says the same. A search of this repository did not find a sentence that refits that intercept on source rows plus the k rows. The review's claimed contradiction is not in this repository. The committed Study D table gives identity at k = 10 a mean Brier of 0.10270425317688384 and frozen-head at k = 10 a mean Brier of 0.10328193346070522. Identity at k = 25 is 0.1025454474928362. The review's comparison of frozen-head at k = 10 with 0.102545 uses the k = 25 identity mean, not the k = 10 identity mean.

4. The Study D warm start copies the source logistic regression, sets `warm_start`, and continues saga on the k rows with no penalty toward the source coefficients. It is unanchored. L2-SP is a new baseline. It does not replace the warm start. λ is chosen from {0.01, 0.1, 1, 10, 100} by inner-CV Brier on k.

## Which review claims held

Held. The Study D primary numbers quoted in the review match `outputs/stage7/studyd_results.json`, including the k = 50 editor mean, the frozen-head mean, the difference near 0.000057, the intervals, the 66/80 and 349/480 no-edit counts, and the k = 10 retrain comparison as a quote of that file. The two lineage-2 evaluation sets are the same 3832 isolates, so a four-target mean gives lineage 2 two slots. The warm start is unanchored. The source model was selected using Stage 6 ceiling and oracle figures on the same pseudo-targets later used for evaluation. That selection is already frozen in Study D and was not reopened. Safi et al., Nature Genetics 2013, doi:10.1038/ng.2743, was read from the article page: the abstract supports a multiplicative MIC effect of Rv3806c (ubiA) with embB. It does not state an embB × embA-promoter interaction. That second product was still fit, and the citation does not cover it. The Saerens, Latinne and Decaestecker 2002 PDF was not re-read here.

Did not hold as stated. The k draws are not identical across the two folds. The 66 of 80 rejections are no-edit decisions, not ECE-alone vetoes; the ECE-alone count at k = 50 is 1 of 80. No internal sentence in this repository refits the frozen-head intercept on source plus k. The k = 10 identity mean is not 0.102545. The review's expected effect sizes are guesses and are not results of this round. An open-weight audit was not run. Amendment AP-12 keeps Grok 4.7 as the only editor. Group-DRO and a hierarchical mixed model were not in the required arm list and were not fit.

## Selection, fold L3, targets L2 and L4

Eligible arms were ranked by mean Brier. The winner is `l2_sp`. `group12_gamma` is a deviation from the Group 1/2 protection rule and was not eligible. Full precision, Murphy components, AUROC and AUPRC are in `outputs/stage8/selection.json`.

| Arm | Role | Brier mean [95% CI over seeds] | Reliability | Resolution | Uncertainty | AUROC | AUPRC |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `l2_sp` | eligible | 0.089198 [0.088048, 0.090440] | 0.007455 | 0.076980 | 0.158921 | 0.872471 | 0.697036 |
| `target_editor` | eligible | 0.090323 [0.089188, 0.091513] | 0.008836 | 0.077208 | 0.158921 | 0.872031 | 0.693734 |
| `group12_gamma` | deviation | 0.090564 [0.089525, 0.091649] | 0.008416 | 0.076541 | 0.158921 | 0.871602 | 0.692371 |
| `gate_brier` | eligible | 0.090935 [0.089903, 0.092012] | 0.008906 | 0.076670 | 0.158921 | 0.871637 | 0.692792 |
| `gate_logloss` | eligible | 0.090963 [0.089934, 0.092043] | 0.008914 | 0.076650 | 0.158921 | 0.871623 | 0.692743 |
| `features_frozen_head` | eligible | 0.090987 [0.089915, 0.092100] | 0.009246 | 0.076900 | 0.158921 | 0.869843 | 0.698245 |
| `saerens_em` | eligible | 0.094983 [0.092853, 0.097251] | 0.012303 | 0.075822 | 0.158921 | 0.871681 | 0.692954 |
| `lgbm_source_plus_k` | eligible | 0.095582 [0.095052, 0.096116] | 0.010552 | 0.073654 | 0.158921 | 0.868142 | 0.665287 |
| `eb_shrunk_intercept` | eligible | 0.096252 [0.095637, 0.096956] | 0.013767 | 0.076134 | 0.158921 | 0.871681 | 0.692954 |
| `features_identity` | not eligible | 0.101081 [0.100964, 0.101214] | 0.017006 | 0.073969 | 0.158921 | 0.869843 | 0.698245 |
| `interval_mic` | eligible | 0.169464 [0.169361, 0.169569] | 0.061505 | 0.050766 | 0.158921 | 0.788649 | 0.590670 |

Study D baselines on this same L3 slice, lowest Brier first. These twelve were already scored. They were not refit.

| Baseline | Brier mean [95% CI over seeds] |
| --- | --- |
| `importance_reweight` | 0.090605 [0.089821, 0.091463] |
| `museamr_frozen_head` | 0.090876 [0.089839, 0.091966] |
| `platt_k` | 0.092111 [0.090653, 0.093618] |
| `isotonic_k` | 0.094930 [0.092489, 0.097614] |
| `retrain_source_plus_k` | 0.096084 [0.095371, 0.096802] |
| `E2` | 0.100531 [0.100409, 0.100666] |
| `E1` | 0.100956 [0.100834, 0.101091] |
| `E5` | 0.101320 [0.101189, 0.101451] |
| `E3` | 0.101359 [0.101244, 0.101479] |
| `E4` | 0.101359 [0.101244, 0.101479] |
| `identity` | 0.101405 [0.101283, 0.101539] |
| `warm_start_k` | 0.128687 [0.124756, 0.132927] |

On this slice the strongest of those twelve is `importance_reweight` at mean Brier 0.09060534184311148. L2-SP minus that baseline, as Brier(baseline) − Brier(L2-SP), has mean 0.0014077113801175575. The 95% interval over seeds is [-8.254406972024831e-05, 0.0028149555426017405]. The interval that also resamples the two targets is [-0.00039898706274702265, 0.003267917311736798]. The point is below 0.005 and the interval includes values below 0. The seed-0 target editor does not win selection. Its mean Brier is 0.09032349400861536.

Empirical-Bayes strength was method-of-moments on the source lineages in the training rows, with no fallback to m = 10. For target L2 the source lineages are L1 prevalence 0.13197026022304834 (n = 538) and L4 prevalence 0.14051263138484235 (n = 5423), strength 3224.334232663338. For target L4 the source lineages are L1 and L2, strength 15.837919351547477. For descriptive L1 the source lineages are L2 and L4, strength 18.43312106134296.

On the confirmatory selection draws, L2-SP chose λ = 100 on 19 draws, λ = 0.01 on 18 draws, and λ = 0.1 on 3 draws. The Brier-only gate kept no-edit on all 20 L4 draws and on 15 of 20 L2 draws. The target editor kept no-edit on all 20 L4 draws. LightGBM 4.7.0 ran. The interval model ran and was the worst eligible arm. It is an L2-penalized Gaussian on the parsed MIC bounds, not an elastic net.

Descriptive lineage 1, not used to pick the arm:

| Arm | Brier mean [95% CI over seeds] |
| --- | --- |
| `l2_sp` | 0.047395 [0.045950, 0.048805] |
| `target_editor` | 0.048273 [0.046829, 0.049919] |
| `gate_brier` | 0.048404 [0.046980, 0.050000] |
| `gate_logloss` | 0.048433 [0.046979, 0.050059] |
| `group12_gamma` | 0.049208 [0.047692, 0.051179] |
| `lgbm_source_plus_k` | 0.049266 [0.047901, 0.050471] |
| `features_frozen_head` | 0.052081 [0.050352, 0.054238] |
| `features_identity` | 0.053681 [0.052335, 0.054812] |
| `eb_shrunk_intercept` | 0.055084 [0.051979, 0.058019] |
| `saerens_em` | 0.098982 [0.087069, 0.111239] |
| `interval_mic` | 0.123929 [0.122645, 0.125115] |

## Within-dev confirmation, fold L4, targets L2 and L3

The selected arm is `l2_sp`. It was not retuned. Its mean Brier is 0.09361963581974628. The 95% interval over seeds is [0.09134040024244536, 0.0961552086999113]. The interval that also resamples the two targets is [0.09014859295285543, 0.09730654209965058]. Reliability 0.008544224017723128, resolution 0.09497950087648543, uncertainty 0.18062990245310612, AUROC 0.917705292339383, AUPRC 0.7761894789434448.

The strongest of the twelve Study D baselines on this confirmation slice is `museamr_frozen_head` at mean Brier 0.09537617479397312. Brier(frozen head) − Brier(L2-SP) has mean 0.00175653897422684. The 95% interval over seeds is [0.0006781778044548822, 0.0028849943420790032]. The interval that also resamples the two targets is [0.0004971433544580791, 0.0031455010556375763]. `beats_delta` is false.

No arm beats the strongest equal-information baseline by at least δ = 0.005. The confirmation difference is positive and its 95% interval lies above 0, and the whole interval lies below 0.005. That is a small within-dev difference, not clearance of the Study D bar.

## Site check on fold L3

This check is not a k-label method and was not eligible. Identity uses the source model. The comparison refits only the intercept on the other sites of the same lineage, so it uses more labels than a k draw. Sites are not named. Counts are in `outputs/stage8/verification.json`.

Lineage L1: 3 sites met n ≥ 30 and at least 5 resistant. n-weighted identity Brier 0.08910698349972895. n-weighted other-sites intercept Brier 0.08085760808654704.

Lineage L2: 9 sites met n ≥ 30 and at least 5 resistant. n-weighted identity Brier 0.10391846848583339. n-weighted other-sites intercept Brier 0.1011343918005178.

Lineage L4: 9 sites met n ≥ 30 and at least 5 resistant. n-weighted identity Brier 0.10129282902800545. n-weighted other-sites intercept Brier 0.08354666281058006.

## What this does not say

Association is not causation. Nothing here is a clinical claim. Study D remains a negative result. The sealed outer labels stay closed. Freeze 1 is not tagged. `open_decisions.yaml` is unchanged: AP-3, AP-4 and AP-11 still need Dr Singh's sign-off, the custodian is proposed pending consent and a public key, and the SNP mask path is null.

## Commits and tags

Plan commit `94f6597fde0ae032f9ff175a3c481f775fc78f03`, tag `stage8-plan`. Verification `ce3dbda`. Editor packs `19cfba71386fbac4d8c826e7cd7ed5b33a24bbb5`. Grok edits `a01456b`. The result commit is the one that adds this note. Tag `stage8-exploratory` points at that commit.

