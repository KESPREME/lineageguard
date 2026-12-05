# Study D dev result

Status: negative. Dev folds only. Not a registration and not an outer result.

The numbers below are rounded to 6 decimals from `outputs/stage7/studyd_results.json`. That file is the source. `sealed_files_opened` is false. No file under `data/sealed` was read. No outer prediction file was written.

## Primary, k = 50

The strongest baseline on these draws is `museamr_frozen_head`. The estimand is Brier(strongest) minus Brier(editor), averaged over the four confirmatory targets and then over seeds 1–20. Positive would favour the editor.

- Mean: 0.000057392070197206936
- 95% interval: [−0.000060455497010789976, 0.00017251326933924284]
- 90% interval: [−0.000045577403157294266, 0.00015621486314809695]

The point is below 0.005, and the 95% interval includes values below 0. Study D does not clear the bar. The 90% interval lies inside (−0.005, 0.005), which is practical equivalence with the frozen-head baseline, not clearance. The strongest baseline was named on these same draws, so this comparison describes these draws.

On the 80 confirmatory k=50 draws, the acceptance rule kept no-edit on 66. The other 14 accepted one block. Across all 480 draws, 349 kept no-edit. When no-edit is accepted, the editor is the frozen-head fit: source coefficients unchanged, intercept refit on that draw’s k labels.

## Confirmatory mean Brier

Each cell is the mean over seeds of the mean over the four confirmatory targets. The interval is the percentile 95% bootstrap over the 20 seeds, seed 20261110, 2000 resamples.

| Method | k=10 | k=25 | k=50 | k=100 |
| --- | --- | --- | --- | --- |
| editor | 0.103281 [0.098575, 0.107798] | 0.096411 [0.094529, 0.098398] | 0.093069 [0.091916, 0.094381] | 0.092584 [0.091776, 0.093518] |
| museamr_frozen_head | 0.103282 [0.098575, 0.107799] | 0.096418 [0.094535, 0.098406] | 0.093126 [0.092003, 0.094376] | 0.092587 [0.091789, 0.093516] |
| platt_k | 0.105600 [0.101181, 0.110126] | 0.098340 [0.096848, 0.099915] | 0.094327 [0.092951, 0.095696] | 0.092588 [0.091768, 0.093466] |
| isotonic_k | 0.119618 [0.115066, 0.123802] | 0.105504 [0.102844, 0.108347] | 0.097576 [0.095655, 0.099618] | 0.093267 [0.092184, 0.094419] |
| importance_reweight | 0.104269 [0.102153, 0.106566] | 0.098024 [0.096460, 0.099586] | 0.095061 [0.094125, 0.096034] | 0.095016 [0.094150, 0.095885] |
| retrain_source_plus_k | 0.101643 [0.100728, 0.102492] | 0.097963 [0.097013, 0.098938] | 0.096109 [0.095483, 0.096752] | 0.094359 [0.093517, 0.095258] |
| E2 | 0.102032 [0.101900, 0.102144] | 0.101747 [0.101459, 0.102006] | 0.102002 [0.101789, 0.102209] | 0.101842 [0.101287, 0.102325] |
| E1 | 0.102386 [0.102254, 0.102497] | 0.102109 [0.101827, 0.102361] | 0.102358 [0.102145, 0.102564] | 0.102216 [0.101679, 0.102687] |
| E5 | 0.102704 [0.102572, 0.102816] | 0.102310 [0.101805, 0.102676] | 0.102632 [0.102421, 0.102835] | 0.102172 [0.101313, 0.102896] |
| E3 | 0.102704 [0.102572, 0.102816] | 0.102417 [0.102124, 0.102678] | 0.102651 [0.102439, 0.102854] | 0.102507 [0.101943, 0.102993] |
| E4 | 0.102704 [0.102572, 0.102816] | 0.102535 [0.102331, 0.102737] | 0.102651 [0.102439, 0.102854] | 0.102873 [0.102457, 0.103291] |
| identity | 0.102704 [0.102572, 0.102816] | 0.102545 [0.102333, 0.102750] | 0.102674 [0.102460, 0.102881] | 0.102907 [0.102475, 0.103335] |
| warm_start_k | 0.168596 [0.162931, 0.175532] | 0.150418 [0.147965, 0.153094] | 0.132971 [0.130500, 0.135425] | 0.116612 [0.115105, 0.118129] |

Strongest baseline by k: k=10 `retrain_source_plus_k`; k=25, 50 and 100 `museamr_frozen_head`. At k=10 the editor’s mean Brier is higher than retrain. At k=25, 50 and 100 the editor’s mean is lower than identity, E1–E5, retrain, importance weights, Platt, isotonic and warm start, and it is not lower than the frozen head by 0.005.

## Descriptive L1, k = 50

Not in the primary mean. Frozen-head mean Brier 0.049281 [0.048013, 0.050560]. Editor 0.049535 [0.048269, 0.050777].

## What this does not say

The lower Brier after a k-label intercept update is an association on these dev draws. It is not a cause, not a clinical validation, and not a result on the sealed outer folds. Leave-one-lineage-out on L1–L4 is the BIG-TB setup already stated in that repository’s README. It is not a contribution of this study. The MuseAMR network, the 10% and 50% regional draws, and the 1:5 resistant matching were not run. The editor proposal was frozen from seed 0 and was not refit on seeds 1–20.
