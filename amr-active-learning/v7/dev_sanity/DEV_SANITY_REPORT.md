# PLAN v7.0 §7 dev-only sanity check: report

Run on 3 Dec 2026. Prep ran about 13:57 IST, models ran 13:58:34 to 13:59:09 IST, and metrics were computed after that. This is a pre-registered internal development check (§0) on dev genomes only. No fastbaps cluster was scored, and leave-one-cluster-out (LOCO) was not run. Deviations log: `v7/DEVIATIONS.md` (D1 ID bug, D2 implementation choices), written at 13:56:44 IST, before any §7 result existed.

**Gate result: PASS on all items.** By §7, LOCO (§3 to §5) is allowed. It has **not** been started.

## Genome counts
| | n |
|---|---|
| AMRFinderPlus TSVs in `v7/dev856_annot/tsv` | 802 |
| dev-856 (from split column only) | 856 |
| exact genome_id matches used | **777** |
| mismatched (trailing-zero-stripped) annotations, excluded | 25 |
| dev genomes with no exact annotation | 79 |

- Features: v6 AMRFinderPlus units (`parse_kept_rows`, `feature_units_from_rows`), read from the TSVs directly. The vocabulary is the union over the 777 dev and 2,259 evaluation TSVs: 398 units. 260 of them occur in dev, and all 260 vary in dev. 138 occur only in the evaluation set. Median 16 units per dev genome; no dev genome has 0 units.
- ST groups: 126. One genome has no ST (573.15217) and is its own group, `ST_missing`. ST 0 (13 genomes) is one group.
- Outer 5-fold GroupKFold by ST, with fold sizes 306 / 118 / 118 / 118 / 117. **Fold 0 is ST258 only (306 genomes).** GroupKFold puts this largest ST alone in one fold.

## Per-drug sample sizes and censoring (plan §2 intervals)
| drug | n | exact | left-censored | right-censored | conflicts dropped | off-grid rounded up | disk rows |
|---|---|---|---|---|---|---|---|
| gentamicin | 616 | 253 | 222 | 141 | 4 | 1 | 0 |
| tobramycin | 485 | 124 | 85 | 276 | 0 | 7 | 0 |
| amikacin | 524 | 175 | 268 | 81 | 3 | 1 | 0 |

| vector | decidable | undecidable | positives (prevalence) |
|---|---|---|---|
| gentamicin >= 4 | 613 | 3 | 308 (0.502) |
| gentamicin >= 8 | 616 | 0 | 239 (0.388) |
| tobramycin >= 4 | 485 | 0 | 373 (0.769) |
| tobramycin >= 8 | 485 | 0 | 371 (0.765) |
| amikacin >= 16 | 518 | 6 | 234 (0.452) |

## Gate items
**(i) M1 gradient check: PASS.** I re-ran the main of `v7/aft_lgb/aft_obj.py` (the locked objective; sha256 1e84eacb… unchanged). Max |analytic - finite difference| was 3.4e-09 for the gradient and 7.9e-08 for the Hessian, across normal and logistic, sigma 0.5 / 0.8 / 2.0, and bounded, left and right intervals. There were 0 negative and 0 non-finite Hessians. This is identical to the earlier run (`unit_tests/gradcheck_aft_obj.out`). For information only: the pre-lock prototype `grad_check.py`, which is not the locked objective, still shows a normal-family error of 4.8e-03 from its clipped CDF (`unit_tests/gradcheck_grad_check.out`).

**(ii) Held-out interval log-likelihood, M1 vs the intercept-only null: PASS, 3 of 3 drugs.** The null fits its location and scale by interval MLE on the outer training rows, using M1's chosen family. Values are nats per held-out genome, pooled over the 5 outer folds.
| drug | M1 | null | M1 - null (SE) | per-fold diff (folds 0 to 4) |
|---|---|---|---|---|
| gentamicin | -1.247 | -1.648 | **+0.401** (0.035) | +0.12, +0.58, +0.38, +0.52, +0.73 |
| tobramycin | -1.265 | -1.451 | **+0.186** (0.048) | -0.04, +0.44, -0.15, +0.70, +0.39 |
| amikacin | -1.391 | -1.645 | **+0.254** (0.036) | +0.04, +0.46, +0.42, +0.59, +0.05 |

Against a null with sigma fixed at M1's sigma, the differences are +0.598 / +0.325 / +0.219.

**(iii) Pooled calibration slope of M1: PASS.** Definition: the slope is the coefficient on logit(p_M1), with p clipped to [1e-6, 1-1e-6], in an unpenalised logistic regression with intercept of the binary outcome 1[reported MIC >= t] on logit(p_M1). It is pooled over the 5 primary vectors' out-of-fold dev predictions, using decidable rows only. A genome contributes one row per vector where it is decidable (n = 2,717, 1,525 positive). **Slope = 0.868 (95% Wald CI 0.806 to 0.930), intercept +0.599**, inside [0.7, 1.3]. All 5 vectors have decidable variation.
- Per vector (descriptive): gentamicin 4: 1.03, gentamicin 8: 0.91, tobramycin 4: 0.88, tobramycin 8: 0.84, amikacin 16: **0.68**, which is below 0.7. The per-vector value is not a gate item.
- For comparison, a1's pooled slope is 0.884 and its intercept +0.455.

**(iv) a1 vs M1 on dev (reported, no threshold): COMPUTED.** M1's AUROC is on the seed-averaged T, and its Brier uses p at the common sigma. a1's AUROC is on its seed-averaged margin.
| vector | AUROC M1 | AUROC a1 | Brier M1 | Brier a1 | Brier of constant prevalence |
|---|---|---|---|---|---|
| gentamicin 4 | 0.903 | 0.898 | 0.131 | 0.124 | 0.250 |
| gentamicin 8 | 0.888 | 0.888 | 0.130 | 0.122 | 0.237 |
| tobramycin 4 | 0.885 | 0.870 | 0.116 | 0.129 | 0.178 |
| tobramycin 8 | 0.883 | 0.861 | 0.160 | 0.132 | 0.180 |
| amikacin 16 | 0.774 | 0.798 | 0.196 | 0.180 | 0.248 |
| mean of 5 | 0.867 | 0.863 | 0.147 | 0.138 | |

(b), descriptive only and not a gate item: AUROC 0.872 / 0.876 / 0.868 / 0.866 / 0.878, Brier 0.145 / 0.133 / 0.105 / 0.190 / 0.156.

**(v) Interval-alignment unit test (`v7/sim_r4/sim_interval_alignment.py`, re-run): PASS.** Oracle Brier is 0.0904 / 0.1077 / 0.0900 / 0.0528, and M1 aligned matches it at the 4 printed decimals (gap < 0.0001). Slopes are 1.001 / 1.003 / 1.004 / 0.996. The misaligned cut-off gives 0.1680 / 0.1861 / 0.1433 / 0.0775. This script fits a linear AFT with scipy; it does not use LightGBM.

**(v-b) (b) unit test (`v7/sim_r5/sim_b_unit_r5.py`, re-run): PASS.** With zero censoring and normal truth, grid-aligned (b) with the 0.5 offset and normal F gives 0.0901 / 0.1078 / 0.0893 / 0.0530 against oracle 0.0900 / 0.1076 / 0.0892 / 0.0529. The gaps are 0.0001 / 0.0002 / 0.0001 / 0.0001. With censoring, the dBSS of M1 over grid-aligned (b) (2c_N) is:
- heavy censoring, normal truth: 0.0941 / 0.0180 / 0.0244 (m = 2, 3, 4)
- light censoring, logistic truth: 0.0057 / 0.0030 / 0.0026 / 0.0039
- heavy censoring, logistic truth: 0.0935 / 0.0206 / 0.0247

**(v-b r6) Logistic unit test (`v7/sim_r6/unit_logistic.py`, re-run): PASS.** The moment-matched logistic (b) gaps to oracle are +0.00004 / +0.00006 / +0.00004 / +0.00003. Without moment matching they are +0.0097 / +0.0106 / +0.0097 / +0.0076. With normal truth the gaps are +0.00006 to +0.00010.

## Chosen M1 family and sigma (per outer fold, by inner interval log-likelihood)
| drug | fold 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| gentamicin | logistic 1.0 (d3, 448 rounds) | logistic 1.0 (d5, 254) | normal 2.0 (d5, 493) | logistic 1.0 (d5, 500) | logistic 1.5 (d5, 495) |
| tobramycin | logistic 1.0 (d5, 139) | logistic 1.5 (d5, 496) | normal 2.0 (d5, 469) | logistic 2.0 (d5, 416) | logistic 1.5 (d5, 457) |
| amikacin | logistic 2.0 (d5, 492) | logistic 2.0 (d5, 82) | logistic 2.0 (d5, 194) | logistic 2.0 (d3, 74) | logistic 2.0 (d3, 95) |

Logistic was chosen in 13 of 15 fits. Amikacin's sigma is at the grid's upper edge (2.0) in all 5 folds, and normal 2.0 is also an edge. Several round counts are at or near the 500 cap (gentamicin fold 3 = 500). These are grid-edge notes; the grid is frozen and was not changed. Full selections for a1 and (b), including sigma_b, are in `results/selection.json`.

## Decision
All gate items (i), (ii), (iii), (v), (v-b) and (v-b r6) pass, and (iv) is reported. **LOCO is allowed under §7 / S1, but it was not started.** It needs a separate go-ahead.

## Confirmations
- Locked plan sha256 is unchanged: dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be. aft_obj.py and the cluster-list hashes are also unchanged.
- No cluster was scored. The evaluation set was used only for label-free feature vocabulary (AMRFinderPlus TSVs) and an overlap check (genome_id).
- No clade_k, T' label or sealed outer label was read. Split files were read with usecols genome_id and split only. The MIC metadata was read with usecols that exclude SIR and resistant_phenotype, and was filtered in chunks to the 777 dev genomes.

## Files
`prep.py`, `run_dev_sanity.py`, `evaluate.py`; `data/` (X_dev777.csv.gz, st_dev777.csv, mic_intervals_dev777.csv, prep_summary.json); `results/` (oof_drug_level.csv, oof_vector_level.csv, selection.json, gate_metrics.json, run.log); `unit_tests/` (*.out).
