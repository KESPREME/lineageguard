# PLAN v7.0 close-out: Neon round-28 next steps (descriptive and exploratory only)

Run 3 Dec 2026, 17:20 to 17:45 IST, by Grok Bot (research assistant), on user t101u's request ("aim for a positive result, do the next steps as Neon says, cross-check"). This is a **pre-registered internal development study** (§0). Nothing here is confirmatory or a clinical validation. Every number is an association between genome features and measured MICs in this deposit, not a cause.

**Claims A and B remain NOT TESTED** (G' = 5 < 6, S2). No p-value, CI, Holm step or sign-flip was computed for any item below. No threshold, margin, drug, cluster, weight, metric or BS_ref was changed. Locked plan sha256 `dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be`, checked before and after this pass: unchanged.

## What ran, what was skipped

| Item | Status | Files |
|---|---|---|
| 1. Raw Brier beside dBSS | ran (post-result reporting addition; dBSS unchanged) | `raw_brier_*.csv`, `raw_brier_summary.json` |
| 2a. Amikacin S ≤ 4 audit items 3, 4, 5 | ran, from saved predictions (no refit) | `audit_item{1,3,4,5}_*.csv` |
| 2b. Reference (c), v6 committee on recorded labels | ran | `committee_*`, `recorded_SIR_vs_MIC_label_agreement.csv` |
| 2c. Platform and per-ST tables, panel bound × cluster Cramér's V | ran | `platform_*.csv`, `per_ST_error_tables.csv`, `panel_bound_*` |
| 2c'. M1 refit on the largest platform only (plan §5 secondary 6) | **not run** (needs a new M1 fit; not requested) | |
| 2d. Committee (a) | ran (fixed v6 settings, no tuning) | `committee_*` |
| 3. Murphy decomposition + reliability + predicted vs empirical MIC CDF | ran, **post-hoc exploratory**, outside v7 | `murphy_decomposition.csv`, `reliability_bins.csv`, `predicted_vs_empirical_mic_cdf.csv`, `reported_mic_value_tables.json` |
| 4. v8 design note | written, nothing fitted or downloaded | `v7/v8_design_note.md` |
| Sign-flip, Yu-clade, M1-E, SLV-12, CIs for secondaries | **not run** (S2 / user rules) | |

Implementation choices for 2a to 2d were written to `v7/DEVIATIONS.md` as **D5** before any of their results existed. Scripts: `step1_raw_brier.py`, `step2_audit_platform_st.py`, `step2b_committee_a_c.py`, `step2c_eval_committee.py`, `step2d_recorded_vs_mic_labels.py`, `step3_murphy_diagnostic.py`.

**Data access:** no clade_k, T' or sealed outer label was read. Metadata columns read: genome_id, antibiotic, measurement_unit, measurement_value, laboratory_typing_method, laboratory_typing_platform, ST. For reference (c) only, the recorded-label column is **`SIR` of `data/mendeley_kp/train_test_split_{drug}.tsv`** (the column v6's `lgal/data.py` uses; R = 1, S = 0, others dropped), read with `usecols=['genome_id','SIR']` so the file's `split` column (clade_k) was never loaded. No dev-856 genome in training or scoring (asserted). No outside data. Committee run: 6 workers × 1 thread, 32 s, max worker RSS 147 MiB (7 processes, < 1.1 GiB total, under 2.5 GiB). The first committee run crashed while writing its metadata JSON (an int64 serialisation bug), after saving predictions (kept as `committee_heldout_predictions_run1.csv`); the re-run gave bit-identical predictions (max |Δp| = 0), and those are the ones reported.

## 1. Raw Brier beside dBSS (primary set 8, 10, 11, 12, 15)

Raw differences are comparator minus M1 (positive favours M1). Cluster value = vectors averaged within drug, then over the 3 drugs (§5 rule).

| cluster | BS M1 | BS a1 | BS (b) | raw a1 − M1 | raw (b) − M1 | dBSS M1−a1 | dBSS M1−b |
|---|---|---|---|---|---|---|---|
| 8 | 0.1225 | 0.1494 | 0.1286 | +0.0268 | +0.0060 | +0.0901 | +0.0100 |
| 10 | 0.0855 | 0.0941 | 0.0897 | +0.0086 | +0.0042 | +0.0366 | +0.0196 |
| 11 | 0.0631 | 0.0627 | 0.0732 | −0.0004 | +0.0101 | −0.0015 | +0.0445 |
| 12 | 0.2121 | 0.1699 | 0.1666 | −0.0422 | −0.0455 | −0.4246 | −0.3915 |
| 15 | 0.0703 | 0.0653 | 0.0745 | −0.0050 | +0.0041 | −0.0226 | +0.0173 |
| **mean** | 0.1107 | 0.1083 | 0.1065 | **−0.0024** (SD 0.0254) | **−0.0042** (SD 0.0232) | **−0.0644** (SD 0.2059) | **−0.0600** (SD 0.1857) |

Per drug, inside each cluster (raw a1 − M1 / raw (b) − M1): cluster 8 gen +0.0205/+0.0212, tob −0.0304/−0.0274, amk +0.0904/+0.0243; cluster 10 gen +0.0221/−0.0008, tob −0.0297/+0.0049, amk +0.0334/+0.0086; cluster 11 gen +0.0029/+0.0118, tob −0.0194/−0.0021, amk +0.0152/+0.0205; cluster 12 gen −0.0030/−0.0162, tob −0.0190/−0.0351, amk −0.1048/−0.0853; cluster 15 gen −0.0038/+0.0056, tob −0.0106/−0.0031, amk −0.0005/+0.0099.

Drug-level (clusters eligible on all that drug's primary vectors; exploratory):

| drug | clusters | raw a1 − M1 | raw (b) − M1 | dBSS M1−a1 | dBSS M1−b | clusters with M1 Brier worse than a1 |
|---|---|---|---|---|---|---|
| gentamicin | 8 | +0.0061 | +0.0070 | +0.0247 | +0.0285 | 4 of 8 |
| tobramycin | 7 | −0.0216 | −0.0104 | −0.1021 | −0.0492 | 7 of 7 |
| amikacin | 5 | +0.0067 | −0.0044 | −0.1193 | −0.1377 | 2 of 5 |

Plain reading: in raw Brier units M1 is about 0.002 to 0.004 worse on average, and the dBSS scale magnifies that, mostly through cluster 12 amikacin (BS_ref 0.088). On amikacin, raw Brier slightly favours M1 over a1 (+0.0067) while dBSS goes the other way (−0.1193): the sign depends on the scaling. **The locked metric is dBSS; the raw numbers are context, not a re-scored claim.** Tobramycin is worse for M1 under both scales.

## 2a. Amikacin S ≤ 4 audit (vector t = 8; descriptive)

**Item 1 recap:** 874 of 1,682 held-out amikacin rows (52.0%) straddle 8 mg/L (Neon's 32.6% was a dev-856 figure). Undecidable share by cluster: 8: 86.6%, 6: 75%, 7/13: 64%, 11: 57%, 14: 53%, 15: 48%, 10: 29%, 12: 7.6%. By platform: bd_phoenix 64.9% undecidable (1,315 rows); vitek, vitek_2, phoenix 0%; unknown 8.5%.

**Item 3, sharp bounds on mean BS(M1) − BS(comparator)** over free completions of straddlers (negative favours M1; plan formulas; width check |(hi − lo) − width| < 1e-12):

| cluster | N | straddling | vs a1: [lower, upper] | vs (b): [lower, upper] |
|---|---|---|---|---|
| 8 | 604 | 523 | [−0.308, +0.202] | [−0.210, +0.164] |
| 10 | 58 | 17 | **[−0.052, −0.017]** | [−0.146, +0.068] |
| 11 | 99 | 56 | [−0.068, +0.112] | [−0.218, +0.268] |
| 12 | 476 | 36 | **[+0.062, +0.088]** | **[+0.083, +0.122]** |
| 13 | 81 | 52 | **[+0.008, +0.060]** | [−0.120, +0.341] |
| 15 | 233 | 112 | [−0.013, +0.071] | [−0.164, +0.221] |
| pooled, all 9 | 1,682 | 874 | [−0.102, +0.122] | [−0.116, +0.181] |
| pooled, primary 5 | 1,470 | 744 | [−0.115, +0.130] | [−0.106, +0.163] |

(Clusters 6, 7, 14 in the CSV.) Only cluster 10 has M1 better than a1 under every completion; clusters 12 and 13 have M1 worse under every completion. Pooled, the bounds include zero by a wide margin: the straddling rows could make M1 either better or worse.

**Item 4, resolving stratum** (named platforms with ≥ 90% decidable training rows): vitek, vitek_2, phoenix in every fold (bd_phoenix 35% decidable; "unknown" was 91.5% but is not a platform under D5). Only clusters 12 (35 rows, 25 positive) and 15 (47 rows, 10 positive) pass 10/10. Cluster 12: AUROC M1 0.936 vs a1 0.952; Brier 0.117 vs 0.085. Cluster 15: AUROC 0.854 vs 0.826; Brier 0.080 vs 0.074. Small strata; a1 has the lower Brier in both.

**Item 5, approximate AUROC sweep bounds** (all-S, all-not-S, threshold sweeps on M1's and a1's scores; not proven sharp): pooled over 9 clusters, AUROC M1 0.841 to 0.960, a1 0.835 to 0.963, **dAUROC (M1 − a1) −0.027 to +0.020**. Cluster 8: −0.233 to +0.163; cluster 12: −0.024 to +0.002; cluster 10: +0.002 to +0.081.

## 2b. Reference (c) and committee (a) (descriptive; primary set, §5 averaging)

| contrast | mean dAUROC | mean dBSS | mean raw Brier (comparator − M1) |
|---|---|---|---|
| M1 vs committee (a), current vectors | −0.0019 (SD 0.0113) | −0.0696 (SD 0.2132) | −0.0049 |
| M1 vs reference (c), current vectors | +0.0007 (SD 0.0118) | −0.0705 (SD 0.1344) | −0.0094 |
| committee (a) vs a1, current vectors | +0.0146 | +0.0052 | |
| M1 vs (a), old-CLSI vectors (16/16/64) | +0.0008 | −0.0006 | −0.0046 |
| M1 vs (c), old-CLSI vectors | +0.0114 | +0.3400 | +0.0297 |

Per cluster vs (c), current: dBSS 8 +0.035, 10 −0.047, 11 −0.015, 12 −0.305, 15 −0.021. Vector means over eligible clusters: (c) Brier is lower than M1's on gentamicin 4 (0.078 vs 0.077: about equal), tobramycin 4 (0.082 vs 0.099), tobramycin 8 (0.089 vs 0.114) and amikacin 16 (0.104 vs 0.112).

**Recorded labels vs MIC labels** (all 2,259 genomes with both; descriptive):

| drug | t | n | agreement | recorded R but MIC < t | recorded S but MIC ≥ t |
|---|---|---|---|---|---|
| gentamicin | 4 / 8 / 16 | 1,838 / 1,843 / 1,843 | 0.959 / 0.946 / 0.922 | 0 / 99 / 144 | 76 / 0 / 0 |
| tobramycin | 4 / 8 / 16 | 1,619 / 1,621 / 1,618 | 0.996 / 0.988 / 0.797 | 0 / 20 / 328 | 7 / 0 / 0 |
| amikacin | 16 / 64 | 1,663 / 1,679 | 0.970 / 0.825 | 0 / 293 | 50 / 0 |

Plain reading: in this deposit the recorded SIR labels already sit close to the **current** breakpoints (95% to 99.6% agreement), not the old CLSI ones. So "stale recorded labels fail at current breakpoints" is **not supported**: (c) is a strong reference at current breakpoints and beats M1 on Brier. M1 beats (c) only at the old-CLSI cut-offs, where (c)'s labels do not match (partly by construction, as §4 says).

## 2c. Platform and ST tables (descriptive)

- Decidability is ≥ 99% on every platform for the 5 primary vectors (unknown platform 91.9% at amikacin 16). It differs only for the amikacin 8 audit (bd_phoenix 35%).
- Platform-stratified (pooled over clusters): on bd_phoenix (1,315 rows), M1's Brier is lowest at gentamicin 4 (0.094 vs a1 0.118) and highest at tobramycin 4 (0.170 vs 0.131). On unknown platform, M1 is worse than a1 at gentamicin and amikacin 16 (0.203 vs 0.162).
- Per-ST (≥ 20 decidable rows): **ST258** (cluster 12) drives the cluster-12 result: amikacin 16, 373 of 402 positive, Brier M1 0.285 vs a1 0.166 vs (b) 0.189, mean (p − y) for M1 −0.446. ST307 (cluster 8), amikacin 16: 46 of 572 positive, M1 0.099 vs a1 0.190. Tobramycin 8: ST258 M1 0.205 vs a1 0.151; ST307 M1 0.203 vs a1 0.213.
- Panel bound × cluster Cramér's V: gentamicin 0.219, tobramycin 0.256, amikacin 0.312 (censoring pattern is linked to cluster).

## 3. Post-hoc exploratory diagnostic (outside v7 claims)

Murphy (1973) decomposition, 10 equal-width bins (within-bin residual ≤ 0.004). "Oracle" recalibration uses held-out labels and is a diagnostic only, never a model.

| set | arm | BS | REL | RES | UNC | mean p − obs | oracle slope | BS after oracle intercept shift |
|---|---|---|---|---|---|---|---|---|
| tobramycin 4, 7 clusters pooled | M1 | 0.158 | 0.040 | 0.104 | 0.223 | +0.063 | 0.92 | 0.151 |
| | a1 | 0.127 | 0.011 | 0.107 | | +0.012 | 0.93 | 0.128 |
| | (b) | 0.133 | 0.026 | 0.114 | | +0.088 | 1.48 | 0.117 |
| tobramycin 8, 7 clusters pooled | M1 | 0.163 | 0.027 | 0.088 | 0.228 | −0.056 | 0.83 | 0.164 |
| | a1 | 0.148 | 0.014 | 0.091 | | −0.004 | 0.90 | 0.148 |
| | (b) | 0.146 | 0.030 | 0.113 | | −0.136 | 1.37 | 0.127 |
| amikacin 16, cluster 12 | M1 | 0.272 | 0.186 | 0.024 | 0.112 | −0.413 | 0.97 | 0.083 |
| | a1 | 0.168 | 0.093 | 0.038 | | −0.262 | 1.12 | 0.082 |
| | (b) | 0.187 | 0.125 | 0.048 | | −0.295 | 1.08 | 0.073 |

**Cluster 12 amikacin looks like location / prevalence shift.** All three arms under-predict (observed 0.871; M1 mean p 0.459, a1 0.610, (b) 0.577). M1's slope is about 1, and an intercept shift alone would bring every arm to about 0.08. M1 moved far above the training prevalence (0.098) but not far enough; its resolution is also lower (0.024 vs 0.038). The reported MICs in cluster 12 are mostly high (32: 211, > 32: 97, > 64: 40, 16: 47) with a small low group (about 54 rows ≤ 8); that is not enough to call the distribution bimodal. Raw Brier difference vs a1 −0.1048 (dBSS −1.1851); with the held-out climatology reference Neon suggested (0.710), it would be −0.148 (Neon wrote −0.146).

**Tobramycin looks like a shape / scale problem.** M1's loss is in reliability (0.040 vs 0.011 at t = 4), not resolution (0.104 vs 0.107). M1 over-predicts at 4 mg/L (+0.063) and under-predicts at 8 mg/L (−0.056), although observed prevalence is almost the same at both (0.665, 0.648). So M1's predicted CDF drops too much between 4 and 8, which one location and one global sigma (normal 2.0, the grid edge, in 5 of 9 folds) produce. An intercept shift recovers only a small part of the gap at t = 4 (0.158 → 0.151 vs a1 0.127). Only 26 of 1,621 reported tobramycin values are exactly 4 mg/L; most are ≤ 2 (396 at "≤ 2") or ≥ 8 (308 at 8, 591 at "> 8"). That pattern **suggests** a gap between a low and a high group, but most of that mass is censored at panel limits, so a bimodal latent distribution is not shown. Cluster 12 tobramycin also shows a shared location shift (mean p − obs for M1 −0.17 at t = 4, −0.32 at t = 8; a1 and (b) shifted too).

## 4. Cross-check against saved LOCO numbers

All recomputed values match the saved files (max |difference| ≤ 2e-16): primary-set mean dAUROC M1−a1 +0.0127, dBSS M1−a1 −0.0644, dBSS M1−b −0.0600; cluster 12 amikacin t = 16: 400/459 positive, π̂_train 0.0980, BS_ref 0.0884, BS M1 0.2724, a1 0.1676, (b) 0.1871, dBSS M1−a1 −1.1851. No disagreement with any saved number. Neon round 28 cross-check: raw gaps −0.104 / −0.085 confirmed; held-out climatology Brier 0.710 confirmed (dBSS on it −0.148, Neon −0.146); the 32.6% straddle figure is dev-856 (LOCO: 52.0%); "old labels fail" is **not** supported at current breakpoints (§2b); cluster 12's +0.058 AUROC is a 3-drug mean (amikacin alone M1 0.873 vs a1 0.859 vs (b) 0.890, so −0.017 vs (b); gentamicin −0.067).

## Does anything honestly support a positive result?

**No.** Claims A and B are not tested and cannot be. Descriptively:
- Ranking: M1 is close to every comparator (a1 +0.013, committee (a) −0.002, reference (c) +0.001, AUROC). Close, not better.
- Probabilities: M1 is worse than a1, (b), (a) and (c) on the locked dBSS scale, and slightly worse in raw Brier too (−0.002 to −0.009). Tobramycin is worse in 7 of 7 clusters on both scales.
- The amikacin audit bounds include zero; the resolving stratum is tiny and favours a1 on Brier.
- The things that look favourable (raw amikacin Brier vs a1 +0.0067; the 4-cluster mean without cluster 12; M1 vs (c) at old CLSI) are either a different scaling, a post-hoc subset, or partly by construction. None can be reported as a positive result.

What the diagnostics do give is a concrete, exploratory reason to try a model with free cut-points (tobramycin shape), and a warning that a clone-level prevalence shift (cluster 12 / ST258) hits all arms. A positive result would need the v8 route (`v7/v8_design_note.md`): a new model frozen on these 2,259 genomes and tested on external genomes, which needs the user's OK before any download.
