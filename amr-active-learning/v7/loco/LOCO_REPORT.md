# PLAN v7.0 leave-one-cluster-out (LOCO) run, §3 to §5: report

Run on 3 Dec 2026 (IST). Eligibility table saved 14:06:58 IST, before any LOCO model was fitted. Primary models ran 14:14:07 to 14:16:21 IST. Descriptive drugs ran 14:17:52 to 14:20:24 IST, after the primary results were saved. This is a **pre-registered internal development result** (§0). It is not confirmatory and not a clinical validation. Every number below is an association between genome features and measured MICs in this deposit. None of it shows cause.

## Headline

- **G' = 5** clusters are eligible on all 5 primary vectors: clusters 8, 10, 11, 12 and 15. The plan's floor is 6.
- By §3 and stop rule S2, **no formal test of claim A or claim B was run, and neither claim is made.** No p-value, confidence interval or Holm step was computed for claim A or B. The corrected-t and genome-weighted jackknife-t sensitivities were not run either, because each one re-runs Holm on those tests.
- So claims A and B are neither passed nor failed. They are **not tested**. What follows is descriptive only.

## Eligibility (saved first: `eligibility_table.csv`, `eligibility_summary.json`)

The rule: a (cluster, vector) pair is eligible if the held-out cluster has at least 10 positive and at least 10 negative decidable rows.

| cluster (genomes) | gentamicin 4 | gentamicin 8 | tobramycin 4 | tobramycin 8 | amikacin 16 | in primary set |
|---|---|---|---|---|---|---|
| 8 (610) | yes | yes | yes | yes | yes | yes |
| 12 (576) | yes | yes | yes | yes | yes | yes |
| 15 (425) | yes | yes | yes | yes | yes | yes |
| 11 (217) | yes | yes | yes | yes | yes | yes |
| 14 (112) | yes | yes | yes | yes | no: 7 positives | no |
| 13 (96) | yes | yes | yes | yes | no: 6 positives | no |
| 10 (77) | yes | yes | yes | yes | yes | yes |
| 7 (77) | yes | yes | no: 5 negatives | no: 5 negatives | no: 9 positives | no |
| 6 (69) | no: 7 pos / 7 neg | no: 7 pos / 7 neg | no: 1 negative | no: 1 negative | no: 0 positives | no |

Eligible clusters per vector: gentamicin 4: 8; gentamicin 8: 8; tobramycin 4: 7; tobramycin 8: 7; amikacin 16: 5. Amikacin 16 is what limits the set. Every genome was still scored out-of-cluster, and every training pool used all 8 other clusters, eligible or not.

## Descriptive cluster-level results (primary set, G' = 5; no test)

How each cluster's number is built: take the per-vector difference, average it within each drug, then average over the 3 drugs. Positive numbers favour M1. Values are rounded to 4 decimals; the exact values are in `loco_results_primary.json`.

| cluster | dAUROC (M1 − a1) | dBSS (M1 − a1) | dBSS (M1 − b) |
|---|---|---|---|
| 8 | −0.0079 | +0.0901 | +0.0100 |
| 10 | +0.0227 | +0.0366 | +0.0196 |
| 11 | −0.0088 | −0.0015 | +0.0445 |
| 12 | +0.0584 | −0.4246 | −0.3915 |
| 15 | −0.0009 | −0.0226 | +0.0173 |
| **mean (equal weights)** | **+0.0127** (SD 0.0285) | **−0.0644** (SD 0.2059) | **−0.0600** (SD 0.1857) |
| genome-weighted mean | +0.0148 | −0.1033 | −0.1054 |

How these compare with the plan's margins (description only, no test):
- No cluster has dAUROC (M1 − a1) at or below −0.02.
- One cluster (12) has dBSS (M1 − a1) at or below −0.03.
- One cluster (12) has dBSS (M1 − b) at or below 0.

### Per drug, inside each primary cluster

| cluster | dAUROC M1−a1: gen / tob / amk | dBSS M1−a1: gen / tob / amk | dBSS M1−b: gen / tob / amk |
|---|---|---|---|
| 8 | −0.0003 / −0.0085 / −0.0148 | +0.0826 / −0.1784 / +0.3662 | +0.0861 / −0.1545 / +0.0984 |
| 10 | +0.0155 / +0.0020 / +0.0507 | +0.0900 / −0.1350 / +0.1548 | −0.0036 / +0.0224 / +0.0400 |
| 11 | −0.0106 / −0.0184 / +0.0026 | +0.0118 / −0.0863 / +0.0700 | +0.0482 / −0.0093 / +0.0945 |
| 12 | −0.0668 / +0.2282 / +0.0137 | −0.0119 / −0.0768 / −1.1851 | −0.0663 / −0.1429 / −0.9652 |
| 15 | −0.0102 / −0.0087 / +0.0161 | −0.0160 / −0.0495 / −0.0024 | +0.0228 / −0.0145 / +0.0436 |

What this shows, described rather than tested:
- **Ranking (AUROC):** M1 and a1 are close in most cells. The large outliers are in cluster 12: tobramycin +0.2282, where a1's AUROC is 0.670 / 0.658, and gentamicin −0.0668.
- **Brier, M1 vs a1:** M1's Brier is worse than a1's on **tobramycin in all 7 tobramycin-eligible clusters** (drug-level mean −0.1021). On gentamicin, M1 is better on average (+0.0247 over 8 clusters).
- **Cluster 12, amikacin:** held-out prevalence at t = 16 is 400 of 459 (87%), but training prevalence is 9.8%. M1 Brier is 0.272, a1 0.168, (b) 0.187. Because BS_ref = 0.098 × 0.902 = 0.088 is small, this difference becomes −1.185 in dBSS units. Cluster 12 alone pulls the dBSS means negative.

## Exploratory sets (descriptive only, labelled exploratory per §3)

- **Partial-drug set** (8 clusters with at least one eligible primary vector): mean dAUROC (M1 − a1) +0.0086, dBSS (M1 − a1) −0.0498, dBSS (M1 − b) −0.0296.
- **Drug-level sets:**

| drug | clusters | dAUROC M1−a1 | dBSS M1−a1 | dBSS M1−b |
|---|---|---|---|---|
| gentamicin | 8 | −0.0085 | +0.0247 | +0.0285 |
| tobramycin | 7 | +0.0282 | −0.1021 | −0.0492 |
| amikacin | 5 | +0.0137 | −0.1193 | −0.1377 |

- **Primary set without cluster 15** (4 clusters): dAUROC +0.0161, dBSS (M1 − a1) −0.0748, dBSS (M1 − b) −0.0793.
- **Pooled out-of-fold over all 9 clusters** (a different estimand; delete-one-cluster jackknife SE in brackets). AUROC is on p; this is the D4 bug fix, and the original version is kept.

| vector | AUROC M1 / a1 / b | Brier M1 / a1 / b | dAUROC M1−a1 [jk SE] | Brier a1 − M1 [jk SE] |
|---|---|---|---|---|
| gentamicin 4 | 0.9220 / 0.8951 / 0.9095 | 0.1073 / 0.1217 / 0.1158 | +0.0269 [0.0384] | +0.0144 [0.0112] |
| gentamicin 8 | 0.9416 / 0.9505 / 0.9346 | 0.0718 / 0.0709 / 0.0758 | −0.0089 [0.0112] | −0.0009 [0.0052] |
| tobramycin 4 | 0.8625 / 0.8725 / 0.9089 | 0.1535 / 0.1236 / 0.1290 | −0.0100 [0.0336] | −0.0299 [0.0251] |
| tobramycin 8 | 0.8584 / 0.8555 / 0.8991 | 0.1586 / 0.1438 / 0.1421 | +0.0029 [0.0276] | −0.0148 [0.0161] |
| amikacin 16 | 0.8450 / 0.8507 / 0.8390 | 0.1309 / 0.1371 / 0.1207 | −0.0057 [0.0376] | +0.0062 [0.0603] |

- **"NI uninformative" flag** (pooled a1 AUROC < 0.60 or BSS ≤ 0): not raised for any primary vector.

## Secondary arms (descriptive; cluster-level means over the primary set)

| contrast | dAUROC | dBSS |
|---|---|---|
| M1 mean-p vs a1 | +0.0129 | −0.0638 |
| M1 vs (b-N), normal F | −0.0053 | −0.0527 |
| M1 vs (b-stated) | +0.0011 | −0.0261 |
| M1-cal vs a1 | +0.0054 | −0.1708 |
| M1-lin vs a1 | −0.0117 | −0.1363 |
| M1-cal vs (b-cal) | −0.0033 | −0.0809 |
| (b) vs a1 | +0.0180 | −0.0044 |

- **M1-cal (isotonic recalibration on inner out-of-fold predictions) made Brier worse, not better.** The worst case is cluster 8, at −0.656. The inner folds that pair different clusters have very different MIC distributions (for example, inner amikacin prevalence was 0.85 in fold (12, 6) and 0.09 in fold (14, 13)), so a calibrator fitted across them does not carry over to a new cluster. I checked that this is not a code error: the inner-fold AUROCs are 0.77 to 0.98, and the held-out T distribution sits where the calibrator maps to high probabilities.
- **Pooled calibration slope over the 5 primary vectors and all clusters:** M1 0.925 (intercept +0.105), a1 0.979, (b) 1.204, M1-cal 0.523, M1-lin 0.841.
- **Held-out interval log-likelihood, M1 minus the intercept-only null** (nats per genome, pooled): gentamicin +0.560, tobramycin +0.281, amikacin +0.470.

## Descriptive drugs (outside Holm; M1, a1, (b) only; run after the primary results were saved)

`per_cluster_vector_scores_descriptive.csv`, `loco_results_descriptive.json`. Means are over eligible clusters.

| vector | eligible clusters | dAUROC M1−a1 | dBSS M1−a1 | dBSS M1−b |
|---|---|---|---|---|
| pip-tazo 16 | 8 | −0.0119 | −0.0368 | +0.1192 |
| pip-tazo 32 | 8 | +0.0173 | +0.0224 | +0.0307 |
| meropenem 4 | 7 | −0.0082 | +0.0235 | −0.0320 |
| imipenem 4 | 6 | −0.0098 | −0.2421 | −0.1935 |
| cefepime 16 | 8 | +0.0008 | −0.0207 | +0.0735 |
| gentamicin 16 (old CLSI) | 8 | −0.0255 | −0.0062 | +0.1077 |
| tobramycin 16 (old CLSI) | 8 | +0.0045 | −0.0390 | +0.1045 |
| amikacin 64 (old CLSI) | 2 | +0.0370 | +0.4674 | +0.6600 |
| amikacin 8 (audit, S ≤ 4) | 5 | +0.0242 | +0.0295 | +0.2267 |

- Pooled a1 for amikacin 64 has AUROC 0.529 and BSS −0.134, so the "NI uninformative" flag is raised there.
- Cefepime: M1's held-out interval log-likelihood is below the null (−0.018 nats per genome), and its pooled AUROC is 0.593.
- The amikacin audit's bound items (3 to 5) were not run (D3.10).

## Caveats

1. **G' = 5 is below the floor**, so no inference is possible on claims A and B. The cluster-level SDs (dBSS about 0.19 to 0.21) are far above what the §6 power table assumed (0.02 to 0.05). That is driven mainly by cluster 12.
2. **Dev already showed M1's Brier worse than a1's on 4 of 5 vectors** (§7 table (iv)). LOCO is consistent with that for tobramycin, where M1 is worse in every eligible cluster, but not for gentamicin.
3. **Amikacin sigma sat at the grid edge (2.0) in all 5 dev folds.** In LOCO, amikacin chose logistic 1.0 in 5 folds, 1.5 in 3 and 2.0 in 1 (held-out cluster 15). Tobramycin chose **normal 2.0, the grid edge, in 5 of 9 folds**. Gentamicin chose logistic 1.0 in all 9. The grid was not changed.
4. **Rounds near the 500 cap:** M1 was at 450 or more in 10 of 27 fits (exactly 500 in 2), and a1 in 20 of 45 (exactly 500 in 6). The cap is frozen, and some fits may be under-boosted.
5. **dBSS uses BS_ref from training prevalence**, so a cluster whose prevalence differs a lot from training (cluster 12, amikacin) gets a large dBSS from a moderate Brier gap.
6. Clusters are not random draws, and training sets overlap (7 of 8 clusters shared). With about 9 clusters, any interval would be approximate (§0).
7. Cluster 15 is a heterogeneous remainder cluster, kept as one unit.
8. Not run in this pass (D3.10): committee (a), reference (c), M1-E, SLV-12 and Yu-clade partitions (Yu-clade needs clade_k, which was not read), platform and ST tables, RPS, sign-flip randomisation (no claim test exists to support).

## Integrity checks

- The locked plan's sha256 is unchanged, `dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be`. It is asserted at the start of `run_loco.py` and re-checked after the run. The cluster list hash `893a239b…` and the objective hash `1e84eacb…` are also unchanged.
- **No clade_k column, T' label or sealed outer label was read.** The metadata was read with `usecols` = genome_id, antibiotic, measurement_sign, measurement_value, measurement_unit, laboratory_typing_method. The metadata file has no clade_k column. The SIR, resistant_phenotype and criterion columns were not loaded.
- **No dev-856 genome is in LOCO training or scoring.** Only the 2,259 cluster-list genomes are loaded as rows, with 0 overlap with the 777 dev genomes (asserted in `prep_loco.py`). Dev was not refit. The only thing reused from dev is the §7 vocabulary (D3.1), which is the column names only.
- Nothing was tuned on a held-out cluster. The inner folds use only the 8 training clusters, with the §4 pairing.
- Peak RSS for the process tree was 1.14 GiB (primary) and 1.12 GiB (descriptive). That is under S4's 2.5 GiB, and arms and seeds were not changed.
- Deviations: D3 (implementation choices; written before any LOCO result) and D4 (pooled-AUROC bug fix; both versions kept), in `v7/DEVIATIONS.md`. The first primary run was stopped because of BLAS thread oversubscription before any output (D3.14).

## Files

`eligibility_table.csv`, `eligibility_summary.json`, `S2_NOTE.md`, `claims_AB_results.json`, `per_cluster_scores_primary_set.csv`, `per_cluster_vector_scores_primary.csv`, `per_cluster_vector_scores_descriptive.csv`, `loco_results_primary.json` (and `_ORIGINAL_pooled_auc_on_scores.json`), `loco_results_descriptive.json`, `results_primary/` and `results_descriptive/` (held-out predictions, selections, BS_ref, run logs), and scripts `prep_loco.py`, `eligibility.py`, `run_loco.py`, `evaluate_loco.py`.
