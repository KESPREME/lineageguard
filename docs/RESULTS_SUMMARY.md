# Results summary

Every number below is copied from a report in this repository. The source file is named beside each table. All results are development-stage associations. None is a clinical validation. Items that the source marks UNVERIFIED are marked the same way here.

## LineageGuard TB

Source: `lineageguard-tb/paper/FACTS.md`, `lineageguard-tb/Results_Chapter.md`, `lineageguard-tb/paper/evidence/`.

| Study | Outcome | Numbers |
|---|---|---|
| A, zero-label edit, RIF and INH | Not tested. Headroom veto fired. | Median oracle gain RIF 0.001134, INH 0.002474, against delta 0.005 |
| B, 50-label editor | Not tested. Headroom veto fired. | RIF 0.000896, INH 0.002646, against delta 0.005 |
| C, source-only methods | Gate G0 failed. No method run. | Median target-trained ceiling RIF 0.000682, INH 0.003584 |
| Stage 6, other drugs, ETH | Fail | Brier ceiling median 0.0038508437001524287 against delta 0.005316659573926244 |
| D, LLM editor against equal-label baselines, EMB, k = 50 | Practical equivalence, no benefit | Mean difference (frozen head minus editor) 0.000057392070197206936, 95% interval [-0.000060455497010789976, 0.00017251326933924284]. No-edit kept on 66 of 80 draws. |
| Stage 8, exploratory confirmation, fold L4 | No arm beats the strongest baseline by delta | Strongest baseline Brier 0.09537617479397312. Brier(frozen head) minus Brier(L2-SP) mean 0.00175653897422684, 95% interval over seeds [0.0006781778044548822, 0.0028849943420790032]. `beats_delta` is false. |
| E, ordinal MIC model, EMB | Primary passed (SECONDARY source, re-check before citing) | RPS -15.0%, Brier-type score 0.09268 to 0.07877 |
| E2, E against a fair two-parameter refit, EMB | Fail (SECONDARY source) | Ratio 0.11, lower bound 0.049 against pre-set 0.05 |
| F, ETH discrimination, post-audit rerun | Primary failed, 0 passes | AUROC +0.04570117984383437, AUPRC +0.029861500767750293, sensitivity -0.02384291725105192 |

### Study G, ETH rescue, leave-one-lineage-out

Source: `lineageguard-tb/paper/FACTS.md` section 3.

| Item | Value |
|---|---|
| Gate 0, agreement with CRyPTIC PREDICTIONS | 0.997168816269129 of 54,041 isolates |
| G1 verdict | Fail |
| Pooled sensitivity change | +0.07029634734665746, 95% [0.03781798686640678, 0.13043753788504975] |
| Pooled specificity change | -0.04469213288605123, 95% [-0.08498622151177297, -0.030773876525844613] |
| Rescued resistant isolates | 102 of 1,451 |
| Rescued susceptible isolates | 413 of 9,241 |
| Lineage 2 false rescues | 366 of the 413 |
| Of those 366, ethA S266R | 163 |
| FC4 inside Study G | Fail (pyseer not installed, fallback did not converge) |

### Study H and the genotyping bridges

| Item | Value |
|---|---|
| Rule freeze | Amendment A45, tau -0.22517993338392062 |
| FC4, pyseer LMM and Firth logit | Pass (association only) |
| Bridge 1, 100 isolates | Fail. G1 1,593 of 1,608 (99.07%), G2 98 of 100. |
| Bridge 2, one-shot | Fail on G5 only |
| Bridge 2 G1 | 1,633 of 1,640 (0.99573), pass |
| Bridge 2 G2 | 144 of 145 (0.9931), pass |
| Bridge 2 G3 | 98 of 98, pass |
| Bridge 2 G4 | 15 of 15, pass |
| Bridge 2 G5, runs passing QC | 98 of 105 (0.93333), required at least 98%. Fail. |
| External test | Not run. Study H is exploratory. |

## AMR active learning

### Headroom screens

| Plan | Locked | Result |
|---|---|---|
| v5, E. coli | n/a | No pair passed. Closest was ciprofloxacin, augmented gap 0.172, with the within-clade gap 0.081 below the 0.10 rule. Source: `amr-active-learning/pilot_v5/MILESTONE_1.md`. |
| v5.1, K. pneumoniae and S. aureus | 26 Nov 2026, 02:31:47 IST | 0 of 11 screenable pairs passed. No pilot run. Source: `amr-active-learning/pilot_v51/REPORT_v51.md`. |
| v6.0, AMRFinderPlus features | 2 Dec 2026, 19:13:03 IST | 1 pair passed (below the stop rule of 3). Closed null. No AL evaluation run. Source: `amr-active-learning/v6/screen_v60.json`. |

### Plan v7 leave-one-cluster-out

Source: `amr-active-learning/v7/loco/LOCO_REPORT.md`.

- Eligible clusters on all 5 primary vectors: 5 (clusters 8, 10, 11, 12, 15). The floor is 6.
- Stop rule S2 applied. No formal test of claim A or claim B was run. Both are not tested.
- Locked sha256 was unchanged before and after the run.

Descriptive cluster-level means over the primary set (positive favours M1):

| Contrast | dAUROC | dBSS |
|---|---|---|
| M1 minus a1 | +0.0127 (SD 0.0285) | -0.0644 (SD 0.2059) |
| M1 minus b | not reported in this table | -0.0600 (SD 0.1857) |

Cluster 12 amikacin at 16 mg/L: held-out prevalence 400 of 459, training prevalence 9.8%. M1 Brier 0.272, a1 0.168, b 0.187. This one cluster pulls the dBSS means negative.

Pooled out-of-fold AUROC and Brier over all 9 clusters, M1 / a1 / b:

| Vector | AUROC | Brier |
|---|---|---|
| gentamicin 4 | 0.9220 / 0.8951 / 0.9095 | 0.1073 / 0.1217 / 0.1158 |
| gentamicin 8 | 0.9416 / 0.9505 / 0.9346 | 0.0718 / 0.0709 / 0.0758 |
| tobramycin 4 | 0.8625 / 0.8725 / 0.9089 | 0.1535 / 0.1236 / 0.1290 |
| tobramycin 8 | 0.8584 / 0.8555 / 0.8991 | 0.1586 / 0.1438 / 0.1421 |
| amikacin 16 | 0.8450 / 0.8507 / 0.8390 | 0.1309 / 0.1371 / 0.1207 |

Close-out report (`amr-active-learning/v7/loco/next_steps/NEXT_STEPS_REPORT.md`): no honest positive result. M1 is close to the comparators on ranking and worse on probabilities. Tobramycin is worse in 7 of 7 clusters.

### v8 exploratory work

Source: `amr-active-learning/v7/v8_candidate_plan.md`, `amr-active-learning/v7/v8_route_after_neon30.md`. Eight variants were tried after all held-out labels had been seen. None is a test.

- cs-sel (boosted multinomial over the MIC grid with censored likelihood) roughly matches committee (a) and fixes the tobramycin shape. The source calls it not novel and not a massive gain.
- stack50 (fixed 50/50 average of cs-sel and a1) gains +0.0033 raw Brier against a1. The source calls this the size expected from averaging two models.
- The proportional-odds model failed (-0.021 against a1). Every label-shift EM variant failed.
- Cluster 12 amikacin is not fixed. Mean p is 0.475 against 0.871 observed for cs-sel.
- Variant 9, few-label intercept simulation: at k = 10 labels per cluster, a1 Brier falls from 0.108 to 0.088. This is standard model updating. Novelty is UNVERIFIED and no search was done.
- Pan-genome and SNP scan: lineage markers only. It does not transfer.
- Status: no result is both novel and confirmatory.

## Trading desk

Source: `trading-desk/audit/phase0-completion.json`, `trading-desk/procurement/TRI_VALIDATION.md`.

- Phase 0 status: `INCOMPLETE_BLOCKED`. No ledger, no tests run.
- NIFTY 50 TRI and NTR validation: 28 files, 6,805 unique sessions from 1999-06-30 to 2026-11-06, 0 parse failures, 0 duplicate dates. The data files are not in this repository.
- Phase 1A to 1C.0 results are UNVERIFIED until `cloud/quant-desk/` is imported.
