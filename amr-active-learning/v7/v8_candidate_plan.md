# LineageGuard v8: candidate plan (NOT locked, NOT a test; exploratory development on the 2,259 genomes only)

Written 3 Dec 2026, ~18:05 IST, by Grok Bot. Locked PLAN v7.0 (sha256 dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be) is unchanged. Every LOCO number below is **exploratory development**. All 9 clusters' held-out labels had been seen before any v8 model was designed, and 8 v8 variants were tried (`v8_dev/PROTOTYPE_PRESPEC.md`, with addenda A and B written after results). None of it is a confirmatory test. No external data was downloaded. No clade_k, T' or sealed outer label was read, apart from one accidental `head` print of a single genome's split value (573.12900 → clade_3), logged in `v8_dev/DATA_ACCESS_LOG.md` and not used.

## 1. Honest status
- **cs-sel** is a boosted multinomial over the reported MIC grid, fitted with the censored (set-valued) interval likelihood, with depth and rounds chosen by inner-fold breakpoint Brier on training clusters. Against the other arms (primary set 8, 10, 11, 12, 15; raw Brier as comparator minus model, positive favours cs-sel):

  | comparator | raw Brier | dAUROC (cs-sel − comparator) |
  |---|---|---|
  | a1 | +0.0018 | |
  | fair (b) | +0.000006 (tie) | |
  | committee (a) | −0.0006 | −0.0046 |
  | M1 | +0.0042 | |

  - Tobramycin: +0.0034 vs a1; +0.025 vs M1, better in 7 of 7 clusters.
  - Predicted mass at exactly 4 mg/L: 0.019 vs 0.017 observed (M1 0.137).
  - Coherence: 0% of genomes have P(≥8) > P(≥4), against 28% for a1 and the committee on tobramycin (18% and 17% on gentamicin).
  - **It roughly matches committee (a) and fixes the tobramycin shape. It is not a novel method and not a massive gain.** It was chosen post hoc.
- **Not fixed:**
  - Amikacin overall: cs-sel −0.003 vs a1, −0.007 vs (a), −0.014 vs (b).
  - Cluster 12 amikacin: mean p 0.475 against 0.871 observed (a1 0.610).
- **Failed:**
  - Proportional-odds model with free cut-points: −0.021 vs a1.
  - Every label-shift EM variant (Saerens 2002): cluster 12 goes to p = 1 and other clusters get much worse, so the assumption that p(x | y) is fixed fails across lineages.
- **stack50** (fixed 50/50 average of cs-sel and a1, then a monotone rearrangement; 8th variant): +0.0033 vs a1, +0.0009 vs (a), +0.0015 vs (b). But dAUROC vs (a) is −0.0086, amikacin is −0.0032 vs (a), and cluster 12 mean p is 0.542. These are small gains of the kind expected from averaging two models, not novelty.

## 2. Mechanisms found (exploratory; `v8_dev/d2_*`, `d2b_*`)
- **Tobramycin:** the gap is a fixed-scale shape error. 0.029 of the 0.031 Brier gap at t = 4 is in genomes without the main modifying genes or methylases. In that group the observed rate is 0.20, M1 predicts 0.37 and a1 0.25.
- **Cluster 12 amikacin:** −0.0995 of the −0.151 M1 − a1 gap comes from aac(6')-Ib carriers. In the training clusters they are 22.7% R, mostly reported "≤8"; in cluster 12 they are 92.9% R. 89 cluster-12 genomes without these genes are 78.7% R. Part of the shift cannot be explained by these features: **cluster 12 may be unbeatable without target-cluster labels or new features.**
- **Label provenance:** the Yu `SIR` column is a row-wise binary re-reading of the MIC. EUCAST rows use EUCAST breakpoints with recorded I counted as R. CLSI rows use old CLSI R with I counted as S. `resistant_phenotype` matches old CLSI at 98–99.8%. Reference (c) therefore has a mixed-standard label (`v8_dev/d1*.json`). Who did the re-reading is UNVERIFIED; the README points to BV-BRC AMRMetadataReview_2021.

## 3. Prior art (none of these components can be called novel)
| component | prior art (checked by search unless marked) |
|---|---|
| boosted interval-censored cumulative-link / transformation models | Hothorn 2020, Stat Comput 30:141–152, doi 10.1007/s11222-019-09870-4 |
| partial proportional odds | Peterson & Harrell 1990, Appl Stat 39:205–217 |
| location-scale cumulative odds | Cox 1995, Stat Med 14:1191–1203, doi 10.1002/sim.4780141105; McCullagh 1980 (cited by Neon r29) |
| ordinal / generalized-ordered MIC regression | review PMC7459578 |
| interval-censored MIC mixture models (wild type vs non-wild type) | Jaspers et al. 2013, CSDA, doi 10.1016/j.csda.2013.01.024; Stat Med 2014, doi 10.1002/sim.5939 |
| softmax over discrete bins with censoring | Lee et al. 2018, DeepHit, AAAI, doi 10.1609/aaai.v32i1.11842 |
| learning from set-valued labels | partial-label learning literature (no specific paper checked; UNVERIFIED) |
| label-shift EM, bias-corrected calibration, BBSE | Saerens et al. 2002, Neural Comput 14:21–41; Alexandari et al. 2020, ICML (PMLR v119); Lipton et al. 2018, ICML |
| non-crossing rearrangement | Chernozhukov, Fernández-Val & Galichon 2010, Econometrica (from memory; UNVERIFIED this pass) |
| censored-likelihood GBM for Klebsiella MIC | Shuaibu, Zenodo 10.5281/zenodo.23279194 |
| re-reading MICs at revised breakpoints; keeping MICs so breakpoints can be revisited | EUCAST WGS subcommittee 2025 update (CMI, 2026; seen in search snippet only); mSphere 2026, doi 10.1128/msphere.00647-26 (seen in search snippet only) |

**Novelty verdict.** The evaluation design (one coherent censored model, read at several revised breakpoints, under lineage hold-out) is at most an application novelty, and the idea of re-reading predicted MICs at revised breakpoints is already recommended in the field. Treat its novelty as **UNVERIFIED, probably weak**. The two candidates with the best chance of being an honest new contribution are methodological and evidential, not a new model:
1. **Label-standard provenance:** a widely reused public benchmark label (Yu `SIR`) mixes EUCAST and CLSI rows and treats I differently by standard. This affects every "recorded label" comparator. Novelty UNVERIFIED: search for prior reports on this deposit is needed.
2. **Partial identification of benchmark metrics under straddling MICs:** 52% of held-out amikacin rows straddle the S ≤ 4 breakpoint. The sharp Brier bounds and AUROC sweep bounds include zero. Manski-type bounds exist in general; their use for AMR benchmark metrics is UNVERIFIED.

## 4. Candidate modelling directions for the remaining gaps (untested)
1. **Calibration fitted only inside training clusters.** Leave-one-training-cluster-out out-of-fold predictions, then a cell-level or threshold-level map. This addresses miscalibration, not cluster 12.
2. **Lineage-heterogeneous scale / mixture:** a censored softmax with a two-component wild-type / non-wild-type mixture per genotype group (in the spirit of Jaspers et al., but conditioned on the genome). Prior art for the genome-conditioned version is UNVERIFIED.
3. **Partial proportional odds across dilutions:** threshold-specific effects for aac(6')-Ib only.
4. **A coherent stack whose weight is chosen on inner folds** (not fixed at 0.5).
5. **Cluster 12:** no label-free method tried works. Honest options: (i) report it as an unidentifiable shift; (ii) a few-label adaptation design (k target labels per new lineage, chosen by active learning), which is the old LineageGuard-AL idea and needs its own pre-registration.

## 5. Exploratory protocol (2,259 genomes only)
- Same 398 features, v7 paired inner folds, LightGBM settings and seeds.
- Every new choice is written down before the run. Variants are counted (8 so far). All variants are reported.
- Raw Brier and AUROC vs a1, (b), committee (a) and M1; primary set plus drug-level sets.
- Internal go/no-go bar (Neon r29; post hoc, so it is not a test): tobramycin ≥ −0.003 vs a1; within −0.002 raw Brier and −0.005 dAUROC of (a); beat (b).
- A v8.0 lock (frozen artifact hashes) and **user approval** are required before any external genomes are used.
