# Study G development result

Label: post-hoc-informed internal validation after Study F.

No causal or clinical claim is made. The sealed outer labels were not opened. No target fold was used to choose a rung, a threshold, or a feature.

## Gate 0

All Gate 0 checks passed. No tolerance was changed. `Gate0_tolerance_LOCK.md` was not in the handoff, so its sha256 was not verified; the printed plan §3 tolerances were used.

| Check | Result | Decision |
|---|---|---|
| G0-a agreement | 0.997168816269129 of 54041 isolates | Pass (≥ 0.99) |
| G0-a recall of PREDICTIONS R | 0.9876276512175962 of 10184 | Pass (≥ 0.97) |
| G0-a confusion | R/R 10058, R/not-R 27, not-R/R 126, not-R/not-R 43830 | |
| G0-b sensitivity | 0.8018927444794953 | Pass (inside 0.65–0.85) |
| G0-b specificity | 0.9267470371883939 | Pass (inside 0.80–0.97) |
| G0-c routed rows | 56312 of 56312 | Pass |
| G0-d floor | same sensitivity, 0.8018927444794953 | Pass (≥ 0.20) |
| G0-e | 78 gnomonicus R entries, 0 unexplained | Pass |
| G0-f | frozen Study F feature hashes match A43 | Pass |

ethA `del_<fraction>` rows are truncating Stage-2 features. They do not set a Stage-1 resistant call. Upstream indels are the promoter-class feature and do not set a Stage-1 call either.

## Cohort

F-included n and R match plan §4.1 on every lineage (L1 598/127, L2 4112/627, L3 836/52, L4 5768/779). The 24 L2–L4 isolates with a catalogue prediction of F are the plan's excluded F isolates (7 R and 17 S). After that exclusion the pooled L2–L4 cohort is 1451 R and 9241 S, the same counts as plan §4.1.

Rule-negative resistant counts are not the same as the v1 table: L2–L4 catalogue-F excluded, 278 versus 270. That is 8 isolates, 3.0% of 270. Membership of the cohort matches. The difference is the Stage-1 call. The fit was not stopped, because n and R differ by 0%.

## Rung

Leave-one-source-lineage-out McClish pAUC, specificity window [0.859, 1], site-cluster SE with B = 500, seed 20261114. Simplest rung within 1 SE of the best.

| Target | Selected | Best | Selected inner pAUC |
|---|---|---|---|
| L2 | B2 | B2 | 0.6351767170952388 |
| L3 | B3 | B6 | 0.6924085493790731 |
| L4 | B3 | B6 | 0.6346980841425028 |

## G1

Fail. The sensitivity leg clears its margin and the specificity leg does not.

- Pooled Δsens 0.07029634734665746, 95% interval [0.03781798686640678, 0.13043753788504975]. Lower bound 0.0378 > 0.01.
- Pooled Δspec -0.04469213288605123, 95% interval [-0.08498622151177297, -0.030773876525844613]. Lower bound -0.0850 is not greater than -0.03.
- Intersection-union bootstrap p = 0.9784.
- Source spend is 0.015 in each fold. Rescued resistant isolates: L2 92, L3 5, L4 5.
- Site-cluster bootstrap B = 5000, seed 20261114, refitting features, the model, and the threshold. Failures: 0 of 5000. Resamples with fewer than 3 distinct sites in a target lineage: 14. Those replicates were counted, not dropped.
- The wild-cluster interval uses Webb's six-point weights ±sqrt(1/2), ±1, ±sqrt(3/2), each with probability 1/6, on the point-estimate calls, B = 500. It is not the primary interval. 274 of 500 draws had a non-positive weight total and were not used. The resulting interval is unstable.

## G2a and G2b

Not tested. The fixed sequence tests G2a only after G1 passes, and G2b only after G2a passes.

## Falsification

| Check | Result |
|---|---|
| FC1 | Pass. Rare synonymous ethA AUROC point 0.4946960567462436, interval [0.4889935142790118, 0.5001501442409608], which includes 0.5. Selected-rung minus synonymous ΔAUROC lower bound 0.08418869641356261 > 0. |
| FC2 | Pass. Within RIF-resistant rule-negatives, AUROC interval [0.5098240824583622, 0.7963023039658944]. Rescue Δsens point 0.05514705882352944 > 0 at the matched spend. |
| FC3 | Pass. Singleton-allele AUROC interval [0.5531170502469968, 0.8145914514269891]. |
| FC4 | Fail. pyseer is not installed and no genome-wide genotype principal components were available, so they were not invented. The logistic fallback with lineage, sublineage, site, and plate did not converge, so no pooled odds ratio is reported. The lineage-specific burden coefficients did converge and were positive: L2 1.4033798661542056, L3 1.5797473473572468, L4 2.9512040900571757. |

## Claim

Plan §11 row for a failed G1: Null: "No rescue gain at the pre-set margins."

## Provenance

Plan tag `studyG-plan` is `fce8a1994789a8e34cee7aab8dcced64144c656a`. Seed 20261114. Logistic regression, L2, C = 1.0. RSA is FreeSASA 2.2.1 divided by the Tien 2013 Table 1 theoretical scale. This file was written at UTC 2026-11-14T11:30:28.455747+00:00.
