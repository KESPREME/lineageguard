# Study H Part 1

Label: post-hoc-informed internal validation after Study F, for the Study G re-analyses. FC4 is post-hoc-informed development after Studies F and G.

No causal or clinical claim. The sealed outer labels were not opened. No external read was downloaded and no external phenotype was read.

## A1. Study G sensitivity analyses, reported late

Source: `outputs/studyH/O0/G_sensitivity.csv`. Seed 20261114. Site-cluster bootstrap B = 5000, failures 0. The selected rungs stay L2 B2, L3 B3, L4 B3. These rows do not replace the Study G primary.

| Analysis | Pooled Δsens (95% interval) | Pooled Δspec (95% interval) |
|---|---|---|
| s = 0.01 | 0.05444521019986215 [0.02241176093094891, 0.10370385984635566] | -0.029866897521913183 [-0.05901059138603923, -0.0214046567342336] |
| s = 0.02 | 0.08270158511371473 [0.04859609181151613, 0.15678356712581598] | -0.062114489773833936 [-0.10813001059082356, -0.04107998271742876] |
| Target-quantile, s = 0.015 | 0.01447277739490005 [0.008053534931450352, 0.035773840467435515] | -0.012336327237311928 [-0.014285851490038918, -0.009855550282683671] |
| Expected-value tie credit, s = 0.015 | 0.06955458696091277 [0.036172155881644935, 0.1309124775765031] | -0.04608356738745345 [-0.08702044298125965, -0.03131594218378215] |

Per-fold τ, tie probabilities, and rescued counts are in the same CSV. Applied to the original G1 margins, the specificity lower bound stays at or below -0.03 for s = 0.01, s = 0.02, and the expected-value credit. The target-quantile sensitivity lower bound is 0.00805, which is not above 0.01. Study G's primary result remains the recorded fail.

## A2. L2 isolate audit

The frozen B2 refit reproduced the Study G counts: τ = -1.465804547432286, tie probability 0.573397435897436, 92 resistant and 366 susceptible rescues.

τ equals the score of an isolate whose only B2 feature is one rare non-synonymous ethA allele. That hypothesis holds. Of the 366 susceptible rescues, 284 are on that tied tier and 82 are above τ. Markers among the 366: S266R 163, A381P 23, P334A 21, N345K 0. Strata of the 366: marker only 181, marker plus another ethA allele 26, non-marker missense only 105, LoF or promoter 54, other 0. inhA/fabG1 is not a B2 feature. Eight of the 366 also carry an inhA or fabG1 non-synonymous allele.

## A3. FC4

Pass. Rule-negatives 9,281 (L1 487, L2 3,256, L3 755, L4 4,783), of which 300 are resistant (30, 146, 22, 102).

The non-indel key count is 396,949, and 10,337 of them fall in the 0.5–99.5% window. The alignment dropped 125 keys that share a gene position with another windowed allele, leaving 10,212, then 64 AMR-locus keys, leaving 10,148 core sites. PC1–20 explain 0.8198694093568258 of that matrix; PC1 explains 0.3441951484343854. FastTree 2.1.11, command `FastTree -nt -gtr`. The cohort has 11,289 isolates, under 12,000, so no subsample was used.

Fitch m = 1 and c ≥ 10 flags one allele, N345K. S266R has 374 carriers and 9 origins. A381P has 204 carriers and 2 origins. P334A has 41 carriers and 5 origins. The kNN rule (k = 20, median neighbour frequency ≥ 0.5) flags seven alleles, including those four. The FC4 mask is the Fitch rule. S266R stays in the masked exposure.

Masked exposure (i), any convergent uncatalogued ethA non-synonymous allele:

| Model | Stratum | β | SE | One-sided p |
|---|---|---|---|---|
| pyseer 1.3.11 LMM | pooled | 0.16711861988518448 | 0.00733918896235647 | 0.0 |
| Firth logit, PC1–20 and site | pooled | 2.5035549096948744 | 0.1447641913682419 | 0.0 |
| pyseer LMM | L2 | 0.1970786420573408 | 0.013126158714762514 | 0.0 |
| Firth | L2 | 2.7202575976623344 | 0.23538564792754782 | 0.0 |
| pyseer LMM | L4 | 0.13821131609235954 | 0.008889300132820634 | 0.0 |
| Firth | L4 | 2.875406241077184 | 0.2513221392869869 | 0.0 |

Both pooled slopes are positive with one-sided p below 0.025, and the L2 and L4 slopes are positive. The recorded one-sided p of 0.0 is the normal-tail value at these z statistics.

Exposure (ii), the BLOSUM62 sum, has a negative slope. Masked and unmasked BLOSUM fits match because N345K, the only Fitch-restricted allele, has BLOSUM62 score 0. This exposure is not part of the pass rule. It is not a logistic score trained on the ethionamide label.
