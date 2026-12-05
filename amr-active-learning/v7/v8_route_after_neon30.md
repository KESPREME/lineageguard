# v8 route after Neon round 30 (exploratory; not a test)

Written 3 Dec 2026, ~18:20 IST, by Grok Bot. Locked PLAN v7.0 is unchanged (sha256 dadd26ef…13be). No external data was downloaded. No clade_k, T' or sealed label was read. The one earlier slip, a `head` call that printed the split value "clade_3" for genome 573.12900, is logged in `v8_dev/DATA_ACCESS_LOG.md`. Neon's proposed committee-parity gate (cs-sel-comm vs a rearranged committee) was **not run**, as instructed. **There is still no positive result that is both novel and confirmatory.**

## 1. Citation check (web search, 3 Dec 2026)
| Neon citation | status |
|---|---|
| Hyun et al. 2023, Nat Commun 14:7690, doi 10.1038/s41467-023-43549-9 | **Verified.** It derives SIR labels that are internally consistent per species, drug and standard from PATRIC MICs. That supports "mixing standards is a known pitfall". |
| VanOeffelen et al. 2021, Brief Bioinform, doi 10.1093/bib/bbab313 | **Verified** (BV-BRC AMR collection paper). Neon's link to AMRMetadataReview_2021 and its `breakpoint_def` column is plausible but UNVERIFIED in the paper text. |
| Samuelsen, López-Causapé, Aarestrup et al. 2026, CMI 32:S1–S34, doi 10.1016/j.cmi.2026.05.012 | **Verified** (EUCAST WGS subcommittee 2025 update). |
| Elseifi, Rogers, Ferraro & Boucher 2026, mSphere, doi 10.1128/msphere.00647-26 | **Verified** (review). |
| Yu, Wheeler & Barquist 2025, PLoS Biol 23(12):e3003539, doi 10.1371/journal.pbio.3003539 | **Verified** (the source of our deposit). |
| Manski 1990, AER 80(2):319–323 | **Verified.** |
| Kallus, Mao & Zhou 2022, Manage Sci 68(3):1959–1981, doi 10.1287/mnsc.2020.3850 | **Verified.** Sharp partial-identification sets for fairness disparities. |
| Coston, Rambachan & Chouldechova 2021, ICML (PMLR 139) | **Verified exists, but Neon mis-describes it.** It handles selective labels by extrapolation under unconfoundedness, not by worst-case bounds. Do not cite it as bounds prior art. |
| Chernozhukov, Fernández-Val & Galichon 2010, Econometrica 78(3):1093–1125, doi 10.3982/ECTA7880 | **Verified.** |
| mSphere 9(3):e00789-23, doi 10.1128/msphere.00789-23 (2024) | **Paper verified; Neon's description is wrong in two ways.** (i) It is from Tolmasky's AAC(6')-Ib work; Neon's "Reyes-Lamothe group" is UNVERIFIED, and the first author is UNVERIFIED. (ii) It is an *E. coli* study of enzyme **molecules per cell**, not gene copies: amikacin IC50 is linear up to about 10,000 molecules per cell, then plateaus. It does not show that genomic gene copy number drives Kp MICs. |
| Dwork et al. 2015, Science 349:636–638 (reusable holdout) | Not re-checked this pass (UNVERIFIED here; widely known). |
| Aselstyne 2026 bioRxiv (named by Neon as something to check) | UNVERIFIED; not found or checked. |

## 2. Is cluster 12 unidentifiable from the 398 presence/absence features? (`v8_dev/results_round2/fewlabel_and_checks.txt`)
- **No exact match:** none of the 459 decidable cluster-12 amikacin genomes has a 398-unit feature vector that also occurs in the training clusters. So cluster 12 is pure extrapolation; the claim "same X, different Y" cannot be tested directly.
- **Same gene, different rate:**
  - aac(6')-Ib carriers with a single AMRFinder hit are 20.7% R in training (n = 392) and 91.6% R in cluster 12 (n = 320).
  - Carriers with ≥ 2 hits are rare: 3.2% of training carriers, 3.9% of cluster-12 carriers. Gene multiplicity in the assemblies cannot explain the shift.
  - 89 AME-negative cluster-12 genomes are 78.7% R.
- **Verdict:** Neon is right in substance. A label-free model on these features has no information that maps cluster-12 genotypes to their 87% resistance rate. The shift is consistent with background biology not in the features, or with lab and panel batch effects. "Unidentifiable" is the right word for label-free re-estimation. For *any* model it is a strong but reasonable reading, not a proof.

## 3. Where Neon contradicts earlier rounds
- **Round 29** guessed that the Yu SIR held "reinterpreted/post-2023" labels. It is actually a mixed EUCAST / old-CLSI re-reading, and round 30 now states that correctly.
- **Round 29** proposed a free-cut-point cumulative-link model as the primary model. Our po arm failed (−0.021 vs a1). Round 30 calls cut-point families "dead ends". This is consistent with our data, but it is a reversal.
- **Round 29** hypothesised a slope flattened toward 0.5. Round 30 explicitly retracts it.
- **Round 30** says "training-only calibration already failed with M1-cal". That refers to v7's isotonic M1-cal secondary; I did not re-check those numbers this pass.
- **Round 30** still proposes one more gate while saying "stop". As instructed, it was not run.

## 4. Richer features already on this computer (inventory only; nothing fitted)
- `pilot_v51/cache_kp/pan_matrix.npy`: 3,205 Kp genomes × 14,349 retained genes (73,561 total).
- `data/mendeley_kp/gene_presence_absence.Rtab.gz`: the Yu pan-genome, 73,561 genes × 3,205 genomes.
- `pilot_v51/cache_kp/snp_matrix.npy` and `data/mendeley_kp/Klebsiella_pneumoniae.vcf.gz`: SNP / core variants. These include porin and regulator variation that the 398 AMRFinderPlus units lack.
- **Not available:** Kp read depth or assemblies (the only assemblies on disk are 7 *E. coli*), so no copy-number features.
- Fitting any of these on the same LOCO would be another refit on an exhausted holdout. Design only; this needs a fresh evaluation set.

## 5. Few-label lineage adaptation: a cheap simulation, run under written rule Addendum C (`v8_dev/PROTOTYPE_PRESPEC.md`; variant 9)
**Rule:**
- For each held-out cluster and primary vector, draw k genomes at random (labels are not looked at to choose them). 200 draws.
- Fit one logit intercept shift by MAP with a N(0, 1) prior, using only those k labels.
- Score on the remaining genomes of that cluster.
- The arms (a1, committee (a), cs-sel) were not refitted; saved held-out probabilities were used.

**Primary set, mean Brier on the remaining genomes:**

| k labels per cluster per vector | a1 unadapted → adapted | committee (a) | cs-sel | cluster 12 amikacin: a → adapted | cluster 12 amikacin: cs-sel → adapted |
|---|---|---|---|---|---|
| 5 | 0.108 → 0.093 | 0.106 → 0.092 | 0.106 → 0.091 | 0.175 → 0.116 | 0.248 → 0.133 |
| 10 | 0.108 → 0.088 | 0.106 → 0.089 | 0.107 → 0.087 | 0.175 → 0.100 | 0.248 → 0.108 |
| 20 | 0.108 → 0.085 | 0.106 → 0.086 | 0.107 → 0.084 | 0.175 → 0.088 | 0.248 → 0.092 |

- **Size of the gain:** with k = 10, Brier falls by about 0.018 (about 17%). The gain is concentrated in clusters 8 (+0.055) and 12 (+0.047). Clusters 10, 11 and 15 change by −0.001 to 0, a negligible cost.
- **After adaptation, cs-sel is the best arm:** adapted (a) minus adapted cs-sel is +0.0014 to +0.0017 raw Brier. It is coherent, and it closes most of the cluster-12 gap (observed 0.871).
- **Caveats:**
  - Exploratory. All held-out labels had already been seen in v7/v8; this is the 9th variant.
  - **Labels were drawn per vector, not per genome.** A real design would share one MIC per genome across a drug's vectors, which means fewer labels in practice. This should be re-run per genome.
  - No AUROC is reported. An intercept shift leaves AUROC unchanged within a cluster.
  - Missing controls: a constant k-label prevalence predictor, and any active (non-random) selection.
- **Novelty:** recalibration-in-the-large from a small target sample is established clinical-prediction "model updating" (for example Janssen et al. 2008, J Clin Epidemiol, "updating methods…"; from memory, UNVERIFIED this pass; Steyerberg's textbook). Its use per lineage for genomic AMR, with a coherent censored MIC model and a label budget per new clone, is **novelty UNVERIFIED**: no search was done yet.

## 6. The methods-paper route
- **Yu SIR audit:** a positive, **specific** benchmark-integrity finding about a 2025 PLoS Biol deposit (EUCAST rows with I→R mixed with old-CLSI rows with I→S). The general pitfall is known (Hyun 2023; EUCAST 2026; Elseifi 2026), so this is a correction or Matters Arising, not a methods innovation.
- **Sharp Brier bounds for straddling amikacin:** the bound theory is known (Manski 1990; Kallus 2022 for ML metrics). Applying it to breakpoint-revision straddling in AMR benchmarking is novelty UNVERIFIED, and its result is **negative**: the comparison is unidentifiable on 52% of rows. The AUROC bounds are not sharp.
- **Verdict:** honest and publishable as an evaluation / audit paper. It is mainly a negative methods finding, not "massive improvement".

## 7. Recommended next route
**Few-label lineage adaptation with a coherent censored MIC model (the original LineageGuard idea), pre-registered for fresh data.** Reasons:
1. It is the only route that has shown a large, mechanism-consistent gain on the two open gaps: cluster 12 amikacin 0.248 → about 0.108 with k = 10 for cs-sel, and amikacin overall.
2. It fits Neon's diagnosis: label-free information is exhausted; target labels are required.
3. The plausible contribution is a **label-budget curve per new lineage**, with coherent read-outs at any breakpoint, plus the audit and bounds findings as supporting methods sections.

Before any claim:
- (a) Re-run the simulation with draws per genome (MIC shared across a drug's vectors), plus a constant-prevalence control and one pre-declared active-selection rule (for example uncertainty-weighted). Keep this a design check on the 2,259 and label it as the 10th variant.
- (b) Run a literature check on lineage-level few-label recalibration in AMR genomics.
- (c) Write PLAN v8.0: frozen artifacts, the label budget k, the selection rule, and endpoints (raw Brier on the non-adaptation genomes), tested on external lineages. External genomes need **user approval** before any download.

## Update: variant 10 (Addendum D) and novelty check — exploratory, no p-values
Output: v8_dev/results_round2/fewlabel_v10.txt / .csv; script v8_dev/fewlabel_v10.py. Labels per genome (one MIC per drug shared across its vectors), scored on remaining genomes only, 200 random seeds; uncertainty rule pre-declared in Addendum D (|p_cs-sel−0.5| mean over vectors, same set for all arms).

Primary set (8,10,11,12,15), v7 averaging, raw Brier, random k genomes:
| k | cs-sel 0→adapted | (a) 0→adapted | a1 0→adapted | prevalence-only |
|---|---|---|---|---|
| 5 | 0.1064→0.0905 | 0.1057→0.0918 | 0.1081→0.0923 | 0.2127 |
| 10 | 0.1064→0.0866 | 0.1058→0.0883 | 0.1082→0.0882 | 0.2001 |
| 20 | 0.1066→0.0838 | 0.1061→0.0854 | 0.1086→0.0847 | 0.1922 |
Cluster 12 amikacin, random: k=5 cs-sel 0.248→0.134, (a) 0.117, a1 0.118, prevalence 0.133; k=10 0.110 / 0.102 / 0.105 / prev 0.123; k=20 0.092 / 0.088 / 0.092 / prev 0.117.
Uncertainty rule (scores on a different, easier remaining set, so compare gains, not levels): primary-set cs-sel gain k=5 0.0151 (random 0.0159), k=10 0.0177 (random 0.0198), k=20 0.0204 (random 0.0228). Cluster 12 amikacin worse than random (k=10 0.133 vs 0.110).

Reading:
- Per-genome counting: the gain is unchanged from variant 9 (k=10 cs-sel 0.0866 vs 0.0869). Survives.
- Prevalence-only control: overall it is far worse (~0.20), so the gain is not "just prevalence" on the primary set. On cluster 12 amikacin it is not: at k=5 the constant matches adapted cs-sel (0.133 vs 0.134); at k=10–20 adapted models beat it by only 0.01–0.03. Most of the c12 gain is recovering the cluster's resistance rate.
- Active (uncertainty) selection does not beat random; it is worse on c12.
- Model ordering after adaptation: cs-sel beats (a) by ~0.0015–0.0017 on the primary set, loses on c12 amikacin. Gains vs unadapted are similar across all three models, so the improvement comes from the adaptation step, not from cs-sel.
- Clusters 11 and 15 do not gain (−0.0002 to −0.014); 8, 10 and 12 carry it.

Novelty verdict (literature, 2026-12-03):
- VERIFIED: Janssen, Moons, Kalkman, Grobbee, Vergouwe, J Clin Epidemiol 2008;61:76–86 (doi 10.1016/j.jclinepi.2007.04.018): simple recalibration on a new sample improves calibration as much as revision; established clinical model-updating.
- VERIFIED exists (Crossref; read abstract only, authors not checked): "Cross-Population Transfer and Post-hoc Recalibration of Genome-Based Ciprofloxacin Resistance Prediction in E. coli", Preprints.org 2026, doi 10.20944/preprints202610.1038.v1: local recalibration of a genomic AMR model over a range of target sample sizes, ridge-penalized. This is direct prior art for few-label recalibration of genomic AMR in a new population (geography, not lineage).
- VERIFIED exists (Crossref; abstract only): "Unlabeled Spectral Shift Informs Target-Label Acquisition Strategy Selection for Cross-Site MALDI-TOF AMR Prediction", Antibiotics 2026;15(11):1068, doi 10.3390/antibiotics15111068: label-budget curves (20/30/50 target labels) and acquisition policies for AMR across sites; small, fragile gains from selective acquisition.
- UNVERIFIED (not found): per-lineage (LOCO cluster) few-label adaptation of a coherent interval-censored MIC model with genome-counted budgets.
Verdict: the route is NOT novel in substance. Few-label recalibration and AMR label-budget curves are both published; ours differs only in unit (lineage cluster) and model (censored MIC). The gain is large but it is standard recalibration-in-the-large, model-agnostic, and on c12 mostly prevalence. Still no positive novel result.

## Mechanism diagnostic: pan-genome and SNP content behind cluster-12 amikacin (Addendum E; exploratory; no predictor built)
Rule written before looking (PROTOTYPE_PRESPEC.md Addendum E). Script v8_dev/d3_mechanism_scan.py; outputs v8_dev/d3_mechanism_scan.json and d3_{pan,snp}_{ameneg,single,single_b}.csv. Files used: full Roary Rtab (73,561 genes), full VCF (134,332 sites variable in these genomes), raw AMRFinderPlus TSVs, metadata_checkm.csv with usecols limited (no split/clade column read; Rtab and VCF have none). Max-|d| permutation threshold (1,000 perms) per set; lineage guard as pre-declared.

Counts (amikacin, decidable at 16): AME-negative cluster-12 R 70, S 19 (78.7% R); training AME-negative S 372, R 10. aac(6')-Ib single-hit, other AMEs allowed (the 20.7% vs 91.6% definition): cluster-12 R 303, S 27; training S 311, R 84.

Result:
- Many genes pass the permutation threshold (1,293 pan-genome genes for AME-negative), because cluster 12 is ST258 (69/70 AME-negative R) and training AME-negative S is mostly ST307. These are lineage markers. SNPs: no site passes both the permutation threshold and the within-training guard; top SNPs are absent in training (fB = 0) and split cluster 12 into a sub-lineage (37–45% of c12 S carry them vs 84–93% of c12 R).
- Strongest within-cluster-12 hit: Roary group_20573, annotated "Beta-lactamase OXA-18", on a plasmid backbone (co-occurs with Tn3 transposase, tra, repA, mer genes). AME-negative c12: carriers 57/58 R (98%) vs non-carriers 13/31 (42%); within BD Phoenix/2017 only 98% vs 56%. AMRFinderPlus reports a blaOXA with INTERNAL_STOP in 69/89 of these genomes (filtered out by the v7 parser by design); likely a truncated Tn1331/pKpQIL-type blaOXA-9 remnant. Plausible reading: a plasmid/transposon background that may carry an aminoglycoside determinant AMRFinderPlus misses (only 2/89 have a PARTIALX aac(6')-Ib).
- It does NOT transfer: training AME-negative genomes with the blaOXA internal-stop are 0/66 R; with group_20573, 1/8 R. In training aac(6')-Ib single-hit carriers it does rise R (group_20573: 68% of 19 vs 19%; blaOXA stop: 50% of 20 vs 20%), but the c12 aac(6')-Ib carriers are 86–97% R with or without it. No feature explains the 20.7% vs 91.6% gap.
- Batch/study effect is strong and cannot be separated: c12 AME-negative R are 59/70 BD Phoenix, CLSI 2017; c12 AME-negative S are 8/19 Phoenix 2017 (rest NA, Vitek 2, 2012). Training single-hit carriers are mostly reported "<=8" while c12 carriers are reported 16–32. Within-c12 associations track platform/year and an ST258 sub-lineage. Source field is empty, so study cannot be tested directly.
Verdict: nothing found separates the groups in a way that transfers from training to cluster 12. The best within-c12 hit is a plasmid marker confounded with platform and sub-lineage. Exploratory only; not used in any predictor.

Literature (2026-12-03):
- VERIFIED: Nguyen et al., Sci Rep 2018, "Developing an in silico minimum inhibitory concentration panel test for Klebsiella pneumoniae" (doi 10.1038/s41598-017-18972-w): whole-genome 10-mer XGBoost MIC model for 1,668 Kp genomes incl. amikacin (BD Phoenix), explicitly to use non-AMR genomic content; amikacin VME 30%.
- VERIFIED exists (PMC7568433), authors not checked: "Interpreting k-mer-based signatures for antibiotic resistance prediction" (GigaScience 2020): Kp k-mer models drop >10 points bACC for amikacin on a test panel with different ST mix (ST258/ST307).
- VERIFIED exists (iScience 2024, S2589-0042(24)01848-0): PanKA, pan-genome presence/absence plus core-gene variants for AMR prediction.
Novelty: using pan-genome/SNP/k-mer content beyond known genes for Kp aminoglycoside MIC is published, and its failure across lineages is also published. Not novel. Still no positive novel result.
