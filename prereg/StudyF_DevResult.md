# Study F development result

Post-audit rerun on the same development data. `sealed_files_opened` is false in `outputs/stage11/ETH.json`, `outputs/stage11/CFZ.json`, and `outputs/stage11/BDQ.json`. No file under `data/sealed` was opened. No outer prediction was written. Freeze 1 is not tagged. This pooled L2+L3+L4 result is a development result. It is not a sealed confirmation. It is not a clinical claim. Association is not causation.

The design was fixed in `prereg/StudyF_Plan.md` and `config/studyf.yaml` and tagged `studyF-plan` at `380c841100ae8320b56173faade998cef2f9da6b` before any Study F fit. The pre-audit development result is tag `studyF-dev` at `96d9606b9339a325d8ccc8bcc7f224810d184d8d`. Amendment A42 recorded the catalogue-match and indel-codon fixes before this rerun. The margins were not edited: sensitivity gain 0.03, AUROC gain 0.02, AUPRC gain 0.02. Ethionamide is the primary drug. Clofazimine is co-primary and uses the same margins. Bedaquiline is descriptive. A bedaquiline number is not an ethionamide or clofazimine success. L3 stays in the pool and is not judged alone.

Every post-audit metric below is copied from `outputs/stage11`. The before column is the figure printed in the `studyF-dev` result. The audit narrative is `prereg/StudyF_Audit.md`.

## Before and after

Same cohort, same margins, same de-leaked catalogue rule. The before column is the pre-audit logistic full-versus-B0 contrast. The after column is this rerun.

| Drug | | leaky sensitivity | B0 AUROC | full AUROC | Δsensitivity | ΔAUROC | ΔAUPRC | passes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ETH | before | 0.031556802244 | 0.841891680252 | 0.88396936064 | -0.0785413744741 | 0.042077680388 | 0.0183871913212 | 0 |
| ETH | after | 0.8113604488078542 | 0.8418916802517764 | 0.8875928600956108 | -0.02384291725105192 | 0.04570117984383437 | 0.029861500767750293 | 0 |
| CFZ | before | 0.0179948586118 | 0.448734917437 | 0.406813931541 | 0.0282776349614 | -0.0419209858959 | 0.0193159008462 | 0 |
| CFZ | after | 0.07455012853470437 | 0.4487349174367169 | 0.40243376409828846 | 0.02056555269922879 | -0.046301153338428436 | 0.020816147641061655 | 0 |
| BDQ | before | 0.0406504065041 | 0.519617496085 | 0.69694374746 | -0.162601626016 | 0.177326251375 | 0.00425860406846 | 0 |
| BDQ | after | 0.2601626016260163 | 0.5196174960848076 | 0.6789224608663997 | -0.17073170731707316 | 0.15930496478159217 | 0.005170370824444423 | 0 |

## Fixed choices

- Cohort: laboratory `BINARY_PHENOTYPE` from `data_build.labels.build_labels`, then `data_build.dedup.deduplicate`. The binary label is not replaced by an ECOFF call. ECOFF values stay the Stage 6 plate rule: ethionamide 4.0 mg/L, clofazimine 0.25 mg/L, bedaquiline 0.25 mg/L.
- Split: leave-one-lineage-out. For a target lineage the source is every other lineage, including L1. L1 is scored from L2+L3+L4 and is outside the primary pool. Each pooled isolate is scored once.
- De-leaked catalogue, inside each fold, source labels only: at least 5 source carriers after the allele-frequency and clade filters, one-sided Fisher exact p at most 0.05, and odds ratio greater than 1. An infinite odds ratio counts as enriched. PPV is reported and is not a second gate. The baseline is that set plus one indicator for any expert-gene truncating allele (ethionamide: ethA; clofazimine and bedaquiline: Rv0678 or pepQ). Nonsense, frameshift, and start loss are truncating.
- Clade filter, genotypes only: frequency at least 0.90 inside one source lineage or sublineage and at most 0.10 outside. The code also requires the group to contain at least 20 isolates (`CLADE_MIN_GROUP`). That minimum is a pre-fit implementation floor. It is not in the tagged plan text. It was not changed after a score.
- Forbidden features: katG, rpoB, any isoniazid phenotype, and lineage id. Candidate genes are the pre-listed sets. fabG1 coordinates come from `config/study.yaml` (start 1673440, end 1674183, strand +), length 248. The Stage 6 inventory marks the WHO sheet for fabG1 as UNVERIFIED.
- Distance-to-domain term: dropped. No functional-residue list was verified. B3 is BLOSUM62 only, from `features/blosum62.py`.
- Primary training target: the binary phenotype. The MIC comparison is a proportional-odds interval-censored logistic model, ranking score equal to the linear predictor. It has no success rule. LightGBM has no interval-censored objective in this run, so there is no MIC-supervised LightGBM.
- Hyperparameters, source only, 3-fold stratified inner CV, seed 20261114, criterion AUROC. Logistic C in {0.1, 1, 10}, L2 penalty, max_iter 200. LightGBM learning rate 0.05, 200 trees, num_leaves in {15, 31}, min_child_samples in {20, 50}. Tie-break: smallest C; then smaller num_leaves, then larger min_child_samples.
- Continuous columns are divided by the source standard deviation and are not centered. A source standard deviation below 1e-8 is set to 1. This scaling is a pre-fit implementation choice. It is not in the tagged plan text. Target rows are not used to compute it.
- Full model: within each fold and family, B4 versus B5 by mean source inner-CV AUROC. A tie, or a missing B4 score, selects B5. Target labels are not used for that choice. The JSON keys `primary_logistic_B5_vs_B0` and `lightgbm_B5_vs_B0` store the full model versus B0.
- On ethionamide the logistic full model is L2 B4, L3 B4, L4 B4, L1 B4.
- On clofazimine the logistic full model is L2 B4, L3 B4, L4 B5, L1 B4.
- On bedaquiline the logistic full model is L2 B5, L3 B4, L4 B5, L1 B4.
- Primary margins, the same for ethionamide and clofazimine: sensitivity gain at least 0.03, AUROC gain at least 0.02, AUPRC gain at least 0.02. The sensitivity rule also requires the site-resample 95% lower bound and the wild Rademacher 95% lower bound to be greater than 0. The AUROC and AUPRC rules require the site-resample 95% lower bound to be greater than 0. All three are required. The primary family is logistic. A LightGBM pass would not be an ethionamide success. These margins are not a clinical-utility threshold.
- Tier 2, logistic only, uncatalogued-non-truncating stratum: B5 versus B1, and B4 versus B2, each a ΔAUROC of at least 0.02 with a site-resample lower bound greater than 0. If B4 does not beat B2, the protein-model claim is dropped.
- Operating point for the pre-registered contrast: the lowest score whose specificity is at least the de-leaked rule's specificity on the same comparison rows. The bootstrap holds that threshold fixed. Very-major error is resistant isolates called susceptible, divided by all resistant isolates. Major error is the complementary rate among susceptible isolates. There is no abstention.
- Bootstrap: 2000 replicates, seed 20261114. Site key is lineage|site. A replicate with fewer than 5 positives or 5 negatives is skipped.
- ESM-2 `facebook/esm2_t12_35M_UR50D` is a protein model. It was used for masked-marginal log-likelihood ratios, alternate minus reference, with no phenotype in the score. Grok 4.7 is the only LLM editor. No other language model was called.
- Optional arms not fit: structure-smoothed ridge, empirical-Bayes residue prior, bivariate clofazimine-plus-bedaquiline ordinal model. The multiplicative gate was fit for clofazimine and bedaquiline and has no success rule.
- Calibration slope was named in the plan and was not computed. Brier score of the probabilities is stored on each rung.
- The rerun logs record sklearn `ConvergenceWarning` at the pre-specified `max_iter` of 200: 104 warning lines on ethionamide, 225 on clofazimine, 222 on bedaquiline. `max_iter` was not raised after those warnings.

## Cohort and strata

An isolate can sit in more than one stratum. `inha_fabg1_wild_type` is a co-primary stratum for ethionamide. On clofazimine and bedaquiline those two genes are not in the call set, so the count equals the lineage count and is not a tested stratum.

### ETH

Rows 11014. Stamp 2026-11-14T09:12:08.572531+00:00. ESM status `fit:facebook/esm2_t12_35M_UR50D:481`. Genes scored: ethA, ethR, fabG1, inhA, mshA. Protein-model claim: `dropped`. Grade 1+2 catalogue rows 84. Catalogue keys that match a cohort call 35.

| Lineage | n | R | S | uncatalogued-non-truncating | low-count shared | strictly unseen | inhA/fabG1 wild-type |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L1 | 570 | 122 | 448 | 188 | 3 | 195 | 464 |
| L2 | 3899 | 610 | 3289 | 2998 | 131 | 3119 | 3325 |
| L3 | 829 | 49 | 780 | 56 | 17 | 75 | 776 |
| L4 | 5716 | 767 | 4949 | 1417 | 201 | 1499 | 4974 |

| Fold | logistic full | LightGBM full | catalogued variants | clade markers | missing-codon weights | leaky carrier rate | rule specificity |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| L2 | B4 | B5 | 25 | 2 | 125 | 0.22133880482174917 | 0.9011857707509882 |
| L3 | B4 | B5 | 38 | 3 | 125 | 0.08202653799758745 | 0.9487179487179487 |
| L4 | B4 | B5 | 24 | 2 | 125 | 0.16060181945416374 | 0.9486765003030916 |
| L1 | B4 | B5 | 41 | 2 | 125 | 0.18070175438596492 | 0.9732142857142857 |

### CFZ

Rows 9807. Stamp 2026-11-14T09:23:45.861408+00:00. ESM status `fit:facebook/esm2_t12_35M_UR50D:725`. Genes scored: Rv0678, Rv1979c, atpE, mmpL5, mmpS5, pepQ. Protein-model claim: `kept`. Grade 1+2 catalogue rows 19. Catalogue keys that match a cohort call 9.

| Lineage | n | R | S | uncatalogued-non-truncating | low-count shared | strictly unseen | inhA/fabG1 wild-type |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L1 | 538 | 15 | 523 | 38 | 39 | 7 | 538 |
| L2 | 3653 | 198 | 3455 | 3115 | 25 | 3143 | 3653 |
| L3 | 681 | 35 | 646 | 122 | 26 | 137 | 681 |
| L4 | 4935 | 156 | 4779 | 524 | 80 | 678 | 4935 |

| Fold | logistic full | LightGBM full | catalogued variants | clade markers | missing-codon weights | leaky carrier rate | rule specificity |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| L2 | B4 | B5 | 3 | 4 | 0 | 0.011771147002463728 | 0.9945007235890014 |
| L3 | B4 | B5 | 5 | 4 | 0 | 0.010279001468428781 | 0.9922600619195047 |
| L4 | B5 | B5 | 4 | 1 | 0 | 0.01276595744680851 | 0.9891190625653903 |
| L1 | B4 | B5 | 6 | 2 | 0 | 0.0055762081784386614 | 0.07265774378585087 |

### BDQ

Rows 10643. Stamp 2026-11-14T09:35:47.409527+00:00. ESM status `fit:facebook/esm2_t12_35M_UR50D:744`. Genes scored: Rv0678, Rv1979c, atpE, mmpL5, mmpS5, pepQ. Protein-model claim: `kept`. Grade 1+2 catalogue rows 33. Catalogue keys that match a cohort call 16.

| Lineage | n | R | S | uncatalogued-non-truncating | low-count shared | strictly unseen | inhA/fabG1 wild-type |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L1 | 537 | 4 | 533 | 38 | 38 | 6 | 537 |
| L2 | 3902 | 59 | 3843 | 3303 | 30 | 3337 | 3902 |
| L3 | 761 | 25 | 736 | 131 | 22 | 147 | 761 |
| L4 | 5443 | 39 | 5404 | 564 | 49 | 746 | 5443 |

| Fold | logistic full | LightGBM full | catalogued variants | clade markers | missing-codon weights | leaky carrier rate | rule specificity |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| L2 | B5 | B5 | 4 | 3 | 0 | 0.016401845207585853 | 0.990111891751236 |
| L3 | B4 | B5 | 6 | 3 | 0 | 0.013140604467805518 | 0.998641304347826 |
| L4 | B5 | B5 | 4 | 1 | 0 | 0.014697776961234614 | 0.9892672094744633 |
| L1 | B4 | B5 | 7 | 1 | 0 | 0.00186219739292365 | 0.07317073170731707 |

## Primary and Tier 2

Pass/fail uses the pre-specified rule. The ethionamide and clofazimine logistic rows are the success tests. LightGBM is co-reported. Bedaquiline uses the same arithmetic and is descriptive.

### Ethionamide logistic full versus B0 — primary, FAIL

passes `0`. n 10444. resistant 1426. rule specificity 0.9313595032157906.

- Δsensitivity site: -0.02384291725105192 [-0.06891551125775737, 0.056710445793908555] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: -0.02384291725105192 [-0.5086226050485444, 0.04053118323449864] wild_cluster_rademacher sites=26 replicates=None
- ΔAUROC: 0.04570117984383437 [0.02445274491124872, 0.0892361469577843] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.029861500767750293 [0.002926493304538519, 0.08087513573175828] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.8418916802517764, AUPRC 0.6276649008192042, sensitivity 0.7489481065918654, specificity 0.9313595032157906, PPV 0.6330764671013633, VME 0.25105189340813466, ME 0.06864049678420936, Brier 0.06705740631934197.
- Candidate AUROC 0.8875928600956108, AUPRC 0.6575264015869545, sensitivity 0.7251051893408135, specificity 0.9313595032157906, PPV 0.6255293405928615, VME 0.27489481065918653, ME 0.06864049678420936, Brier 0.06874148724782124.
### Ethionamide LightGBM full versus B0 — co-reported, FAIL

passes `0`. n 10444. resistant 1426. rule specificity 0.9313595032157906.

- Δsensitivity site: -0.12552594670406736 [-0.22536917486518349, -0.049003584787580344] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: -0.12552594670406736 [-0.581872167841127, -0.027901941764339997] wild_cluster_rademacher sites=26 replicates=None
- ΔAUROC: 0.0423082850972516 [0.021590069582591347, 0.08325336649026084] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.040419942902506945 [0.018621589068199104, 0.07409141978114439] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.835671690746604, AUPRC 0.5973891139345079, sensitivity 0.7363253856942497, specificity 0.9324683965402528, PPV 0.6329113924050633, VME 0.26367461430575034, ME 0.06753160345974717, Brier 0.06921792059644023.
- Candidate AUROC 0.8779799758438556, AUPRC 0.6378090568370148, sensitivity 0.6107994389901823, specificity 0.9334664005322688, PPV 0.592114208021754, VME 0.38920056100981765, ME 0.0665335994677312, Brier 0.07142216320117208.
### Ethionamide inhA/fabG1 wild-type, logistic full versus B0 — co-primary stratum, FAIL

passes `0`. n 9075. resistant 491. rule specificity 0.9686626281453867.

- Δsensitivity site: -0.05091649694501016 [-0.16525957200341423, 0.13782217085365725] site_cluster_resample sites=28 replicates=2000
- Δsensitivity wild: -0.05091649694501016 [-0.11622468366874494, 0.07142545181617943] wild_cluster_rademacher sites=23 replicates=None
- ΔAUROC: 0.13337903796766792 [0.07227510459005325, 0.23285960775721506] site_cluster_resample sites=28 replicates=2000
- ΔAUPRC: 0.06785055008717567 [0.02575585663332394, 0.13867665015914704] site_cluster_resample sites=28 replicates=2000
- Baseline AUROC 0.6258563983957269, AUPRC 0.17219309691916862, sensitivity 0.3665987780040733, specificity 0.9686626281453867, PPV 0.40089086859688194, VME 0.6334012219959266, ME 0.03133737185461324, Brier 0.04608411686911197.
- Candidate AUROC 0.7592354363633949, AUPRC 0.24004364700634429, sensitivity 0.31568228105906315, specificity 0.9686626281453867, PPV 0.36556603773584906, VME 0.6843177189409368, ME 0.03133737185461324, Brier 0.04640921116934495.
### Ethionamide Tier 2 B5 versus B1, uncatalogued-non-truncating — PASS

passes `1`. n 4471. resistant 239. rule specificity 1.0.

- Δsensitivity site: 0.0041841004184100415 [0.0, 0.012987012987012988] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: 0.0041841004184100415 [-0.0014124293785310734, 0.00550314465408805] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: 0.17893653455244374 [0.09905357323552344, 0.3128919682828054] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.14521557694191217 [0.07999987374522034, 0.2615172708094591] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.534198495622118, AUPRC 0.05721569458019564, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.05086231561589738.
- Candidate AUROC 0.7131350301745617, AUPRC 0.20243127152210783, sensitivity 0.0041841004184100415, specificity 1.0, PPV 1.0, VME 0.99581589958159, ME 0.0, Brier 0.04980604017775535.
### Ethionamide Tier 2 B4 versus B2, uncatalogued-non-truncating — FAIL, protein-model claim dropped

passes `0`. n 4471. resistant 239. rule specificity 1.0.

- Δsensitivity site: 0.0041841004184100415 [0.0, 0.012987012987012988] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: 0.0041841004184100415 [-0.0014124293785310734, 0.00550314465408805] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: -0.037060728776961316 [-0.08517179488366265, 0.03241640970858994] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.021672427374139075 [-0.012224453627583214, 0.08445679541654907] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.7502788082036842, AUPRC 0.18043048028829486, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.0529366476536408.
- Candidate AUROC 0.7132180794267229, AUPRC 0.20210290766243394, sensitivity 0.0041841004184100415, specificity 1.0, PPV 1.0, VME 0.99581589958159, ME 0.0, Brier 0.04974660668129069.
### Clofazimine logistic full versus B0 — co-primary, FAIL

passes `0`. n 9269. resistant 389. rule specificity 0.9914414414414414.

- Δsensitivity site: 0.02056555269922879 [0.003410153302019624, 0.037533740815635604] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: 0.02056555269922879 [-0.006122203673792242, 0.03352051136709727] wild_cluster_rademacher sites=25 replicates=None
- ΔAUROC: -0.046301153338428436 [-0.2077665661226411, 0.09842519059861982] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.020816147641061655 [0.00220520823691268, 0.03379498865018855] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.4487349174367169, AUPRC 0.0383609509723547, sensitivity 0.017994858611825194, specificity 0.9929054054054054, PPV 0.1, VME 0.9820051413881749, ME 0.007094594594594595, Brier 0.04031745242067991.
- Candidate AUROC 0.40243376409828846, AUPRC 0.05917709861341636, sensitivity 0.038560411311053984, specificity 0.9936936936936936, PPV 0.2112676056338028, VME 0.961439588688946, ME 0.006306306306306306, Brier 0.04072437383932799.
### Clofazimine LightGBM full versus B0 — co-reported, FAIL

passes `0`. n 9269. resistant 389. rule specificity 0.9914414414414414.

- Δsensitivity site: -0.025706940874035987 [-0.07662835249042145, 0.025009920634920583] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: -0.025706940874035987 [-0.03673259500894553, 0.047134719321640664] wild_cluster_rademacher sites=25 replicates=None
- ΔAUROC: 0.024048582644340954 [-0.0748907064307143, 0.14368654165617914] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.0037093537555373743 [-0.018737238039431968, 0.031859612406437816] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.46868414043863915, AUPRC 0.04795388855520577, sensitivity 0.056555269922879174, specificity 0.9914414414414414, PPV 0.22448979591836735, VME 0.9434447300771208, ME 0.008558558558558558, Brier 0.04045879455308842.
- Candidate AUROC 0.4927327230829801, AUPRC 0.051663242310743145, sensitivity 0.030848329048843187, specificity 0.9914414414414414, PPV 0.13636363636363635, VME 0.9691516709511568, ME 0.008558558558558558, Brier 0.04220667353987541.
### Clofazimine Tier 2 B5 versus B1 — FAIL

passes `0`. n 3761. resistant 159. rule specificity 1.0.

- Δsensitivity site: 0.0 [0.0, 0.0] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: 0.0 [0.0, 0.0] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: -0.05887627069517626 [-0.1656541509212457, 0.15585020897744897] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.03309499229934892 [0.0074374166923941625, 0.11117212511635104] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.4922570968609333, AUPRC 0.04164679212579083, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.04056774849371264.
- Candidate AUROC 0.433380826165757, AUPRC 0.07474178442513975, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.041180325059725985.
### Clofazimine Tier 2 B4 versus B2 — PASS on its own AUROC rule

passes `1`. n 3761. resistant 159. rule specificity 1.0.

- Δsensitivity site: -0.006289308176100629 [-0.02857142857142857, 0.0] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: -0.006289308176100629 [-0.024794745484400638, 0.0013661202185792345] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: 0.031077249187209055 [0.008289951815297606, 0.09048597861580934] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.013180020750923019 [-0.00733194535452678, 0.03461457641513285] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.40304390642515164, AUPRC 0.06206007405984992, sensitivity 0.006289308176100629, specificity 1.0, PPV 1.0, VME 0.9937106918238994, ME 0.0, Brier 0.040088472090548305.
- Candidate AUROC 0.4341211556123607, AUPRC 0.07524009481077294, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.04128392434744295.
### Bedaquiline logistic full versus B0 — descriptive, the same conjunction is false

passes `0`. n 10106. resistant 123. rule specificity 0.9902834819192627.

- Δsensitivity site: -0.17073170731707316 [-0.2807017543859649, -0.015140374331550863] site_cluster_resample sites=30 replicates=2000
- Δsensitivity wild: -0.17073170731707316 [-0.19161621779546223, 0.12139948734068653] wild_cluster_rademacher sites=21 replicates=None
- ΔAUROC: 0.15930496478159217 [0.10101238747620703, 0.2356287830002163] site_cluster_resample sites=30 replicates=2000
- ΔAUPRC: 0.005170370824444423 [-0.017506783436403685, 0.04619311795645499] site_cluster_resample sites=30 replicates=2000
- Baseline AUROC 0.5196174960848076, AUPRC 0.05408378975203582, sensitivity 0.21951219512195122, specificity 0.9902834819192627, PPV 0.21774193548387097, VME 0.7804878048780488, ME 0.009716518080737254, Brier 0.011762314420293097.
- Candidate AUROC 0.6789224608663997, AUPRC 0.059254160576480246, sensitivity 0.04878048780487805, specificity 0.9921867174196134, PPV 0.07142857142857142, VME 0.9512195121951219, ME 0.007813282580386657, Brier 0.013323917973140444.
### Bedaquiline LightGBM full versus B0 — descriptive

passes `0`. n 10106. resistant 123. rule specificity 0.9902834819192627.

- Δsensitivity site: -0.06504065040650406 [-0.10526870974905618, 0.0] site_cluster_resample sites=30 replicates=2000
- Δsensitivity wild: -0.06504065040650406 [-0.10556097807750286, 0.04004884004884004] wild_cluster_rademacher sites=21 replicates=None
- ΔAUROC: 0.16548742618549095 [0.09442992153931788, 0.29486011165163634] site_cluster_resample sites=30 replicates=2000
- ΔAUPRC: 0.015891957228506844 [-0.008544390009292897, 0.036423433145818335] site_cluster_resample sites=30 replicates=2000
- Baseline AUROC 0.5193450817609448, AUPRC 0.04558749174034417, sensitivity 0.21951219512195122, specificity 0.9902834819192627, PPV 0.21774193548387097, VME 0.7804878048780488, ME 0.009716518080737254, Brier 0.012297606698082404.
- Candidate AUROC 0.6848325079464358, AUPRC 0.06147944896885101, sensitivity 0.15447154471544716, specificity 0.9927877391565662, PPV 0.2087912087912088, VME 0.8455284552845529, ME 0.007212260843433837, Brier 0.013597681420013278.
### Bedaquiline Tier 2 B5 versus B1 — descriptive

passes `1`. n 3998. resistant 45. rule specificity 1.0.

- Δsensitivity site: 0.0 [0.0, 0.0] site_cluster_resample sites=27 replicates=2000
- Δsensitivity wild: 0.0 [0.0, 0.0] wild_cluster_rademacher sites=13 replicates=None
- ΔAUROC: 0.4072687410405599 [0.23554663589158037, 0.5087906398242416] site_cluster_resample sites=27 replicates=2000
- ΔAUPRC: 0.04876802549354518 [0.02157384602051015, 0.09678839344334117] site_cluster_resample sites=27 replicates=2000
- Baseline AUROC 0.41149056975011944, AUPRC 0.009648054648798091, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.011140660882088873.
- Candidate AUROC 0.8187593107906793, AUPRC 0.05841608014234327, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.01457223327126555.
### Bedaquiline Tier 2 B4 versus B2 — descriptive

passes `1`. n 3998. resistant 45. rule specificity 1.0.

- Δsensitivity site: 0.0 [0.0, 0.0] site_cluster_resample sites=27 replicates=2000
- Δsensitivity wild: 0.0 [0.0, 0.0] wild_cluster_rademacher sites=13 replicates=None
- ΔAUROC: 0.03881159175872073 [0.00620320659504893, 0.09375147245023648] site_cluster_resample sites=27 replicates=2000
- ΔAUPRC: 0.00663935609511157 [-0.01886308422295571, 0.027508005422790586] site_cluster_resample sites=27 replicates=2000
- Baseline AUROC 0.7811282570199847, AUPRC 0.05244477183340655, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.013663904158398838.
- Candidate AUROC 0.8199398487787054, AUPRC 0.059084127928518124, sensitivity 0.0, specificity 1.0, PPV null, VME 1.0, ME 0.0, Brier 0.01477911050943049.
Ethionamide primary: the AUROC gain clears 0.02 and its site-resample lower bound is greater than 0. The AUPRC gain clears 0.02 and its site-resample lower bound is greater than 0. The sensitivity difference is negative, and both sensitivity intervals include values below 0. The conjunction fails.

Clofazimine primary: the sensitivity point is below 0.03. Its site interval is above 0 and its wild interval includes values below 0. The AUROC difference is negative. The AUPRC point clears 0.02 and its site interval is above 0. The conjunction fails. The Tier 2 B4-versus-B2 AUROC rule passes, so the pre-committed drop rule does not fire for clofazimine. That Tier 2 pass is not the co-primary result.

Ethionamide Tier 2 B5 versus B1 passes on AUROC inside the uncatalogued-non-truncating stratum. B4 versus B2 does not. The protein-model claim is dropped for ethionamide. On that stratum the de-leaked rule calls no one resistant, so rule specificity is 1 and sensitivity at that floor is near 0 for every rung. The Tier 2 rule is AUROC only.

Bedaquiline, descriptive: the sensitivity difference is negative and the site interval lies below 0. The AUROC gain clears 0.02 with a site interval above 0. The AUPRC interval includes values below 0. The same conjunction is false. It is not an ethionamide or clofazimine result.

## Ladder

Pooled L2+L3+L4 point estimates. Stratum cells do not have stored intervals. The intervals for the pre-specified contrasts are in the section above. Forest AUROC intervals are in the next section.

### ETH logistic

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.8418916802517764 | 0.6276649008192042 | 0.7489481065918654 | 0.9313595032157906 | 0.6330764671013633 | 0.25105189340813466 | 0.06864049678420936 | 0.06705740631934197 |
| B1 | 0.8418677682814207 | 0.6287910353631544 | 0.7489481065918654 | 0.9313595032157906 | 0.6330764671013633 | 0.25105189340813466 | 0.06864049678420936 | 0.0671271487215049 |
| B2 | 0.9020517092665222 | 0.681621192957602 | 0.708976157082749 | 0.9433355511199822 | 0.664257555847569 | 0.29102384291725103 | 0.056664448880017745 | 0.06737800262337994 |
| B3 | 0.9025328258863293 | 0.6864701235194565 | 0.7468443197755961 | 0.9313595032157906 | 0.6324228028503563 | 0.25315568022440393 | 0.06864049678420936 | 0.06632841131494546 |
| B4 | 0.8875928600956108 | 0.6575264015869545 | 0.7251051893408135 | 0.9313595032157906 | 0.6255293405928615 | 0.27489481065918653 | 0.06864049678420936 | 0.06874148724782124 |
| B5 | 0.8871894282185203 | 0.6569612580494618 | 0.726507713884993 | 0.9313595032157906 | 0.6259818731117824 | 0.27349228611500703 | 0.06864049678420936 | 0.06900176299131891 |
| full | 0.8875928600956108 | 0.6575264015869545 | 0.7251051893408135 | 0.9313595032157906 | 0.6255293405928615 | 0.27489481065918653 | 0.06864049678420936 | 0.06874148724782124 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622118 | 0.05721569458019564 | 0.0 | null |
| B0 | low_count_shared | 349 | 92 | 0.5468829301302656 | 0.2781281785934001 | 0.21739130434782608 | 0.28169014084507044 |
| B0 | strictly_unseen | 4693 | 359 | 0.6726203253924079 | 0.20027272291486817 | 0.3342618384401114 | 0.4411764705882353 |
| B0 | inha_fabg1_wild_type | 9075 | 491 | 0.6258563983957269 | 0.17219309691916862 | 0.3665987780040733 | 0.40089086859688194 |
| B1 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622118 | 0.05721569458019564 | 0.0 | null |
| B1 | low_count_shared | 349 | 92 | 0.5450642869226865 | 0.2722807306923855 | 0.21739130434782608 | 0.28169014084507044 |
| B1 | strictly_unseen | 4693 | 359 | 0.6725881897749607 | 0.19688898648619665 | 0.3342618384401114 | 0.4411764705882353 |
| B1 | inha_fabg1_wild_type | 9075 | 491 | 0.6257890158927802 | 0.16616812710439424 | 0.3665987780040733 | 0.40089086859688194 |
| B2 | uncatalogued_non_truncating | 4471 | 239 | 0.7502788082036842 | 0.18043048028829486 | 0.0 | null |
| B2 | low_count_shared | 349 | 92 | 0.5698908814075452 | 0.3234516458382064 | 0.16304347826086957 | 0.3125 |
| B2 | strictly_unseen | 4693 | 359 | 0.791655794116097 | 0.2753813769690437 | 0.27298050139275765 | 0.41702127659574467 |
| B2 | inha_fabg1_wild_type | 9075 | 491 | 0.7962187027254799 | 0.25568396401652704 | 0.2769857433808554 | 0.4108761329305136 |
| B3 | uncatalogued_non_truncating | 4471 | 239 | 0.7567151252461816 | 0.19824389932088887 | 0.0 | null |
| B3 | low_count_shared | 349 | 92 | 0.5100659786838099 | 0.314893111006258 | 0.18478260869565216 | 0.2698412698412698 |
| B3 | strictly_unseen | 4693 | 359 | 0.7960519465828912 | 0.2859809004220631 | 0.2785515320334262 | 0.398406374501992 |
| B3 | inha_fabg1_wild_type | 9075 | 491 | 0.7976733580971942 | 0.26333278328358395 | 0.319755600814664 | 0.3866995073891626 |
| B4 | uncatalogued_non_truncating | 4471 | 239 | 0.7132180794267229 | 0.20210290766243394 | 0.0041841004184100415 | 1.0 |
| B4 | low_count_shared | 349 | 92 | 0.48803079005244454 | 0.30451509436731977 | 0.30434782608695654 | 0.35443037974683544 |
| B4 | strictly_unseen | 4693 | 359 | 0.7639879915624722 | 0.2553674087892779 | 0.23119777158774374 | 0.35319148936170214 |
| B4 | inha_fabg1_wild_type | 9075 | 491 | 0.7592354363633949 | 0.24004364700634429 | 0.31568228105906315 | 0.36556603773584906 |
| B5 | uncatalogued_non_truncating | 4471 | 239 | 0.7131350301745617 | 0.20243127152210783 | 0.0041841004184100415 | 1.0 |
| B5 | low_count_shared | 349 | 92 | 0.48409744544070377 | 0.3028398643020822 | 0.29347826086956524 | 0.35526315789473684 |
| B5 | strictly_unseen | 4693 | 359 | 0.7635117417119028 | 0.2553072741613119 | 0.233983286908078 | 0.3574468085106383 |
| B5 | inha_fabg1_wild_type | 9075 | 491 | 0.7589369603468206 | 0.2396571407650517 | 0.3136456211812627 | 0.3640661938534279 |
| full | uncatalogued_non_truncating | 4471 | 239 | 0.7132180794267229 | 0.20210290766243394 | 0.0041841004184100415 | 1.0 |
| full | low_count_shared | 349 | 92 | 0.48803079005244454 | 0.30451509436731977 | 0.30434782608695654 | 0.35443037974683544 |
| full | strictly_unseen | 4693 | 359 | 0.7639879915624722 | 0.2553674087892779 | 0.23119777158774374 | 0.35319148936170214 |
| full | inha_fabg1_wild_type | 9075 | 491 | 0.7592354363633949 | 0.24004364700634429 | 0.31568228105906315 | 0.36556603773584906 |

### ETH lightgbm

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.835671690746604 | 0.5973891139345079 | 0.7363253856942497 | 0.9324683965402528 | 0.6329113924050633 | 0.26367461430575034 | 0.06753160345974717 | 0.06921792059644023 |
| B1 | 0.835019418852804 | 0.5954203532455045 | 0.7356241234221599 | 0.9326901752051453 | 0.6334541062801933 | 0.2643758765778401 | 0.06730982479485474 | 0.07150161061138188 |
| B2 | 0.8716416706869882 | 0.6373822384095464 | 0.708976157082749 | 0.9323575072078066 | 0.6236890808143122 | 0.29102384291725103 | 0.06764249279219339 | 0.07129931467544394 |
| B3 | 0.8711782839183717 | 0.6459026599228013 | 0.7124824684431977 | 0.9337990685296075 | 0.6298822070675759 | 0.28751753155680226 | 0.06620093147039255 | 0.07232791587101316 |
| B4 | 0.8779799758438556 | 0.6378090568370148 | 0.6107994389901823 | 0.9334664005322688 | 0.592114208021754 | 0.38920056100981765 | 0.0665335994677312 | 0.07142216320117208 |
| B5 | 0.8779799758438556 | 0.6378090568370148 | 0.6107994389901823 | 0.9334664005322688 | 0.592114208021754 | 0.38920056100981765 | 0.0665335994677312 | 0.07142216320117208 |
| full | 0.8779799758438556 | 0.6378090568370148 | 0.6107994389901823 | 0.9334664005322688 | 0.592114208021754 | 0.38920056100981765 | 0.0665335994677312 | 0.07142216320117208 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622118 | 0.05721569458019564 | 0.0 | null |
| B0 | low_count_shared | 349 | 92 | 0.5468829301302656 | 0.2781281785934001 | 0.21739130434782608 | 0.28169014084507044 |
| B0 | strictly_unseen | 4693 | 359 | 0.6726203253924079 | 0.20027272291486817 | 0.3342618384401114 | 0.4411764705882353 |
| B0 | inha_fabg1_wild_type | 9075 | 491 | 0.6213722589082517 | 0.17247321055129194 | 0.3604887983706721 | 0.4013605442176871 |
| B1 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622118 | 0.05721569458019564 | 0.0 | null |
| B1 | low_count_shared | 349 | 92 | 0.5462696667230587 | 0.281501630592078 | 0.21739130434782608 | 0.28169014084507044 |
| B1 | strictly_unseen | 4693 | 359 | 0.6715489239067142 | 0.18985545381350932 | 0.33147632311977715 | 0.4423791821561338 |
| B1 | inha_fabg1_wild_type | 9075 | 491 | 0.6199288734974177 | 0.16150372605411306 | 0.35845213849287166 | 0.4018264840182648 |
| B2 | uncatalogued_non_truncating | 4471 | 239 | 0.7272939389864826 | 0.12702275737915966 | 0.0 | null |
| B2 | low_count_shared | 349 | 92 | 0.38174589747927595 | 0.24847037951392173 | 0.16304347826086957 | 0.22727272727272727 |
| B2 | strictly_unseen | 4693 | 359 | 0.7413163134533834 | 0.19911041669974044 | 0.19498607242339833 | 0.3153153153153153 |
| B2 | inha_fabg1_wild_type | 9075 | 491 | 0.7661066721964608 | 0.19862630136215556 | 0.27494908350305497 | 0.3488372093023256 |
| B3 | uncatalogued_non_truncating | 4471 | 239 | 0.7059418773876659 | 0.15485702809121707 | 0.0 | null |
| B3 | low_count_shared | 349 | 92 | 0.4213965488073084 | 0.2714808611733839 | 0.29347826086956524 | 0.34615384615384615 |
| B3 | strictly_unseen | 4693 | 359 | 0.7221319925496786 | 0.2000542541846474 | 0.2562674094707521 | 0.3770491803278688 |
| B3 | inha_fabg1_wild_type | 9075 | 491 | 0.7599752203218038 | 0.20046861026524335 | 0.29124236252545826 | 0.3676092544987147 |
| B4 | uncatalogued_non_truncating | 4471 | 239 | 0.7118700121014625 | 0.13206281920415566 | 0.0 | null |
| B4 | low_count_shared | 349 | 92 | 0.38861867704280156 | 0.24324950059789396 | 0.18478260869565216 | 0.25 |
| B4 | strictly_unseen | 4693 | 359 | 0.7699350089272745 | 0.20599426510311197 | 0.10306406685236769 | 0.2 |
| B4 | inha_fabg1_wild_type | 9075 | 491 | 0.7499215847985073 | 0.18392086240975186 | 0.12219959266802444 | 0.182370820668693 |
| B5 | uncatalogued_non_truncating | 4471 | 239 | 0.7118700121014625 | 0.13206281920415566 | 0.0 | null |
| B5 | low_count_shared | 349 | 92 | 0.38861867704280156 | 0.24324950059789396 | 0.18478260869565216 | 0.25 |
| B5 | strictly_unseen | 4693 | 359 | 0.7699350089272745 | 0.20599426510311197 | 0.10306406685236769 | 0.2 |
| B5 | inha_fabg1_wild_type | 9075 | 491 | 0.7499215847985073 | 0.18392086240975186 | 0.12219959266802444 | 0.182370820668693 |
| full | uncatalogued_non_truncating | 4471 | 239 | 0.7118700121014625 | 0.13206281920415566 | 0.0 | null |
| full | low_count_shared | 349 | 92 | 0.38861867704280156 | 0.24324950059789396 | 0.18478260869565216 | 0.25 |
| full | strictly_unseen | 4693 | 359 | 0.7699350089272745 | 0.20599426510311197 | 0.10306406685236769 | 0.2 |
| full | inha_fabg1_wild_type | 9075 | 491 | 0.7499215847985073 | 0.18392086240975186 | 0.12219959266802444 | 0.182370820668693 |
### CFZ logistic

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.4487349174367169 | 0.0383609509723547 | 0.017994858611825194 | 0.9929054054054054 | 0.1 | 0.9820051413881749 | 0.007094594594594595 | 0.04031745242067991 |
| B1 | 0.4664997741957896 | 0.05126860234843198 | 0.05141388174807198 | 0.9916666666666667 | 0.2127659574468085 | 0.9485861182519281 | 0.008333333333333333 | 0.04015348883851905 |
| B2 | 0.44675290650547717 | 0.06520429329260817 | 0.04113110539845758 | 0.9927927927927928 | 0.2 | 0.9588688946015425 | 0.007207207207207207 | 0.0399080239920937 |
| B3 | 0.4204808761203363 | 0.0590689617066374 | 0.03598971722365039 | 0.9920045045045045 | 0.16470588235294117 | 0.9640102827763496 | 0.007995495495495495 | 0.04026728547227521 |
| B4 | 0.41021387711619073 | 0.05961817985572585 | 0.038560411311053984 | 0.9935810810810811 | 0.20833333333333334 | 0.961439588688946 | 0.006418918918918919 | 0.040629479566392485 |
| B5 | 0.40244186989045605 | 0.05853426197198691 | 0.038560411311053984 | 0.9936936936936936 | 0.2112676056338028 | 0.961439588688946 | 0.006306306306306306 | 0.04065738351498798 |
| full | 0.40243376409828846 | 0.05917709861341636 | 0.038560411311053984 | 0.9936936936936936 | 0.2112676056338028 | 0.961439588688946 | 0.006306306306306306 | 0.04072437383932799 |
| gate | 0.4055831538479353 | 0.05899456993174203 | 0.038560411311053984 | 0.9936936936936936 | 0.2112676056338028 | 0.961439588688946 | 0.006306306306306306 | 0.04063067726061327 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3761 | 159 | 0.4936068012529726 | 0.04179576986776504 | 0.0 | null |
| B0 | low_count_shared | 131 | 14 | 0.3485958485958486 | 0.10310924190920909 | 0.0 | 0.0 |
| B0 | strictly_unseen | 3958 | 174 | 0.4981918726154893 | 0.04245193531269623 | 0.011494252873563218 | 0.045454545454545456 |
| B0 | inha_fabg1_wild_type | 9269 | 389 | 0.4487349174367169 | 0.0383609509723547 | 0.017994858611825194 | 0.1 |
| B1 | uncatalogued_non_truncating | 3761 | 159 | 0.4922570968609333 | 0.04164679212579083 | 0.0 | null |
| B1 | low_count_shared | 131 | 14 | 0.5818070818070817 | 0.17648631944279364 | 0.5714285714285714 | 0.1702127659574468 |
| B1 | strictly_unseen | 3958 | 174 | 0.5111054409370368 | 0.06915587624233738 | 0.08620689655172414 | 0.22388059701492538 |
| B1 | inha_fabg1_wild_type | 9269 | 389 | 0.4664997741957896 | 0.05126860234843198 | 0.05141388174807198 | 0.2127659574468085 |
| B2 | uncatalogued_non_truncating | 3761 | 159 | 0.40304390642515164 | 0.06206007405984992 | 0.006289308176100629 | 1.0 |
| B2 | low_count_shared | 131 | 14 | 0.5338827838827838 | 0.17329618164064092 | 0.21428571428571427 | 0.15 |
| B2 | strictly_unseen | 3958 | 174 | 0.4303927911836894 | 0.09060096855203523 | 0.07471264367816093 | 0.19696969696969696 |
| B2 | inha_fabg1_wild_type | 9269 | 389 | 0.44675290650547717 | 0.06520429329260817 | 0.04113110539845758 | 0.2 |
| B3 | uncatalogued_non_truncating | 3761 | 159 | 0.4337274190788487 | 0.06362319380153382 | 0.0 | null |
| B3 | low_count_shared | 131 | 14 | 0.5543345543345544 | 0.1860658498589533 | 0.21428571428571427 | 0.16666666666666666 |
| B3 | strictly_unseen | 3958 | 174 | 0.45971164127238706 | 0.0868321237057418 | 0.06896551724137931 | 0.19047619047619047 |
| B3 | inha_fabg1_wild_type | 9269 | 389 | 0.4204808761203363 | 0.0590689617066374 | 0.03598971722365039 | 0.16470588235294117 |
| B4 | uncatalogued_non_truncating | 3761 | 159 | 0.4341211556123607 | 0.07524009481077294 | 0.0 | null |
| B4 | low_count_shared | 131 | 14 | 0.521978021978022 | 0.1987087205556738 | 0.21428571428571427 | 0.16666666666666666 |
| B4 | strictly_unseen | 3958 | 174 | 0.42148656776263027 | 0.08736042664856779 | 0.08045977011494253 | 0.20588235294117646 |
| B4 | inha_fabg1_wild_type | 9269 | 389 | 0.41021387711619073 | 0.05961817985572585 | 0.038560411311053984 | 0.20833333333333334 |
| B5 | uncatalogued_non_truncating | 3761 | 159 | 0.433380826165757 | 0.07474178442513975 | 0.0 | null |
| B5 | low_count_shared | 131 | 14 | 0.5140415140415141 | 0.20878699844217086 | 0.21428571428571427 | 0.16666666666666666 |
| B5 | strictly_unseen | 3958 | 174 | 0.4170866139340478 | 0.08592332080864816 | 0.08045977011494253 | 0.21875 |
| B5 | inha_fabg1_wild_type | 9269 | 389 | 0.40244186989045605 | 0.05853426197198691 | 0.038560411311053984 | 0.2112676056338028 |
| full | uncatalogued_non_truncating | 3761 | 159 | 0.4346781487573292 | 0.07527903360847434 | 0.0 | null |
| full | low_count_shared | 131 | 14 | 0.5183150183150184 | 0.20968789934307175 | 0.21428571428571427 | 0.16666666666666666 |
| full | strictly_unseen | 3958 | 174 | 0.4200497861534349 | 0.08707867989540642 | 0.08045977011494253 | 0.21875 |
| full | inha_fabg1_wild_type | 9269 | 389 | 0.40243376409828846 | 0.05917709861341636 | 0.038560411311053984 | 0.2112676056338028 |
| gate | uncatalogued_non_truncating | 3761 | 159 | 0.43552324180486734 | 0.07609122461539551 | 0.0 | null |
| gate | low_count_shared | 131 | 14 | 0.5225885225885225 | 0.21061348246043568 | 0.21428571428571427 | 0.16666666666666666 |
| gate | strictly_unseen | 3958 | 174 | 0.42007712449272194 | 0.08674750574694728 | 0.08045977011494253 | 0.21875 |
| gate | inha_fabg1_wild_type | 9269 | 389 | 0.4055831538479353 | 0.05899456993174203 | 0.038560411311053984 | 0.2112676056338028 |

### CFZ lightgbm

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.46868414043863915 | 0.04795388855520577 | 0.056555269922879174 | 0.9914414414414414 | 0.22448979591836735 | 0.9434447300771208 | 0.008558558558558558 | 0.04045879455308842 |
| B1 | 0.4690231362467866 | 0.05110722880614241 | 0.056555269922879174 | 0.9918918918918919 | 0.23404255319148937 | 0.9434447300771208 | 0.008108108108108109 | 0.040234985965862925 |
| B2 | 0.40936638759582217 | 0.05414054814576292 | 0.04113110539845758 | 0.9914414414414414 | 0.17391304347826086 | 0.9588688946015425 | 0.008558558558558558 | 0.04009461535825591 |
| B3 | 0.5018872021121379 | 0.054888613766697826 | 0.056555269922879174 | 0.9914414414414414 | 0.22448979591836735 | 0.9434447300771208 | 0.008558558558558558 | 0.04146249634556969 |
| B4 | 0.4927327230829801 | 0.051663242310743145 | 0.030848329048843187 | 0.9914414414414414 | 0.13636363636363635 | 0.9691516709511568 | 0.008558558558558558 | 0.04220667353987541 |
| B5 | 0.4927327230829801 | 0.051663242310743145 | 0.030848329048843187 | 0.9914414414414414 | 0.13636363636363635 | 0.9691516709511568 | 0.008558558558558558 | 0.04220667353987541 |
| full | 0.4927327230829801 | 0.051663242310743145 | 0.030848329048843187 | 0.9914414414414414 | 0.13636363636363635 | 0.9691516709511568 | 0.008558558558558558 | 0.04220667353987541 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3761 | 159 | 0.4936068012529726 | 0.04179576986776504 | 0.0 | null |
| B0 | low_count_shared | 131 | 14 | 0.543956043956044 | 0.1493979727094933 | 0.5714285714285714 | 0.1702127659574468 |
| B0 | strictly_unseen | 3958 | 174 | 0.5120478542441252 | 0.060930394946485826 | 0.09770114942528736 | 0.23943661971830985 |
| B0 | inha_fabg1_wild_type | 9269 | 389 | 0.46868414043863915 | 0.04795388855520577 | 0.056555269922879174 | 0.22448979591836735 |
| B1 | uncatalogued_non_truncating | 3761 | 159 | 0.4936068012529726 | 0.04179576986776504 | 0.0 | null |
| B1 | low_count_shared | 131 | 14 | 0.5726495726495726 | 0.17520506377127684 | 0.5714285714285714 | 0.17391304347826086 |
| B1 | strictly_unseen | 3958 | 174 | 0.5124017338582294 | 0.06865696188132843 | 0.09770114942528736 | 0.24285714285714285 |
| B1 | inha_fabg1_wild_type | 9269 | 389 | 0.4690231362467866 | 0.05110722880614241 | 0.056555269922879174 | 0.23404255319148937 |
| B2 | uncatalogued_non_truncating | 3761 | 159 | 0.4152802950143003 | 0.05675260304094968 | 0.0 | null |
| B2 | low_count_shared | 131 | 14 | 0.5079365079365079 | 0.13996855429011065 | 0.21428571428571427 | 0.15789473684210525 |
| B2 | strictly_unseen | 3958 | 174 | 0.44177313431022325 | 0.07628840427039343 | 0.05747126436781609 | 0.16666666666666666 |
| B2 | inha_fabg1_wild_type | 9269 | 389 | 0.40936638759582217 | 0.05414054814576292 | 0.04113110539845758 | 0.17391304347826086 |
| B3 | uncatalogued_non_truncating | 3761 | 159 | 0.44070205581106237 | 0.061110828017545187 | 0.0 | null |
| B3 | low_count_shared | 131 | 14 | 0.4258241758241758 | 0.1164070191112159 | 0.2857142857142857 | 0.09523809523809523 |
| B3 | strictly_unseen | 3958 | 174 | 0.4667983463342325 | 0.07152554430366494 | 0.10919540229885058 | 0.2602739726027397 |
| B3 | inha_fabg1_wild_type | 9269 | 389 | 0.5018872021121379 | 0.054888613766697826 | 0.056555269922879174 | 0.22448979591836735 |
| B4 | uncatalogued_non_truncating | 3761 | 159 | 0.43828638177951457 | 0.06105719002104197 | 0.0 | null |
| B4 | low_count_shared | 131 | 14 | 0.3128815628815629 | 0.09568938973737014 | 0.07142857142857142 | 0.05263157894736842 |
| B4 | strictly_unseen | 3958 | 174 | 0.4636681064858691 | 0.06660939493968251 | 0.05747126436781609 | 0.15625 |
| B4 | inha_fabg1_wild_type | 9269 | 389 | 0.4927327230829801 | 0.051663242310743145 | 0.030848329048843187 | 0.13636363636363635 |
| B5 | uncatalogued_non_truncating | 3761 | 159 | 0.43828638177951457 | 0.06105719002104197 | 0.0 | null |
| B5 | low_count_shared | 131 | 14 | 0.3128815628815629 | 0.09568938973737014 | 0.07142857142857142 | 0.05263157894736842 |
| B5 | strictly_unseen | 3958 | 174 | 0.4636681064858691 | 0.06660939493968251 | 0.05747126436781609 | 0.15625 |
| B5 | inha_fabg1_wild_type | 9269 | 389 | 0.4927327230829801 | 0.051663242310743145 | 0.030848329048843187 | 0.13636363636363635 |
| full | uncatalogued_non_truncating | 3761 | 159 | 0.43828638177951457 | 0.06105719002104197 | 0.0 | null |
| full | low_count_shared | 131 | 14 | 0.3128815628815629 | 0.09568938973737014 | 0.07142857142857142 | 0.05263157894736842 |
| full | strictly_unseen | 3958 | 174 | 0.4636681064858691 | 0.06660939493968251 | 0.05747126436781609 | 0.15625 |
| full | inha_fabg1_wild_type | 9269 | 389 | 0.4927327230829801 | 0.051663242310743145 | 0.030848329048843187 | 0.13636363636363635 |
### BDQ logistic

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.5196174960848076 | 0.05408378975203582 | 0.21951219512195122 | 0.9902834819192627 | 0.21774193548387097 | 0.7804878048780488 | 0.009716518080737254 | 0.011762314420293097 |
| B1 | 0.5111290820410959 | 0.057912702145577664 | 0.2032520325203252 | 0.9904838224982471 | 0.20833333333333334 | 0.7967479674796748 | 0.00951617750175298 | 0.011885844667457736 |
| B2 | 0.664476764971997 | 0.05879222088337257 | 0.032520325203252036 | 0.9960933587098066 | 0.09302325581395349 | 0.967479674796748 | 0.003906641290193328 | 0.01287087730760146 |
| B3 | 0.6957083138897101 | 0.06740559845824194 | 0.06504065040650407 | 0.9915856956826605 | 0.08695652173913043 | 0.9349593495934959 | 0.008414304317339477 | 0.012161129390905776 |
| B4 | 0.6905585022994376 | 0.062063836078679074 | 0.056910569105691054 | 0.9920865471301212 | 0.08139534883720931 | 0.943089430894309 | 0.007913452869878794 | 0.013360433235254762 |
| B5 | 0.680630242143351 | 0.059327768250534985 | 0.04878048780487805 | 0.9921867174196134 | 0.07142857142857142 | 0.9512195121951219 | 0.007813282580386657 | 0.013321095818689324 |
| full | 0.6789224608663997 | 0.059254160576480246 | 0.04878048780487805 | 0.9921867174196134 | 0.07142857142857142 | 0.9512195121951219 | 0.007813282580386657 | 0.013323917973140444 |
| gate | 0.6806115111136086 | 0.059485001131672266 | 0.04878048780487805 | 0.9921867174196134 | 0.07142857142857142 | 0.9512195121951219 | 0.007813282580386657 | 0.013325279493137682 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975011944 | 0.009648054648798091 | 0.0 | null |
| B0 | low_count_shared | 101 | 6 | 0.9070175438596492 | 0.28411306042884993 | 1.0 | 0.3157894736842105 |
| B0 | strictly_unseen | 4230 | 59 | 0.5340059897029124 | 0.039676211765556094 | 0.22033898305084745 | 0.16455696202531644 |
| B0 | inha_fabg1_wild_type | 10106 | 123 | 0.5196174960848076 | 0.05408378975203582 | 0.21951219512195122 | 0.21774193548387097 |
| B1 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975011944 | 0.009648054648798091 | 0.0 | null |
| B1 | low_count_shared | 101 | 6 | 0.9035087719298246 | 0.2714629711533736 | 1.0 | 0.3157894736842105 |
| B1 | strictly_unseen | 4230 | 59 | 0.5287578884062271 | 0.049666845876224594 | 0.1864406779661017 | 0.14666666666666667 |
| B1 | inha_fabg1_wild_type | 10106 | 123 | 0.5111290820410959 | 0.057912702145577664 | 0.2032520325203252 | 0.20833333333333334 |
| B2 | uncatalogued_non_truncating | 3998 | 45 | 0.7811282570199847 | 0.05244477183340655 | 0.0 | null |
| B2 | low_count_shared | 101 | 6 | 0.6026315789473684 | 0.08155343163741821 | 0.0 | 0.0 |
| B2 | strictly_unseen | 4230 | 59 | 0.8018318575799812 | 0.07953401326519051 | 0.01694915254237288 | 0.034482758620689655 |
| B2 | inha_fabg1_wild_type | 10106 | 123 | 0.664476764971997 | 0.05879222088337257 | 0.032520325203252036 | 0.09302325581395349 |
| B3 | uncatalogued_non_truncating | 3998 | 45 | 0.8210107653821289 | 0.06025768485856227 | 0.0 | null |
| B3 | low_count_shared | 101 | 6 | 0.7885964912280702 | 0.20346638655462185 | 0.3333333333333333 | 0.14285714285714285 |
| B3 | strictly_unseen | 4230 | 59 | 0.8332310668091626 | 0.09089794776587173 | 0.0847457627118644 | 0.08620689655172414 |
| B3 | inha_fabg1_wild_type | 10106 | 123 | 0.6957083138897101 | 0.06740559845824194 | 0.06504065040650407 | 0.08695652173913043 |
| B4 | uncatalogued_non_truncating | 3998 | 45 | 0.8199398487787054 | 0.059084127928518124 | 0.0 | null |
| B4 | low_count_shared | 101 | 6 | 0.7903508771929825 | 0.14245837371825312 | 0.16666666666666666 | 0.08333333333333333 |
| B4 | strictly_unseen | 4230 | 59 | 0.8317153550138363 | 0.08650484954107251 | 0.06779661016949153 | 0.0625 |
| B4 | inha_fabg1_wild_type | 10106 | 123 | 0.6905585022994376 | 0.062063836078679074 | 0.056910569105691054 | 0.08139534883720931 |
| B5 | uncatalogued_non_truncating | 3998 | 45 | 0.8187593107906793 | 0.05841608014234327 | 0.0 | null |
| B5 | low_count_shared | 101 | 6 | 0.7921052631578948 | 0.14431022557010498 | 0.16666666666666666 | 0.08333333333333333 |
| B5 | strictly_unseen | 4230 | 59 | 0.8290659070498883 | 0.0847615503261138 | 0.05084745762711865 | 0.04838709677419355 |
| B5 | inha_fabg1_wild_type | 10106 | 123 | 0.680630242143351 | 0.059327768250534985 | 0.04878048780487805 | 0.07142857142857142 |
| full | uncatalogued_non_truncating | 3998 | 45 | 0.8159428844478175 | 0.05731843871516252 | 0.0 | null |
| full | low_count_shared | 101 | 6 | 0.7921052631578948 | 0.14431022557010498 | 0.16666666666666666 | 0.08333333333333333 |
| full | strictly_unseen | 4230 | 59 | 0.8269609775325187 | 0.08413380475653429 | 0.05084745762711865 | 0.04838709677419355 |
| full | inha_fabg1_wild_type | 10106 | 123 | 0.6789224608663997 | 0.059254160576480246 | 0.04878048780487805 | 0.07142857142857142 |
| gate | uncatalogued_non_truncating | 3998 | 45 | 0.818686229867611 | 0.05815257967010123 | 0.0 | null |
| gate | low_count_shared | 101 | 6 | 0.7921052631578948 | 0.14431022557010498 | 0.16666666666666666 | 0.08333333333333333 |
| gate | strictly_unseen | 4230 | 59 | 0.8290008899219389 | 0.08458529731607631 | 0.05084745762711865 | 0.04838709677419355 |
| gate | inha_fabg1_wild_type | 10106 | 123 | 0.6806115111136086 | 0.059485001131672266 | 0.04878048780487805 | 0.07142857142857142 |

### BDQ lightgbm

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.5193450817609448 | 0.04558749174034417 | 0.21951219512195122 | 0.9902834819192627 | 0.21774193548387097 | 0.7804878048780488 | 0.009716518080737254 | 0.012297606698082404 |
| B1 | 0.5201460368805831 | 0.06993015963912796 | 0.21951219512195122 | 0.9903836522087549 | 0.21951219512195122 | 0.7804878048780488 | 0.009616347791245117 | 0.011947984850156983 |
| B2 | 0.7671268799235121 | 0.10288793772354546 | 0.13821138211382114 | 0.9964940398677752 | 0.3269230769230769 | 0.8617886178861789 | 0.003505960132224782 | 0.011996175382708217 |
| B3 | 0.7802072466282111 | 0.10312338720530104 | 0.17886178861788618 | 0.9908845036562156 | 0.19469026548672566 | 0.8211382113821138 | 0.009115496343784434 | 0.012000727966618817 |
| B4 | 0.6848325079464358 | 0.06147944896885101 | 0.15447154471544716 | 0.9927877391565662 | 0.2087912087912088 | 0.8455284552845529 | 0.007212260843433837 | 0.013597681420013278 |
| B5 | 0.6848325079464358 | 0.06147944896885101 | 0.15447154471544716 | 0.9927877391565662 | 0.2087912087912088 | 0.8455284552845529 | 0.007212260843433837 | 0.013597681420013278 |
| full | 0.6848325079464358 | 0.06147944896885101 | 0.15447154471544716 | 0.9927877391565662 | 0.2087912087912088 | 0.8455284552845529 | 0.007212260843433837 | 0.013597681420013278 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975011944 | 0.009648054648798091 | 0.0 | null |
| B0 | low_count_shared | 101 | 6 | 0.9070175438596492 | 0.28411306042884993 | 1.0 | 0.3157894736842105 |
| B0 | strictly_unseen | 4230 | 59 | 0.5340059897029124 | 0.039676211765556094 | 0.22033898305084745 | 0.16455696202531644 |
| B0 | inha_fabg1_wild_type | 10106 | 123 | 0.5193450817609448 | 0.04558749174034417 | 0.21951219512195122 | 0.21774193548387097 |
| B1 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975011944 | 0.009648054648798091 | 0.0 | null |
| B1 | low_count_shared | 101 | 6 | 0.9017543859649124 | 0.2553688141923436 | 1.0 | 0.3157894736842105 |
| B1 | strictly_unseen | 4230 | 59 | 0.535076740528833 | 0.06906239469501672 | 0.22033898305084745 | 0.16455696202531644 |
| B1 | inha_fabg1_wild_type | 10106 | 123 | 0.5201460368805831 | 0.06993015963912796 | 0.21951219512195122 | 0.21951219512195122 |
| B2 | uncatalogued_non_truncating | 3998 | 45 | 0.8425499620541361 | 0.06952988571067344 | 0.0 | null |
| B2 | low_count_shared | 101 | 6 | 0.8666666666666667 | 0.22129132042925145 | 0.6666666666666666 | 0.26666666666666666 |
| B2 | strictly_unseen | 4230 | 59 | 0.863425427386027 | 0.10899086487396428 | 0.1016949152542373 | 0.25 |
| B2 | inha_fabg1_wild_type | 10106 | 123 | 0.7671268799235121 | 0.10288793772354546 | 0.13821138211382114 | 0.3269230769230769 |
| B3 | uncatalogued_non_truncating | 3998 | 45 | 0.8404812097703571 | 0.07092884369442638 | 0.0 | null |
| B3 | low_count_shared | 101 | 6 | 0.8596491228070176 | 0.20577905491698595 | 0.6666666666666666 | 0.23529411764705882 |
| B3 | strictly_unseen | 4230 | 59 | 0.8649899020273153 | 0.12130059657070646 | 0.1864406779661017 | 0.16923076923076924 |
| B3 | inha_fabg1_wild_type | 10106 | 123 | 0.7802072466282111 | 0.10312338720530104 | 0.17886178861788618 | 0.19469026548672566 |
| B4 | uncatalogued_non_truncating | 3998 | 45 | 0.8503077831183068 | 0.05402437497937167 | 0.0 | null |
| B4 | low_count_shared | 101 | 6 | 0.8447368421052631 | 0.18589219875984583 | 0.6666666666666666 | 0.23529411764705882 |
| B4 | strictly_unseen | 4230 | 59 | 0.8515496426089748 | 0.0716455366602883 | 0.13559322033898305 | 0.13333333333333333 |
| B4 | inha_fabg1_wild_type | 10106 | 123 | 0.6848325079464358 | 0.06147944896885101 | 0.15447154471544716 | 0.2087912087912088 |
| B5 | uncatalogued_non_truncating | 3998 | 45 | 0.8503077831183068 | 0.05402437497937167 | 0.0 | null |
| B5 | low_count_shared | 101 | 6 | 0.8447368421052631 | 0.18589219875984583 | 0.6666666666666666 | 0.23529411764705882 |
| B5 | strictly_unseen | 4230 | 59 | 0.8515496426089748 | 0.0716455366602883 | 0.13559322033898305 | 0.13333333333333333 |
| B5 | inha_fabg1_wild_type | 10106 | 123 | 0.6848325079464358 | 0.06147944896885101 | 0.15447154471544716 | 0.2087912087912088 |
| full | uncatalogued_non_truncating | 3998 | 45 | 0.8503077831183068 | 0.05402437497937167 | 0.0 | null |
| full | low_count_shared | 101 | 6 | 0.8447368421052631 | 0.18589219875984583 | 0.6666666666666666 | 0.23529411764705882 |
| full | strictly_unseen | 4230 | 59 | 0.8515496426089748 | 0.0716455366602883 | 0.13559322033898305 | 0.13333333333333333 |
| full | inha_fabg1_wild_type | 10106 | 123 | 0.6848325079464358 | 0.06147944896885101 | 0.15447154471544716 | 0.2087912087912088 |
## Per-lineage forest

Logistic B0 and the fold's full model have a site-resample AUROC interval when the fold stores one. LightGBM rows are point estimates. L1 is descriptive. L3 is inside the pool and is not a standalone test. Plots: `outputs/stage11/ETH_forest.png`, `outputs/stage11/CFZ_forest.png`, `outputs/stage11/BDQ_forest.png`.

### ETH

| Lineage | n | R | family | rung | AUROC | AUROC CI | AUPRC | sensitivity |
| --- | ---: | ---: | --- | --- | ---: | --- | ---: | ---: |
| L1 | 570 | 122 | logistic | B0 | 0.8349769467213113 | [0.7582078942101302, 0.8997569280154378] | 0.7061639120742244 | 0.6885245901639344 |
| L1 | 570 | 122 | logistic | full | 0.8261764490632318 | [0.7260738101970887, 0.9298963542324544] | 0.6856308569580272 | 0.4016393442622951 |
| L1 | 570 | 122 | lightgbm | B0 | 0.8280060743559718 | None | 0.6871468190742713 | 0.680327868852459 |
| L1 | 570 | 122 | lightgbm | full | 0.8279145930913351 | None | 0.7108557766104099 | 0.4918032786885246 |
| L2 | 3899 | 610 | logistic | B0 | 0.8376433616276809 | [0.7810386944743393, 0.8564168435788136] | 0.5778936399029263 | 0.7524590163934426 |
| L2 | 3899 | 610 | logistic | full | 0.8935978846527669 | [0.8560798854390972, 0.9173471208317814] | 0.6553209351083447 | 0.6557377049180327 |
| L2 | 3899 | 610 | lightgbm | B0 | 0.8341184474826671 | None | 0.5582026308203756 | 0.7475409836065574 |
| L2 | 3899 | 610 | lightgbm | full | 0.882801339786372 | None | 0.6262272596631199 | 0.5934426229508196 |
| L3 | 829 | 49 | logistic | B0 | 0.7047880690737833 | [0.6522997181964573, 0.8900641025641026] | 0.32285658667702444 | 0.4489795918367347 |
| L3 | 829 | 49 | logistic | full | 0.753061224489796 | [0.6436122897742104, 0.8773654897015554] | 0.33152872840249953 | 0.4489795918367347 |
| L3 | 829 | 49 | lightgbm | B0 | 0.7031658817373103 | None | 0.2714053215503473 | 0.4489795918367347 |
| L3 | 829 | 49 | lightgbm | full | 0.7492281527995813 | None | 0.29587311954525547 | 0.42857142857142855 |
| L4 | 5716 | 767 | logistic | B0 | 0.8664408254943581 | [0.8145743977883696, 0.8973707545438446] | 0.669383661916016 | 0.7653194263363755 |
| L4 | 5716 | 767 | logistic | full | 0.8935227982527385 | [0.8840208268703235, 0.9193364776499604] | 0.7010479771433559 | 0.7001303780964798 |
| L4 | 5716 | 767 | lightgbm | B0 | 0.855503449395042 | None | 0.6407667514428688 | 0.7457627118644068 |
| L4 | 5716 | 767 | lightgbm | full | 0.8720700822443685 | None | 0.6503455636105889 | 0.6727509778357236 |
### CFZ

| Lineage | n | R | family | rung | AUROC | AUROC CI | AUPRC | sensitivity |
| --- | ---: | ---: | --- | --- | ---: | --- | ---: | ---: |
| L1 | 538 | 15 | logistic | B0 | 0.5322498406628425 | [0.3974785259074536, 0.5971041863393138] | 0.09284069998733527 | 0.9333333333333333 |
| L1 | 538 | 15 | logistic | full | 0.6131293817718291 | [0.41639433551198257, 0.7704728950403691] | 0.07349332992411028 | 0.8666666666666667 |
| L1 | 538 | 15 | lightgbm | B0 | 0.5321861057998726 | None | 0.05950736665400193 | 0.9333333333333333 |
| L1 | 538 | 15 | lightgbm | full | 0.5132568514977693 | None | 0.041774584831658634 | 0.3333333333333333 |
| L2 | 3653 | 198 | logistic | B0 | 0.5452023856510109 | [0.4991756416950353, 0.5614112646425511] | 0.09496041720241008 | 0.09595959595959595 |
| L2 | 3653 | 198 | logistic | full | 0.3047120992851817 | [0.25646943389357035, 0.4525451521075806] | 0.08946247235673324 | 0.06565656565656566 |
| L2 | 3653 | 198 | lightgbm | B0 | 0.5452301597742987 | None | 0.09698061922261211 | 0.09595959595959595 |
| L2 | 3653 | 198 | lightgbm | full | 0.5042253212296628 | None | 0.10031405148443454 | 0.04040404040404041 |
| L3 | 681 | 35 | logistic | B0 | 0.5103936311366651 | [0.4984358706986444, 0.5182600347106828] | 0.05468848332284455 | 0.02857142857142857 |
| L3 | 681 | 35 | logistic | full | 0.5933436532507741 | [0.5017045603335402, 0.6358224579424177] | 0.1019738742954809 | 0.08571428571428572 |
| L3 | 681 | 35 | lightgbm | B0 | 0.5104157452454666 | None | 0.05468848332284455 | 0.02857142857142857 |
| L3 | 681 | 35 | lightgbm | full | 0.6046660769570987 | None | 0.0864680509904897 | 0.05714285714285714 |
| L4 | 4935 | 156 | logistic | B0 | 0.500987895761907 | [0.49419239174673957, 0.5050660248949779] | 0.03197727869713685 | 0.01282051282051282 |
| L4 | 4935 | 156 | logistic | full | 0.535599122228124 | [0.4942655558540105, 0.5710934961962513] | 0.051761850383551286 | 0.05128205128205128 |
| L4 | 4935 | 156 | lightgbm | B0 | 0.5009697876929515 | None | 0.03168050756703239 | 0.01282051282051282 |
| L4 | 4935 | 156 | lightgbm | full | 0.522512353727043 | None | 0.03421456211472129 | 0.019230769230769232 |
### BDQ

| Lineage | n | R | family | rung | AUROC | AUROC CI | AUPRC | sensitivity |
| --- | ---: | ---: | --- | --- | ---: | --- | ---: | ---: |
| L1 | 537 | 4 | logistic | B0 | 0.6524390243902439 | [0.5323129712308305, 0.7543409887159886] | 0.2560240963855422 | 1.0 |
| L1 | 537 | 4 | logistic | full | 0.7833020637898687 | [0.6565317513431115, 0.9037234042553193] | 0.15971239981140972 | 1.0 |
| L1 | 537 | 4 | lightgbm | B0 | 0.6524390243902439 | None | 0.2560240963855422 | 1.0 |
| L1 | 537 | 4 | lightgbm | full | 0.6965290806754223 | None | 0.08521039603960397 | 0.5 |
| L2 | 3902 | 59 | logistic | B0 | 0.6391016905048581 | [0.49753554987529625, 0.6740062274723156] | 0.09889930413781721 | 0.288135593220339 |
| L2 | 3902 | 59 | logistic | full | 0.8524215280258625 | [0.5905998579187214, 0.8908851706287612] | 0.19910572082203978 | 0.2542372881355932 |
| L2 | 3902 | 59 | lightgbm | B0 | 0.6391237424857876 | None | 0.09982380336740117 | 0.288135593220339 |
| L2 | 3902 | 59 | lightgbm | full | 0.8548715031071242 | None | 0.1168832133178571 | 0.2033898305084746 |
| L3 | 761 | 25 | logistic | B0 | 0.6193478260869565 | [0.5, 0.6544445927129264] | 0.23925286277454477 | 0.24 |
| L3 | 761 | 25 | logistic | full | 0.755570652173913 | [0.67904218768943, 0.9119270454482965] | 0.40521116483884145 | 0.28 |
| L3 | 761 | 25 | lightgbm | B0 | 0.619375 | None | 0.2421100056316876 | 0.24 |
| L3 | 761 | 25 | lightgbm | full | 0.6395108695652175 | None | 0.1982200330960605 | 0.08 |
| L4 | 5443 | 39 | logistic | B0 | 0.5457590768471597 | [0.4940531385415113, 0.6120620634819744] | 0.012000171610289054 | 0.10256410256410256 |
| L4 | 5443 | 39 | logistic | full | 0.6113752396135815 | [0.524716424881987, 0.6883572922956774] | 0.0421875969624209 | 0.10256410256410256 |
| L4 | 5443 | 39 | lightgbm | B0 | 0.5457163734365807 | None | 0.011711183445863041 | 0.10256410256410256 |
| L4 | 5443 | 39 | lightgbm | full | 0.6157452219628385 | None | 0.0234032929408641 | 0.10256410256410256 |
Bedaquiline L1 has 4 resistant isolates. Its forest interval resamples those rows by site. It is descriptive.

## Binary versus MIC-supervised

The ordinal model is fit on B0 and on the logistic full rung. The ranking score is the linear predictor. A higher ordinal AUROC does not replace the binary primary.

| Drug | rung | binary AUROC | ordinal AUROC | ordinal minus binary | essential agreement |
| --- | --- | ---: | ---: | ---: | ---: |
| ETH | B0 | 0.8418916802517764 | 0.8490651158334727 | 0.0071734355816962525 | 0.8190272075343712 |
| ETH | full | 0.8875928600956108 | 0.77368712007184 | -0.11390574002377074 | 0.8188042465448487 |
| CFZ | B0 | 0.4487349174367169 | 0.5238420296903585 | 0.07510711225364164 | 0.8558487498549653 |
| CFZ | full | 0.40243376409828846 | 0.5228095544130249 | 0.12037579031473644 | 0.8464881975904865 |
| BDQ | B0 | 0.5196174960848076 | 0.6044035022139262 | 0.08478600612911869 | 0.8150850831391147 |
| BDQ | full | 0.6789224608663997 | 0.7050978533425523 | 0.026175392476152526 | 0.8147808603468794 |

## Leaky WHO v2 reference

Labelled leaky. Not a feature. `outputs/stage11/leaky_reference.json`. Promoter bases keep their reference letter. An inhA upstream base that sits nearer fabG1 is named on fabG1. A stop matches a coding indel at that codon. An `LoF` or `deletion` row matches a frameshift or start-loss in that gene. Ambiguous X codons are not stops. This is not a reimplementation of a published WHO sensitivity.

| Drug | grade 1+2 rows | matched keys | n | R | sensitivity | specificity | PPV | called |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ETH | 84 | 35 | 10444 | 1426 | 0.8113604488078542 | 0.9232645819472167 | 0.625743645213629 | 1849 |
| CFZ | 19 | 9 | 9269 | 389 | 0.07455012853470437 | 0.9905405405405405 | 0.25663716814159293 | 113 |
| BDQ | 33 | 16 | 10106 | 123 | 0.2601626016260163 | 0.9877792246819593 | 0.2077922077922078 | 154 |

## Not pre-registered operating points

These rows are descriptive. They are not a success metric and they were not a margin. For a discrete score the walk keeps the lowest threshold whose specificity is still at least the target, so the achieved specificity can stay above 0.90.

### ETH

Leaky reference on the pooled rows: n 10444, resistant 1426, called 1849, sensitivity 0.8113604488078542, specificity 0.9232645819472167, PPV 0.625743645213629.

| Rung | target specificity | achieved sensitivity | achieved specificity | PPV | VME | ME |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| B0 | sensitivity_at_leaky_reference_specificity | 0.7489481065918654 | 0.9313595032157906 | 0.6330764671013633 | 0.25105189340813466 | 0.06864049678420936 |
| B0 | sensitivity_at_specificity_0.90 | 0.7489481065918654 | 0.9313595032157906 | 0.6330764671013633 | 0.25105189340813466 | 0.06864049678420936 |
| full | sensitivity_at_leaky_reference_specificity | 0.7370266479663394 | 0.9233754712796629 | 0.6033295063145809 | 0.26297335203366057 | 0.0766245287203371 |
| full | sensitivity_at_specificity_0.90 | 0.8043478260869565 | 0.9004213794632956 | 0.560880195599022 | 0.1956521739130435 | 0.09957862053670437 |
### CFZ

Leaky reference on the pooled rows: n 9269, resistant 389, called 113, sensitivity 0.07455012853470437, specificity 0.9905405405405405, PPV 0.25663716814159293.

| Rung | target specificity | achieved sensitivity | achieved specificity | PPV | VME | ME |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| B0 | sensitivity_at_leaky_reference_specificity | 0.017994858611825194 | 0.9929054054054054 | 0.1 | 0.9820051413881749 | 0.007094594594594595 |
| B0 | sensitivity_at_specificity_0.90 | 0.017994858611825194 | 0.9929054054054054 | 0.1 | 0.9820051413881749 | 0.007094594594594595 |
| full | sensitivity_at_leaky_reference_specificity | 0.04627249357326478 | 0.9905405405405405 | 0.17647058823529413 | 0.9537275064267352 | 0.00945945945945946 |
| full | sensitivity_at_specificity_0.90 | 0.09768637532133675 | 0.9700450450450451 | 0.125 | 0.9023136246786633 | 0.029954954954954954 |
### BDQ

Leaky reference on the pooled rows: n 10106, resistant 123, called 154, sensitivity 0.2601626016260163, specificity 0.9877792246819593, PPV 0.2077922077922078.

| Rung | target specificity | achieved sensitivity | achieved specificity | PPV | VME | ME |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| B0 | sensitivity_at_leaky_reference_specificity | 0.21951219512195122 | 0.9902834819192627 | 0.21774193548387097 | 0.7804878048780488 | 0.009716518080737254 |
| B0 | sensitivity_at_specificity_0.90 | 0.21951219512195122 | 0.9902834819192627 | 0.21774193548387097 | 0.7804878048780488 | 0.009716518080737254 |
| full | sensitivity_at_leaky_reference_specificity | 0.07317073170731707 | 0.98828007612942 | 0.07142857142857142 | 0.926829268292683 | 0.011719923870579987 |
| full | sensitivity_at_specificity_0.90 | 0.36585365853658536 | 0.9673444856255634 | 0.12129380053908356 | 0.6341463414634146 | 0.03265551437443654 |
## Tests, commits, and what stays closed

`python3 -m pytest -o addopts=` after the rerun: 142 passed, 5 failed, 1 skipped. The five failures are the existing environmental checks (`test_custodian_outer.py`, `test_stage2_t6.py`, `test_stage3_age.py`, `test_stage5.py`, `test_stage6.py`). They were not weakened.

- `studyF-plan` is `380c841100ae8320b56173faade998cef2f9da6b`.
- `studyF-dev` is the pre-audit result.
- The audit fixes are amendment A42, committed before this rerun. The tag `studyF-audit` points at the commit that records this rerun.
- The sealed-run spec remains written and unexecuted. It needs Freeze 1 and Dr Singh's sign-off. `eval/outer.py` still raises at the Stage 1 boundary. The custodian script was not run.
