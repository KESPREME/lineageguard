# Study F development result

Development folds only. `sealed_files_opened` is false in `outputs/stage11/ETH.json`, `outputs/stage11/CFZ.json`, and `outputs/stage11/BDQ.json`. No file under `data/sealed` was opened. No outer prediction was written. Freeze 1 is not tagged. This pooled L2+L3+L4 result is a development result. It is not a sealed confirmation. It is not a clinical claim. Association is not causation.

The design was fixed in `prereg/StudyF_Plan.md` and `config/studyf.yaml` and tagged `studyF-plan` at `380c841100ae8320b56173faade998cef2f9da6b` before any Study F fit. Ethionamide is the primary drug. Clofazimine is co-primary and uses the same margins. Bedaquiline is descriptive. A bedaquiline number is not an ethionamide or clofazimine success. L3 was already seen for ethambutol, moxifloxacin, and levofloxacin. It was not a Study E or Study E2 target for ethionamide, clofazimine, or bedaquiline. L3 stays in the pool and is not judged alone.

Every metric below is copied from `outputs/stage11`. The attached reviews were treated as claims. Their guessed margins and effect sizes are not results and are not the margins used here.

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
- Full model: within each fold and family, B4 versus B5 by mean source inner-CV AUROC. A tie, or a missing B4 score, selects B5. Target labels are not used for that choice. The JSON keys `primary_logistic_B5_vs_B0` and `lightgbm_B5_vs_B0` store the full model versus B0. On ethionamide the logistic full model is B4 in every fold. On clofazimine the logistic full model is B5 on L2, L3, and L4. On bedaquiline the logistic full model is B4 on L2 and B5 on L3 and L4.
- Primary margins, the same for ethionamide and clofazimine: sensitivity gain at least 0.03, AUROC gain at least 0.02, AUPRC gain at least 0.02. The sensitivity rule also requires the site-resample 95% lower bound and the wild Rademacher 95% lower bound to be greater than 0. The AUROC and AUPRC rules require the site-resample 95% lower bound to be greater than 0. All three are required. The primary family is logistic. A LightGBM pass would not be an ethionamide success. These margins are not a clinical-utility threshold.
- Tier 2, logistic only, uncatalogued-non-truncating stratum: B5 versus B1, and B4 versus B2, each a ΔAUROC of at least 0.02 with a site-resample lower bound greater than 0. If B4 does not beat B2, the protein-model claim is dropped.
- Operating point: the lowest score whose specificity is at least the de-leaked rule's specificity on the same comparison rows. The bootstrap holds that threshold fixed. Very-major error is resistant isolates called susceptible, divided by all resistant isolates. Major error is the complementary rate among susceptible isolates. There is no abstention.
- Bootstrap: 2000 replicates, seed 20261114. Site key is lineage|site. A replicate with fewer than 5 positives or 5 negatives is skipped.
- ESM-2 `facebook/esm2_t12_35M_UR50D` is a protein model. It was used for masked-marginal log-likelihood ratios, alternate minus reference, with no phenotype in the score. Grok 4.7 is the only LLM editor. No other language model was called.
- Optional arms not fit: structure-smoothed ridge, empirical-Bayes residue prior, bivariate clofazimine-plus-bedaquiline ordinal model. The multiplicative gate was fit for clofazimine and bedaquiline and has no success rule.
- Calibration slope was named in the plan and was not computed. Brier score of the probabilities is stored on each rung.
- The solver logs record sklearn `ConvergenceWarning` at the pre-specified `max_iter` of 200: 103 warnings on the ethionamide run, 202 on clofazimine, 220 on bedaquiline. `max_iter` was not raised after those warnings.

## Cohort and strata

An isolate can sit in more than one stratum. `inha_fabg1_wild_type` is a co-primary stratum for ethionamide. On clofazimine and bedaquiline those two genes are not in the call set, so the count equals the lineage count and is not a tested stratum.

### ETH

Rows 11014. Stamp 2026-11-14T07:51:56.551883+00:00. ESM status `fit:facebook/esm2_t12_35M_UR50D:481`. Genes scored: ethA, ethR, fabG1, inhA, mshA. Protein-model claim: `dropped`. Leaky key count 82.

| Lineage | n | R | S | uncatalogued-non-truncating | low-count shared | strictly unseen | inhA/fabG1 wild-type |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L1 | 570 | 122 | 448 | 188 | 3 | 195 | 464 |
| L2 | 3899 | 610 | 3289 | 2998 | 131 | 3119 | 3325 |
| L3 | 829 | 49 | 780 | 56 | 17 | 75 | 776 |
| L4 | 5716 | 767 | 4949 | 1417 | 201 | 1499 | 4974 |

| Fold | logistic full | LightGBM full | catalogued variants | clade markers | missing-codon weights | leaky carrier rate | rule specificity |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| L2 | B4 | B5 | 25 | 2 | 495 | 0.015645037189 | 0.901185770751 |
| L3 | B4 | B5 | 38 | 3 | 495 | 0.00241254523522 | 0.948717948718 |
| L4 | B4 | B5 | 24 | 2 | 495 | 0.00454863540938 | 0.948676500303 |
| L1 | B4 | B5 | 41 | 2 | 495 | 0.019298245614 | 0.973214285714 |

### CFZ

Rows 9807. Stamp 2026-11-14T08:07:17.524040+00:00. ESM status `fit:facebook/esm2_t12_35M_UR50D:725`. Genes scored: Rv0678, Rv1979c, atpE, mmpL5, mmpS5, pepQ. Protein-model claim: `kept`. Leaky key count 17.

| Lineage | n | R | S | uncatalogued-non-truncating | low-count shared | strictly unseen | inhA/fabG1 wild-type |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L1 | 538 | 15 | 523 | 38 | 39 | 7 | 538 |
| L2 | 3653 | 198 | 3455 | 3115 | 25 | 3143 | 3653 |
| L3 | 681 | 35 | 646 | 122 | 26 | 137 | 681 |
| L4 | 4935 | 156 | 4779 | 524 | 80 | 678 | 4935 |

| Fold | logistic full | LightGBM full | catalogued variants | clade markers | missing-codon weights | leaky carrier rate | rule specificity |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| L2 | B5 | B5 | 3 | 4 | 101 | 0.00136873802354 | 0.994500723589 |
| L3 | B5 | B5 | 5 | 4 | 101 | 0.0014684287812 | 0.99226006192 |
| L4 | B5 | B5 | 4 | 1 | 101 | 0.00182370820669 | 0.989119062565 |
| L1 | B4 | B5 | 6 | 2 | 101 | 0 | 0.0726577437859 |

### BDQ

Rows 10643. Stamp 2026-11-14T08:36:28.829565+00:00. ESM status `fit:facebook/esm2_t12_35M_UR50D:744`. Genes scored: Rv0678, Rv1979c, atpE, mmpL5, mmpS5, pepQ. Protein-model claim: `kept`. Leaky key count 31.

| Lineage | n | R | S | uncatalogued-non-truncating | low-count shared | strictly unseen | inhA/fabG1 wild-type |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L1 | 537 | 4 | 533 | 38 | 38 | 6 | 537 |
| L2 | 3902 | 59 | 3843 | 3303 | 30 | 3337 | 3902 |
| L3 | 761 | 25 | 736 | 131 | 22 | 147 | 761 |
| L4 | 5443 | 39 | 5404 | 564 | 49 | 746 | 5443 |

| Fold | logistic full | LightGBM full | catalogued variants | clade markers | missing-codon weights | leaky carrier rate | rule specificity |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| L2 | B4 | B5 | 4 | 3 | 125 | 0.00230650948232 | 0.990111891751 |
| L3 | B5 | B5 | 6 | 3 | 125 | 0.00394218134034 | 0.998641304348 |
| L4 | B5 | B5 | 4 | 1 | 125 | 0.00312327760426 | 0.989267209474 |
| L1 | B5 | B5 | 7 | 1 | 125 | 0 | 0.0731707317073 |

## Primary and Tier 2

Pass/fail uses the pre-specified rule. The ethionamide and clofazimine logistic rows are the success tests. LightGBM is co-reported. Bedaquiline uses the same arithmetic and is descriptive.

### Ethionamide logistic full versus B0 — primary, FAIL

passes `0`. n 10444. resistant 1426. rule specificity 0.931359503216.

- Δsensitivity site: -0.0785413744741 [-0.17214815631981029, 0.05573254677432065] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: -0.0785413744741 [-0.521296158055963, 0.03813952392730527] wild_cluster_rademacher sites=26 replicates=None
- ΔAUROC: 0.042077680388 [0.017387772894345312, 0.08855025570595021] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.0183871913212 [-0.017656225004692713, 0.08007488609872841] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.841891680252, AUPRC 0.627664900819, sensitivity 0.748948106592, specificity 0.931359503216, PPV 0.633076467101, VME 0.251051893408, ME 0.0686404967842, Brier 0.0670574063193.
- Candidate AUROC 0.88396936064, AUPRC 0.64605209214, sensitivity 0.670406732118, specificity 0.932801064538, PPV 0.612035851472, VME 0.329593267882, ME 0.0671989354624, Brier 0.070377352531.

### Ethionamide LightGBM full versus B0 — co-reported, FAIL

passes `0`. n 10444. resistant 1426. rule specificity 0.931359503216.

- Δsensitivity site: -0.123422159888 [-0.22102605205687129, -0.04988141315817728] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: -0.123422159888 [-0.5909245682458121, -0.029694411323150177] wild_cluster_rademacher sites=26 replicates=None
- ΔAUROC: 0.0405013177634 [0.020794280001931675, 0.0793199378951514] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.0317020898957 [0.011037217980730124, 0.0655279922980648] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.835671690747, AUPRC 0.597389113935, sensitivity 0.736325385694, specificity 0.93246839654, PPV 0.632911392405, VME 0.263674614306, ME 0.0675316034597, Brier 0.0692179205964.
- Candidate AUROC 0.87617300851, AUPRC 0.62909120383, sensitivity 0.612903225806, specificity 0.935905965846, PPV 0.601928374656, VME 0.387096774194, ME 0.0640940341539, Brier 0.0703655239581.

### Ethionamide inhA/fabG1 wild-type, logistic full versus B0 — co-primary stratum, FAIL

passes `0`. n 9075. resistant 491. rule specificity 0.968662628145.

- Δsensitivity site: -0.050916496945 [-0.17380131100583893, 0.12862542496245588] site_cluster_resample sites=28 replicates=2000
- Δsensitivity wild: -0.050916496945 [-0.10956668834226932, 0.05251692459009534] wild_cluster_rademacher sites=23 replicates=None
- ΔAUROC: 0.129367762312 [0.06891168420313412, 0.22959313873219803] site_cluster_resample sites=28 replicates=2000
- ΔAUPRC: 0.0735618796392 [0.033716327800489825, 0.14673611723375146] site_cluster_resample sites=28 replicates=2000
- Baseline AUROC 0.625856398396, AUPRC 0.172193096919, sensitivity 0.366598778004, specificity 0.968662628145, PPV 0.400890868597, VME 0.633401221996, ME 0.0313373718546, Brier 0.0460841168691.
- Candidate AUROC 0.755224160708, AUPRC 0.245754976558, sensitivity 0.315682281059, specificity 0.969944082013, PPV 0.375302663438, VME 0.684317718941, ME 0.030055917987, Brier 0.0461838014768.

### Ethionamide Tier 2 B5 versus B1, uncatalogued-non-truncating — PASS

passes `1`. n 4471. resistant 239. rule specificity 1.

- Δsensitivity site: 0.00418410041841 [0.0, 0.012987012987012988] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: 0.00418410041841 [-0.0014124293785310734, 0.00550314465408805] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: 0.182954536467 [0.10436929912698907, 0.3146078615729986] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.144725574769 [0.07880913521380442, 0.2621411810518472] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.534198495622, AUPRC 0.0572156945802, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0508644023981.
- Candidate AUROC 0.717153032089, AUPRC 0.20194126935, sensitivity 0.00418410041841, specificity 1, PPV 1, VME 0.995815899582, ME 0, Brier 0.0499990252747.

### Ethionamide Tier 2 B4 versus B2, uncatalogued-non-truncating — FAIL, protein-model claim dropped

passes `0`. n 4471. resistant 239. rule specificity 1.

- Δsensitivity site: 0.00418410041841 [0.0, 0.012987012987012988] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: 0.00418410041841 [-0.0014124293785310734, 0.00550314465408805] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: -0.0310831599845 [-0.08599855924071388, 0.04500578182213243] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.0221519468607 [-0.011667383606074895, 0.08570300941836366] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.748318252644, AUPRC 0.18004391062, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0529429622683.
- Candidate AUROC 0.717235092659, AUPRC 0.202195857481, sensitivity 0.00418410041841, specificity 1, PPV 1, VME 0.995815899582, ME 0, Brier 0.0499339033966.

### Clofazimine logistic full versus B0 — co-primary, FAIL

passes `0`. n 9269. resistant 389. rule specificity 0.991441441441.

- Δsensitivity site: 0.0282776349614 [0.010356152195530434, 0.05092937352245861] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: 0.0282776349614 [0.002324481453862515, 0.044104604710665324] wild_cluster_rademacher sites=25 replicates=None
- ΔAUROC: -0.0419209858959 [-0.20722318954075136, 0.10814302125569435] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.0193159008462 [0.0019108727424537756, 0.032401359276396584] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.448734917437, AUPRC 0.0383609509724, sensitivity 0.0179948586118, specificity 0.992905405405, PPV 0.1, VME 0.982005141388, ME 0.00709459459459, Brier 0.0403174524207.
- Candidate AUROC 0.406813931541, AUPRC 0.0576768518186, sensitivity 0.0462724935733, specificity 0.991441441441, PPV 0.191489361702, VME 0.953727506427, ME 0.00855855855856, Brier 0.0409512657907.

### Clofazimine LightGBM full versus B0 — co-reported, FAIL

passes `0`. n 9269. resistant 389. rule specificity 0.991441441441.

- Δsensitivity site: -0.0334190231362 [-0.08039384719405004, 0.011908347676419946] site_cluster_resample sites=29 replicates=2000
- Δsensitivity wild: -0.0334190231362 [-0.04001474561227713, 0.03225727612982516] wild_cluster_rademacher sites=25 replicates=None
- ΔAUROC: 0.00979758678987 [-0.11028507742632936, 0.15123470503037548] site_cluster_resample sites=29 replicates=2000
- ΔAUPRC: 0.000215459484317 [-0.02700326969175249, 0.03090541236888848] site_cluster_resample sites=29 replicates=2000
- Baseline AUROC 0.468684140439, AUPRC 0.0479538885552, sensitivity 0.0565552699229, specificity 0.991441441441, PPV 0.224489795918, VME 0.943444730077, ME 0.00855855855856, Brier 0.0404587945531.
- Candidate AUROC 0.478481727229, AUPRC 0.0481693480395, sensitivity 0.0231362467866, specificity 0.994031531532, PPV 0.145161290323, VME 0.976863753213, ME 0.00596846846847, Brier 0.0424156998715.

### Clofazimine Tier 2 B5 versus B1 — FAIL

passes `0`. n 3761. resistant 159. rule specificity 1.

- Δsensitivity site: 0 [0.0, 0.0] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: 0 [0.0, 0.0] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: -0.0591346875775 [-0.16629007021641956, 0.15616820247154842] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.0325174011732 [0.006503072026290346, 0.1140817491910796] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.492257096861, AUPRC 0.0416467921258, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0405677555016.
- Candidate AUROC 0.433122409283, AUPRC 0.074164193299, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0413972131343.

### Clofazimine Tier 2 B4 versus B2 — PASS on its own AUROC rule

passes `1`. n 3761. resistant 159. rule specificity 1.

- Δsensitivity site: -0.0062893081761 [-0.02857142857142857, 0.0] site_cluster_resample sites=26 replicates=2000
- Δsensitivity wild: -0.0062893081761 [-0.024794745484400638, 0.0013661202185792345] wild_cluster_rademacher sites=16 replicates=None
- ΔAUROC: 0.0315958290118 [0.008356631316926082, 0.09089175252278002] site_cluster_resample sites=26 replicates=2000
- ΔAUPRC: 0.0137413314513 [-0.006633940219441794, 0.035198784726828296] site_cluster_resample sites=26 replicates=2000
- Baseline AUROC 0.402977556145, AUPRC 0.0620588941356, sensitivity 0.0062893081761, specificity 1, PPV 1, VME 0.993710691824, ME 0, Brier 0.0400974961061.
- Candidate AUROC 0.434573385156, AUPRC 0.0758002255869, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0415739174044.

### Bedaquiline logistic full versus B0 — descriptive, the same conjunction is false

passes `0`. n 10106. resistant 123. rule specificity 0.990283481919.

- Δsensitivity site: -0.162601626016 [-0.26631340579710144, 0.0] site_cluster_resample sites=30 replicates=2000
- Δsensitivity wild: -0.162601626016 [-0.18803418803418803, 0.11373015873015739] wild_cluster_rademacher sites=21 replicates=None
- ΔAUROC: 0.177326251375 [0.11580640669107281, 0.2567403942338376] site_cluster_resample sites=30 replicates=2000
- ΔAUPRC: 0.00425860406846 [-0.012835169136893913, 0.037907323592355706] site_cluster_resample sites=30 replicates=2000
- Baseline AUROC 0.519617496085, AUPRC 0.054083789752, sensitivity 0.219512195122, specificity 0.990283481919, PPV 0.217741935484, VME 0.780487804878, ME 0.00971651808074, Brier 0.0117623144203.
- Candidate AUROC 0.69694374746, AUPRC 0.0583423938205, sensitivity 0.0569105691057, specificity 0.990383652209, PPV 0.0679611650485, VME 0.943089430894, ME 0.00961634779125, Brier 0.013444492868.

### Bedaquiline LightGBM full versus B0 — descriptive

passes `0`. n 10106. resistant 123. rule specificity 0.990283481919.

- Δsensitivity site: -0.162601626016 [-0.28227398132427844, 0.03333333333333333] site_cluster_resample sites=30 replicates=2000
- Δsensitivity wild: -0.162601626016 [-0.20481371981323443, 0.16420842067511315] wild_cluster_rademacher sites=21 replicates=None
- ΔAUROC: 0.169977986968 [0.10091901602405955, 0.28766992674942327] site_cluster_resample sites=30 replicates=2000
- ΔAUPRC: 0.00385396370275 [-0.012799624449251116, 0.01901298496612669] site_cluster_resample sites=30 replicates=2000
- Baseline AUROC 0.519345081761, AUPRC 0.0455874917403, sensitivity 0.219512195122, specificity 0.990283481919, PPV 0.217741935484, VME 0.780487804878, ME 0.00971651808074, Brier 0.0122976066981.
- Candidate AUROC 0.689323068729, AUPRC 0.0494414554431, sensitivity 0.0569105691057, specificity 0.990483822498, PPV 0.0686274509804, VME 0.943089430894, ME 0.00951617750175, Brier 0.0137370871685.

### Bedaquiline Tier 2 B5 versus B1 — descriptive

passes `1`. n 3998. resistant 45. rule specificity 1.

- Δsensitivity site: 0 [0.0, 0.0] site_cluster_resample sites=27 replicates=2000
- Δsensitivity wild: 0 [0.0, 0.0] wild_cluster_rademacher sites=13 replicates=None
- ΔAUROC: 0.409646681845 [0.23685578943944424, 0.5137328729209457] site_cluster_resample sites=27 replicates=2000
- ΔAUPRC: 0.050328784227 [0.022858089270459913, 0.09778804969969379] site_cluster_resample sites=27 replicates=2000
- Baseline AUROC 0.41149056975, AUPRC 0.0096480546488, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0111423013697.
- Candidate AUROC 0.821137251595, AUPRC 0.0599768388758, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0145900032937.

### Bedaquiline Tier 2 B4 versus B2 — descriptive

passes `1`. n 3998. resistant 45. rule specificity 1.

- Δsensitivity site: 0 [0.0, 0.0] site_cluster_resample sites=27 replicates=2000
- Δsensitivity wild: 0 [0.0, 0.0] wild_cluster_rademacher sites=13 replicates=None
- ΔAUROC: 0.0376422969896 [0.004710540154863535, 0.0894992041853188] site_cluster_resample sites=27 replicates=2000
- ΔAUPRC: 0.00672413551812 [-0.019791484849982267, 0.028126681796358795] site_cluster_resample sites=27 replicates=2000
- Baseline AUROC 0.782809118251, AUPRC 0.0523382811502, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0155043753584.
- Candidate AUROC 0.82045141524, AUPRC 0.0590624166683, sensitivity 0, specificity 1, PPV null, VME 1, ME 0, Brier 0.0148560902975.

Ethionamide primary: the AUROC gain clears 0.02 and its site-resample lower bound is greater than 0. The sensitivity difference is negative. The AUPRC point is below 0.02 and its interval includes values below 0. The conjunction fails.

Clofazimine primary: the sensitivity point is below 0.03. Its site and wild intervals are above 0. The AUROC difference is negative. The AUPRC point is below 0.02. The conjunction fails. The Tier 2 B4-versus-B2 AUROC rule passes, so the pre-committed drop rule does not fire for clofazimine. That Tier 2 pass is not the co-primary result.

Ethionamide Tier 2 B5 versus B1 passes on AUROC inside the uncatalogued-non-truncating stratum. B4 versus B2 does not. The protein-model claim is dropped for ethionamide. On that stratum the de-leaked rule calls no one resistant, so rule specificity is 1 and sensitivity at that floor is near 0 for every rung. The Tier 2 rule is AUROC only.

## Ladder

Pooled L2+L3+L4 point estimates. Stratum cells do not have stored intervals. The intervals for the pre-specified contrasts are in the section above. Forest AUROC intervals are in the next section.

### ETH logistic

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.841891680252 | 0.627664900819 | 0.748948106592 | 0.931359503216 | 0.633076467101 | 0.251051893408 | 0.0686404967842 | 0.0670574063193 |
| B1 | 0.841890669339 | 0.627660817922 | 0.748948106592 | 0.931359503216 | 0.633076467101 | 0.251051893408 | 0.0686404967842 | 0.0670499033726 |
| B2 | 0.901230459449 | 0.681021449781 | 0.708976157083 | 0.942115768463 | 0.659491193738 | 0.291023842917 | 0.0578842315369 | 0.0673377151506 |
| B3 | 0.899286941156 | 0.684553109924 | 0.72159887798 | 0.936571301841 | 0.642723297939 | 0.27840112202 | 0.0634286981592 | 0.0662111975426 |
| B4 | 0.88396936064 | 0.64605209214 | 0.670406732118 | 0.932801064538 | 0.612035851472 | 0.329593267882 | 0.0671989354624 | 0.070377352531 |
| B5 | 0.883710333735 | 0.64530714746 | 0.670406732118 | 0.932801064538 | 0.612035851472 | 0.329593267882 | 0.0671989354624 | 0.0705420700952 |
| full | 0.88396936064 | 0.64605209214 | 0.670406732118 | 0.932801064538 | 0.612035851472 | 0.329593267882 | 0.0671989354624 | 0.070377352531 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622 | 0.0572156945802 | 0 | null |
| B0 | low_count_shared | 349 | 92 | 0.54688293013 | 0.278128178593 | 0.217391304348 | 0.281690140845 |
| B0 | strictly_unseen | 4693 | 359 | 0.672620325392 | 0.200272722915 | 0.33426183844 | 0.441176470588 |
| B0 | inha_fabg1_wild_type | 9075 | 491 | 0.625856398396 | 0.172193096919 | 0.366598778004 | 0.400890868597 |
| B1 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622 | 0.0572156945802 | 0 | null |
| B1 | low_count_shared | 349 | 92 | 0.54688293013 | 0.278128178593 | 0.217391304348 | 0.281690140845 |
| B1 | strictly_unseen | 4693 | 359 | 0.672620325392 | 0.200272722915 | 0.33426183844 | 0.441176470588 |
| B1 | inha_fabg1_wild_type | 9075 | 491 | 0.625856398396 | 0.172193096919 | 0.366598778004 | 0.400890868597 |
| B2 | uncatalogued_non_truncating | 4471 | 239 | 0.748318252644 | 0.18004391062 | 0 | null |
| B2 | low_count_shared | 349 | 92 | 0.444742852309 | 0.279305023096 | 0.163043478261 | 0.288461538462 |
| B2 | strictly_unseen | 4693 | 359 | 0.789686844835 | 0.276073726881 | 0.272980501393 | 0.408333333333 |
| B2 | inha_fabg1_wild_type | 9075 | 491 | 0.795335256424 | 0.254584498384 | 0.276985743381 | 0.398826979472 |
| B3 | uncatalogued_non_truncating | 4471 | 239 | 0.755656247281 | 0.198158901994 | 0 | null |
| B3 | low_count_shared | 349 | 92 | 0.507591778041 | 0.311772193397 | 0.195652173913 | 0.268656716418 |
| B3 | strictly_unseen | 4693 | 359 | 0.795181392706 | 0.290299893286 | 0.278551532033 | 0.396825396825 |
| B3 | inha_fabg1_wild_type | 9075 | 491 | 0.789806094985 | 0.265264058209 | 0.321792260692 | 0.379807692308 |
| B4 | uncatalogued_non_truncating | 4471 | 239 | 0.717235092659 | 0.202195857481 | 0.00418410041841 | 1 |
| B4 | low_count_shared | 349 | 92 | 0.510129419726 | 0.321159768915 | 0.29347826087 | 0.346153846154 |
| B4 | strictly_unseen | 4693 | 359 | 0.773873228845 | 0.265654271618 | 0.245125348189 | 0.366666666667 |
| B4 | inha_fabg1_wild_type | 9075 | 491 | 0.755224160708 | 0.245754976558 | 0.315682281059 | 0.375302663438 |
| B5 | uncatalogued_non_truncating | 4471 | 239 | 0.717153032089 | 0.20194126935 | 0.00418410041841 | 1 |
| B5 | low_count_shared | 349 | 92 | 0.509241245136 | 0.319165007676 | 0.29347826087 | 0.346153846154 |
| B5 | strictly_unseen | 4693 | 359 | 0.773790318952 | 0.265332727194 | 0.245125348189 | 0.366666666667 |
| B5 | inha_fabg1_wild_type | 9075 | 491 | 0.755249073253 | 0.245994226417 | 0.315682281059 | 0.375302663438 |
| full | uncatalogued_non_truncating | 4471 | 239 | 0.717235092659 | 0.202195857481 | 0.00418410041841 | 1 |
| full | low_count_shared | 349 | 92 | 0.510129419726 | 0.321159768915 | 0.29347826087 | 0.346153846154 |
| full | strictly_unseen | 4693 | 359 | 0.773873228845 | 0.265654271618 | 0.245125348189 | 0.366666666667 |
| full | inha_fabg1_wild_type | 9075 | 491 | 0.755224160708 | 0.245754976558 | 0.315682281059 | 0.375302663438 |

### ETH lightgbm

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.835671690747 | 0.597389113935 | 0.736325385694 | 0.93246839654 | 0.632911392405 | 0.263674614306 | 0.0675316034597 | 0.0692179205964 |
| B1 | 0.835671690747 | 0.597389113935 | 0.736325385694 | 0.93246839654 | 0.632911392405 | 0.263674614306 | 0.0675316034597 | 0.0692179205964 |
| B2 | 0.879375696169 | 0.655134553681 | 0.692847124825 | 0.935129740519 | 0.628099173554 | 0.307152875175 | 0.064870259481 | 0.0694471490337 |
| B3 | 0.875344682304 | 0.65907327621 | 0.676718092567 | 0.939565313817 | 0.639072847682 | 0.323281907433 | 0.0604346861832 | 0.0703655699665 |
| B4 | 0.87617300851 | 0.62909120383 | 0.612903225806 | 0.935905965846 | 0.601928374656 | 0.387096774194 | 0.0640940341539 | 0.0703655239581 |
| B5 | 0.87617300851 | 0.62909120383 | 0.612903225806 | 0.935905965846 | 0.601928374656 | 0.387096774194 | 0.0640940341539 | 0.0703655239581 |
| full | 0.87617300851 | 0.62909120383 | 0.612903225806 | 0.935905965846 | 0.601928374656 | 0.387096774194 | 0.0640940341539 | 0.0703655239581 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622 | 0.0572156945802 | 0 | null |
| B0 | low_count_shared | 349 | 92 | 0.54688293013 | 0.278128178593 | 0.217391304348 | 0.281690140845 |
| B0 | strictly_unseen | 4693 | 359 | 0.672620325392 | 0.200272722915 | 0.33426183844 | 0.441176470588 |
| B0 | inha_fabg1_wild_type | 9075 | 491 | 0.621372258908 | 0.172473210551 | 0.360488798371 | 0.401360544218 |
| B1 | uncatalogued_non_truncating | 4471 | 239 | 0.534198495622 | 0.0572156945802 | 0 | null |
| B1 | low_count_shared | 349 | 92 | 0.54688293013 | 0.278128178593 | 0.217391304348 | 0.281690140845 |
| B1 | strictly_unseen | 4693 | 359 | 0.672620325392 | 0.200272722915 | 0.33426183844 | 0.441176470588 |
| B1 | inha_fabg1_wild_type | 9075 | 491 | 0.621372258908 | 0.172473210551 | 0.360488798371 | 0.401360544218 |
| B2 | uncatalogued_non_truncating | 4471 | 239 | 0.745256305811 | 0.161938261864 | 0 | null |
| B2 | low_count_shared | 349 | 92 | 0.439752156995 | 0.264270094198 | 0.195652173913 | 0.285714285714 |
| B2 | strictly_unseen | 4693 | 359 | 0.785431446373 | 0.279057765211 | 0.261838440111 | 0.401709401709 |
| B2 | inha_fabg1_wild_type | 9075 | 491 | 0.785933499164 | 0.257205731566 | 0.274949083503 | 0.395894428152 |
| B3 | uncatalogued_non_truncating | 4471 | 239 | 0.690641041359 | 0.104771165415 | 0 | null |
| B3 | low_count_shared | 349 | 92 | 0.447978345458 | 0.267319215923 | 0.108695652174 | 0.217391304348 |
| B3 | strictly_unseen | 4693 | 359 | 0.743373314326 | 0.217881241502 | 0.150417827298 | 0.296703296703 |
| B3 | inha_fabg1_wild_type | 9075 | 491 | 0.77035153262 | 0.220933086716 | 0.195519348269 | 0.333333333333 |
| B4 | uncatalogued_non_truncating | 4471 | 239 | 0.711713306072 | 0.130800585289 | 0.00418410041841 | 1 |
| B4 | low_count_shared | 349 | 92 | 0.427000507528 | 0.258158232518 | 0.195652173913 | 0.339622641509 |
| B4 | strictly_unseen | 4693 | 359 | 0.772533494954 | 0.212223008339 | 0.058495821727 | 0.123529411765 |
| B4 | inha_fabg1_wild_type | 9075 | 491 | 0.743233871381 | 0.188268902728 | 0.144602851324 | 0.219814241486 |
| B5 | uncatalogued_non_truncating | 4471 | 239 | 0.711713306072 | 0.130800585289 | 0.00418410041841 | 1 |
| B5 | low_count_shared | 349 | 92 | 0.427000507528 | 0.258158232518 | 0.195652173913 | 0.339622641509 |
| B5 | strictly_unseen | 4693 | 359 | 0.772533494954 | 0.212223008339 | 0.058495821727 | 0.123529411765 |
| B5 | inha_fabg1_wild_type | 9075 | 491 | 0.743233871381 | 0.188268902728 | 0.144602851324 | 0.219814241486 |
| full | uncatalogued_non_truncating | 4471 | 239 | 0.711713306072 | 0.130800585289 | 0.00418410041841 | 1 |
| full | low_count_shared | 349 | 92 | 0.427000507528 | 0.258158232518 | 0.195652173913 | 0.339622641509 |
| full | strictly_unseen | 4693 | 359 | 0.772533494954 | 0.212223008339 | 0.058495821727 | 0.123529411765 |
| full | inha_fabg1_wild_type | 9075 | 491 | 0.743233871381 | 0.188268902728 | 0.144602851324 | 0.219814241486 |

### CFZ logistic

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.448734917437 | 0.0383609509724 | 0.0179948586118 | 0.992905405405 | 0.1 | 0.982005141388 | 0.00709459459459 | 0.0403174524207 |
| B1 | 0.469334340768 | 0.0513309609072 | 0.0565552699229 | 0.991441441441 | 0.224489795918 | 0.943444730077 | 0.00855855855856 | 0.0402138368225 |
| B2 | 0.454412445865 | 0.0657369387337 | 0.0411311053985 | 0.992792792793 | 0.2 | 0.958868894602 | 0.00720720720721 | 0.039999352819 |
| B3 | 0.43019031242 | 0.0592057947823 | 0.0385604113111 | 0.992004504505 | 0.174418604651 | 0.961439588689 | 0.0079954954955 | 0.0404057675931 |
| B4 | 0.420729839737 | 0.0582148681912 | 0.0462724935733 | 0.991666666667 | 0.195652173913 | 0.953727506427 | 0.00833333333333 | 0.0409161588537 |
| B5 | 0.406813931541 | 0.0576768518186 | 0.0462724935733 | 0.991441441441 | 0.191489361702 | 0.953727506427 | 0.00855855855856 | 0.0409512657907 |
| full | 0.406813931541 | 0.0576768518186 | 0.0462724935733 | 0.991441441441 | 0.191489361702 | 0.953727506427 | 0.00855855855856 | 0.0409512657907 |
| gate | 0.42177925033 | 0.0583867807456 | 0.0462724935733 | 0.991441441441 | 0.191489361702 | 0.953727506427 | 0.00855855855856 | 0.0409357457369 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3761 | 159 | 0.493606801253 | 0.0417957698678 | 0 | null |
| B0 | low_count_shared | 131 | 14 | 0.348595848596 | 0.103109241909 | 0 | 0 |
| B0 | strictly_unseen | 3958 | 174 | 0.498191872615 | 0.0424519353127 | 0.0114942528736 | 0.0454545454545 |
| B0 | inha_fabg1_wild_type | 9269 | 389 | 0.448734917437 | 0.0383609509724 | 0.0179948586118 | 0.1 |
| B1 | uncatalogued_non_truncating | 3761 | 159 | 0.492257096861 | 0.0416467921258 | 0 | null |
| B1 | low_count_shared | 131 | 14 | 0.581807081807 | 0.174636180682 | 0.571428571429 | 0.170212765957 |
| B1 | strictly_unseen | 3958 | 174 | 0.513140628417 | 0.0698742562763 | 0.0977011494253 | 0.239436619718 |
| B1 | inha_fabg1_wild_type | 9269 | 389 | 0.469334340768 | 0.0513309609072 | 0.0565552699229 | 0.224489795918 |
| B2 | uncatalogued_non_truncating | 3761 | 159 | 0.402977556145 | 0.0620588941356 | 0.0062893081761 | 1 |
| B2 | low_count_shared | 131 | 14 | 0.529609279609 | 0.172056102276 | 0.214285714286 | 0.157894736842 |
| B2 | strictly_unseen | 3958 | 174 | 0.44036369104 | 0.0918629572047 | 0.0747126436782 | 0.19696969697 |
| B2 | inha_fabg1_wild_type | 9269 | 389 | 0.454412445865 | 0.0657369387337 | 0.0411311053985 | 0.2 |
| B3 | uncatalogued_non_truncating | 3761 | 159 | 0.434270443744 | 0.0652070397017 | 0 | null |
| B3 | low_count_shared | 131 | 14 | 0.530525030525 | 0.177281301074 | 0.142857142857 | 0.117647058824 |
| B3 | strictly_unseen | 3958 | 174 | 0.47924640349 | 0.08757923468 | 0.0689655172414 | 0.181818181818 |
| B3 | inha_fabg1_wild_type | 9269 | 389 | 0.43019031242 | 0.0592057947823 | 0.0385604113111 | 0.174418604651 |
| B4 | uncatalogued_non_truncating | 3761 | 159 | 0.434573385156 | 0.0758002255869 | 0 | null |
| B4 | low_count_shared | 131 | 14 | 0.503052503053 | 0.194286951848 | 0.214285714286 | 0.0714285714286 |
| B4 | strictly_unseen | 3958 | 174 | 0.42441025127 | 0.0831261499068 | 0.0862068965517 | 0.217391304348 |
| B4 | inha_fabg1_wild_type | 9269 | 389 | 0.420729839737 | 0.0582148681912 | 0.0462724935733 | 0.195652173913 |
| B5 | uncatalogued_non_truncating | 3761 | 159 | 0.433122409283 | 0.074164193299 | 0 | null |
| B5 | low_count_shared | 131 | 14 | 0.494505494505 | 0.19246046783 | 0.214285714286 | 0.0714285714286 |
| B5 | strictly_unseen | 3958 | 174 | 0.419557696046 | 0.0833830398149 | 0.0804597701149 | 0.215384615385 |
| B5 | inha_fabg1_wild_type | 9269 | 389 | 0.406813931541 | 0.0576768518186 | 0.0462724935733 | 0.191489361702 |
| full | uncatalogued_non_truncating | 3761 | 159 | 0.433122409283 | 0.074164193299 | 0 | null |
| full | low_count_shared | 131 | 14 | 0.494505494505 | 0.19246046783 | 0.214285714286 | 0.0714285714286 |
| full | strictly_unseen | 3958 | 174 | 0.419557696046 | 0.0833830398149 | 0.0804597701149 | 0.215384615385 |
| full | inha_fabg1_wild_type | 9269 | 389 | 0.406813931541 | 0.0576768518186 | 0.0462724935733 | 0.191489361702 |
| gate | uncatalogued_non_truncating | 3761 | 159 | 0.433300507405 | 0.074375670739 | 0 | null |
| gate | low_count_shared | 131 | 14 | 0.503052503053 | 0.194286951848 | 0.214285714286 | 0.0714285714286 |
| gate | strictly_unseen | 3958 | 174 | 0.424103454351 | 0.0835590423644 | 0.0804597701149 | 0.215384615385 |
| gate | inha_fabg1_wild_type | 9269 | 389 | 0.42177925033 | 0.0583867807456 | 0.0462724935733 | 0.191489361702 |

### CFZ lightgbm

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.468684140439 | 0.0479538885552 | 0.0565552699229 | 0.991441441441 | 0.224489795918 | 0.943444730077 | 0.00855855855856 | 0.0404587945531 |
| B1 | 0.468696878112 | 0.0484044636033 | 0.0565552699229 | 0.991441441441 | 0.224489795918 | 0.943444730077 | 0.00855855855856 | 0.0404523768105 |
| B2 | 0.423870834202 | 0.0516835614379 | 0.0308483290488 | 0.992792792793 | 0.157894736842 | 0.969151670951 | 0.00720720720721 | 0.0404140106299 |
| B3 | 0.478867186595 | 0.0477754936539 | 0.0308483290488 | 0.994481981982 | 0.196721311475 | 0.969151670951 | 0.00551801801802 | 0.041790047649 |
| B4 | 0.478481727229 | 0.0481693480395 | 0.0231362467866 | 0.994031531532 | 0.145161290323 | 0.976863753213 | 0.00596846846847 | 0.0424156998715 |
| B5 | 0.478481727229 | 0.0481693480395 | 0.0231362467866 | 0.994031531532 | 0.145161290323 | 0.976863753213 | 0.00596846846847 | 0.0424156998715 |
| full | 0.478481727229 | 0.0481693480395 | 0.0231362467866 | 0.994031531532 | 0.145161290323 | 0.976863753213 | 0.00596846846847 | 0.0424156998715 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3761 | 159 | 0.493606801253 | 0.0417957698678 | 0 | null |
| B0 | low_count_shared | 131 | 14 | 0.543956043956 | 0.149397972709 | 0.571428571429 | 0.170212765957 |
| B0 | strictly_unseen | 3958 | 174 | 0.512047854244 | 0.0609303949465 | 0.0977011494253 | 0.239436619718 |
| B0 | inha_fabg1_wild_type | 9269 | 389 | 0.468684140439 | 0.0479538885552 | 0.0565552699229 | 0.224489795918 |
| B1 | uncatalogued_non_truncating | 3761 | 159 | 0.493606801253 | 0.0417957698678 | 0 | null |
| B1 | low_count_shared | 131 | 14 | 0.545177045177 | 0.139224044982 | 0.571428571429 | 0.170212765957 |
| B1 | strictly_unseen | 3958 | 174 | 0.512095696338 | 0.061911139545 | 0.0977011494253 | 0.239436619718 |
| B1 | inha_fabg1_wild_type | 9269 | 389 | 0.468696878112 | 0.0484044636033 | 0.0565552699229 | 0.224489795918 |
| B2 | uncatalogued_non_truncating | 3761 | 159 | 0.415337041965 | 0.0569969141853 | 0 | null |
| B2 | low_count_shared | 131 | 14 | 0.47619047619 | 0.128373662375 | 0.142857142857 | 0.142857142857 |
| B2 | strictly_unseen | 3958 | 174 | 0.464484459673 | 0.0704355026644 | 0.0574712643678 | 0.15873015873 |
| B2 | inha_fabg1_wild_type | 9269 | 389 | 0.423870834202 | 0.0516835614379 | 0.0308483290488 | 0.157894736842 |
| B3 | uncatalogued_non_truncating | 3761 | 159 | 0.444172350092 | 0.0610021999128 | 0 | null |
| B3 | low_count_shared | 131 | 14 | 0.199328449328 | 0.0831321346109 | 0.0714285714286 | 0.0833333333333 |
| B3 | strictly_unseen | 3958 | 174 | 0.433431903234 | 0.0583704200063 | 0.0632183908046 | 0.21568627451 |
| B3 | inha_fabg1_wild_type | 9269 | 389 | 0.478867186595 | 0.0477754936539 | 0.0308483290488 | 0.196721311475 |
| B4 | uncatalogued_non_truncating | 3761 | 159 | 0.444885615608 | 0.0597993698392 | 0 | null |
| B4 | low_count_shared | 131 | 14 | 0.166361416361 | 0.080396323537 | 0.0714285714286 | 0.0714285714286 |
| B4 | strictly_unseen | 3958 | 174 | 0.435827045515 | 0.0596674560335 | 0.0459770114943 | 0.16 |
| B4 | inha_fabg1_wild_type | 9269 | 389 | 0.478481727229 | 0.0481693480395 | 0.0231362467866 | 0.145161290323 |
| B5 | uncatalogued_non_truncating | 3761 | 159 | 0.444885615608 | 0.0597993698392 | 0 | null |
| B5 | low_count_shared | 131 | 14 | 0.166361416361 | 0.080396323537 | 0.0714285714286 | 0.0714285714286 |
| B5 | strictly_unseen | 3958 | 174 | 0.435827045515 | 0.0596674560335 | 0.0459770114943 | 0.16 |
| B5 | inha_fabg1_wild_type | 9269 | 389 | 0.478481727229 | 0.0481693480395 | 0.0231362467866 | 0.145161290323 |
| full | uncatalogued_non_truncating | 3761 | 159 | 0.444885615608 | 0.0597993698392 | 0 | null |
| full | low_count_shared | 131 | 14 | 0.166361416361 | 0.080396323537 | 0.0714285714286 | 0.0714285714286 |
| full | strictly_unseen | 3958 | 174 | 0.435827045515 | 0.0596674560335 | 0.0459770114943 | 0.16 |
| full | inha_fabg1_wild_type | 9269 | 389 | 0.478481727229 | 0.0481693480395 | 0.0231362467866 | 0.145161290323 |

### BDQ logistic

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.519617496085 | 0.054083789752 | 0.219512195122 | 0.990283481919 | 0.217741935484 | 0.780487804878 | 0.00971651808074 | 0.0117623144203 |
| B1 | 0.519499001962 | 0.0521064421843 | 0.219512195122 | 0.990283481919 | 0.217741935484 | 0.780487804878 | 0.00971651808074 | 0.0119418956455 |
| B2 | 0.669761765733 | 0.0526963222938 | 0.0406504065041 | 0.99208654713 | 0.0595238095238 | 0.959349593496 | 0.00791345286988 | 0.0136859035605 |
| B3 | 0.704884482482 | 0.0721854143692 | 0.0487804878049 | 0.992787739157 | 0.0769230769231 | 0.951219512195 | 0.00721226084343 | 0.0122605053874 |
| B4 | 0.695743332771 | 0.0597393830961 | 0.0569105691057 | 0.990383652209 | 0.0679611650485 | 0.943089430894 | 0.00961634779125 | 0.0135128557784 |
| B5 | 0.697385148248 | 0.058418235986 | 0.0487804878049 | 0.990383652209 | 0.0588235294118 | 0.951219512195 | 0.00961634779125 | 0.013447235122 |
| full | 0.69694374746 | 0.0583423938205 | 0.0569105691057 | 0.990383652209 | 0.0679611650485 | 0.943089430894 | 0.00961634779125 | 0.013444492868 |
| gate | 0.697410394418 | 0.0585672564541 | 0.0487804878049 | 0.990383652209 | 0.0588235294118 | 0.951219512195 | 0.00961634779125 | 0.0134566981459 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975 | 0.0096480546488 | 0 | null |
| B0 | low_count_shared | 101 | 6 | 0.90701754386 | 0.284113060429 | 1 | 0.315789473684 |
| B0 | strictly_unseen | 4230 | 59 | 0.534005989703 | 0.0396762117656 | 0.220338983051 | 0.164556962025 |
| B0 | inha_fabg1_wild_type | 10106 | 123 | 0.519617496085 | 0.054083789752 | 0.219512195122 | 0.217741935484 |
| B1 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975 | 0.0096480546488 | 0 | null |
| B1 | low_count_shared | 101 | 6 | 0.919298245614 | 0.321150097466 | 1 | 0.315789473684 |
| B1 | strictly_unseen | 4230 | 59 | 0.534302630349 | 0.0509872194939 | 0.220338983051 | 0.164556962025 |
| B1 | inha_fabg1_wild_type | 10106 | 123 | 0.519499001962 | 0.0521064421843 | 0.219512195122 | 0.217741935484 |
| B2 | uncatalogued_non_truncating | 3998 | 45 | 0.782809118251 | 0.0523382811502 | 0 | null |
| B2 | low_count_shared | 101 | 6 | 0.659649122807 | 0.0937957089839 | 0 | 0 |
| B2 | strictly_unseen | 4230 | 59 | 0.808355920013 | 0.0690830965808 | 0.0508474576271 | 0.0441176470588 |
| B2 | inha_fabg1_wild_type | 10106 | 123 | 0.669761765733 | 0.0526963222938 | 0.0406504065041 | 0.0595238095238 |
| B3 | uncatalogued_non_truncating | 3998 | 45 | 0.823765354021 | 0.0620276118869 | 0 | null |
| B3 | low_count_shared | 101 | 6 | 0.812280701754 | 0.212842712843 | 0.166666666667 | 0.0714285714286 |
| B3 | strictly_unseen | 4230 | 59 | 0.84014523201 | 0.101308565584 | 0.0677966101695 | 0.0645161290323 |
| B3 | inha_fabg1_wild_type | 10106 | 123 | 0.704884482482 | 0.0721854143692 | 0.0487804878049 | 0.0769230769231 |
| B4 | uncatalogued_non_truncating | 3998 | 45 | 0.82045141524 | 0.0590624166683 | 0 | null |
| B4 | low_count_shared | 101 | 6 | 0.829824561404 | 0.169703159041 | 0.166666666667 | 0.0714285714286 |
| B4 | strictly_unseen | 4230 | 59 | 0.835910991552 | 0.0842581588559 | 0.0847457627119 | 0.116279069767 |
| B4 | inha_fabg1_wild_type | 10106 | 123 | 0.695743332771 | 0.0597393830961 | 0.0569105691057 | 0.0679611650485 |
| B5 | uncatalogued_non_truncating | 3998 | 45 | 0.821137251595 | 0.0599768388758 | 0 | null |
| B5 | low_count_shared | 101 | 6 | 0.824561403509 | 0.165389185977 | 0.166666666667 | 0.0714285714286 |
| B5 | strictly_unseen | 4230 | 59 | 0.836374238588 | 0.0804866626859 | 0.0508474576271 | 0.075 |
| B5 | inha_fabg1_wild_type | 10106 | 123 | 0.697385148248 | 0.058418235986 | 0.0487804878049 | 0.0588235294118 |
| full | uncatalogued_non_truncating | 3998 | 45 | 0.820215307643 | 0.0593892782318 | 0 | null |
| full | low_count_shared | 101 | 6 | 0.826315789474 | 0.166336155674 | 0.166666666667 | 0.0714285714286 |
| full | strictly_unseen | 4230 | 59 | 0.835715940168 | 0.0801896087954 | 0.0508474576271 | 0.075 |
| full | inha_fabg1_wild_type | 10106 | 123 | 0.69694374746 | 0.0583423938205 | 0.0569105691057 | 0.0679611650485 |
| gate | uncatalogued_non_truncating | 3998 | 45 | 0.821356494364 | 0.0603032900427 | 0 | null |
| gate | low_count_shared | 101 | 6 | 0.824561403509 | 0.165389185977 | 0.166666666667 | 0.0714285714286 |
| gate | strictly_unseen | 4230 | 59 | 0.836532717838 | 0.0807332485904 | 0.0508474576271 | 0.075 |
| gate | inha_fabg1_wild_type | 10106 | 123 | 0.697410394418 | 0.0585672564541 | 0.0487804878049 | 0.0588235294118 |

### BDQ lightgbm

| Rung | AUROC | AUPRC | sensitivity | specificity | PPV | VME | ME | Brier |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 0.519345081761 | 0.0455874917403 | 0.219512195122 | 0.990283481919 | 0.217741935484 | 0.780487804878 | 0.00971651808074 | 0.0122976066981 |
| B1 | 0.519348339331 | 0.0470656582302 | 0.219512195122 | 0.990283481919 | 0.217741935484 | 0.780487804878 | 0.00971651808074 | 0.012263903525 |
| B2 | 0.767690032405 | 0.0671496608084 | 0.0569105691057 | 0.99218671742 | 0.0823529411765 | 0.943089430894 | 0.00781328258039 | 0.0122816531548 |
| B3 | 0.771071390469 | 0.0693840780576 | 0.0650406504065 | 0.990383652209 | 0.0769230769231 | 0.934959349593 | 0.00961634779125 | 0.0122906823248 |
| B4 | 0.689323068729 | 0.0494414554431 | 0.0569105691057 | 0.990483822498 | 0.0686274509804 | 0.943089430894 | 0.00951617750175 | 0.0137370871685 |
| B5 | 0.689323068729 | 0.0494414554431 | 0.0569105691057 | 0.990483822498 | 0.0686274509804 | 0.943089430894 | 0.00951617750175 | 0.0137370871685 |
| full | 0.689323068729 | 0.0494414554431 | 0.0569105691057 | 0.990483822498 | 0.0686274509804 | 0.943089430894 | 0.00951617750175 | 0.0137370871685 |

| Rung | stratum | n | R | AUROC | AUPRC | sensitivity | PPV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975 | 0.0096480546488 | 0 | null |
| B0 | low_count_shared | 101 | 6 | 0.90701754386 | 0.284113060429 | 1 | 0.315789473684 |
| B0 | strictly_unseen | 4230 | 59 | 0.534005989703 | 0.0396762117656 | 0.220338983051 | 0.164556962025 |
| B0 | inha_fabg1_wild_type | 10106 | 123 | 0.519345081761 | 0.0455874917403 | 0.219512195122 | 0.217741935484 |
| B1 | uncatalogued_non_truncating | 3998 | 45 | 0.41149056975 | 0.0096480546488 | 0 | null |
| B1 | low_count_shared | 101 | 6 | 0.898245614035 | 0.255790620342 | 1 | 0.315789473684 |
| B1 | strictly_unseen | 4230 | 59 | 0.534042561837 | 0.043059762758 | 0.220338983051 | 0.164556962025 |
| B1 | inha_fabg1_wild_type | 10106 | 123 | 0.519348339331 | 0.0470656582302 | 0.219512195122 | 0.217741935484 |
| B2 | uncatalogued_non_truncating | 3998 | 45 | 0.827945020659 | 0.0642163629089 | 0 | null |
| B2 | low_count_shared | 101 | 6 | 0.782456140351 | 0.145922364672 | 0.166666666667 | 0.125 |
| B2 | strictly_unseen | 4230 | 59 | 0.853642381415 | 0.0833616040664 | 0.0847457627119 | 0.0833333333333 |
| B2 | inha_fabg1_wild_type | 10106 | 123 | 0.767690032405 | 0.0671496608084 | 0.0569105691057 | 0.0823529411765 |
| B3 | uncatalogued_non_truncating | 3998 | 45 | 0.850324647947 | 0.0700472626562 | 0 | null |
| B3 | low_count_shared | 101 | 6 | 0.764912280702 | 0.131529886512 | 0 | 0 |
| B3 | strictly_unseen | 4230 | 59 | 0.867602777857 | 0.0850433031907 | 0.0338983050847 | 0.04 |
| B3 | inha_fabg1_wild_type | 10106 | 123 | 0.771071390469 | 0.0693840780576 | 0.0650406504065 | 0.0769230769231 |
| B4 | uncatalogued_non_truncating | 3998 | 45 | 0.841931585013 | 0.053725304266 | 0 | null |
| B4 | low_count_shared | 101 | 6 | 0.8 | 0.150016968326 | 0 | 0 |
| B4 | strictly_unseen | 4230 | 59 | 0.845541653629 | 0.0658216666599 | 0.0508474576271 | 0.0434782608696 |
| B4 | inha_fabg1_wild_type | 10106 | 123 | 0.689323068729 | 0.0494414554431 | 0.0569105691057 | 0.0686274509804 |
| B5 | uncatalogued_non_truncating | 3998 | 45 | 0.841931585013 | 0.053725304266 | 0 | null |
| B5 | low_count_shared | 101 | 6 | 0.8 | 0.150016968326 | 0 | 0 |
| B5 | strictly_unseen | 4230 | 59 | 0.845541653629 | 0.0658216666599 | 0.0508474576271 | 0.0434782608696 |
| B5 | inha_fabg1_wild_type | 10106 | 123 | 0.689323068729 | 0.0494414554431 | 0.0569105691057 | 0.0686274509804 |
| full | uncatalogued_non_truncating | 3998 | 45 | 0.841931585013 | 0.053725304266 | 0 | null |
| full | low_count_shared | 101 | 6 | 0.8 | 0.150016968326 | 0 | 0 |
| full | strictly_unseen | 4230 | 59 | 0.845541653629 | 0.0658216666599 | 0.0508474576271 | 0.0434782608696 |
| full | inha_fabg1_wild_type | 10106 | 123 | 0.689323068729 | 0.0494414554431 | 0.0569105691057 | 0.0686274509804 |

## Per-lineage forest

Logistic B0 and the fold's full model have a site-resample AUROC interval when the fold has at least five sites and both classes. LightGBM rows are point estimates. L1 is descriptive. L3 is inside the pool and is not a standalone test. Plots: `outputs/stage11/ETH_forest.png`, `outputs/stage11/CFZ_forest.png`, `outputs/stage11/BDQ_forest.png`.

### ETH

| Lineage | n | R | family | rung | AUROC | AUROC CI | AUPRC | sensitivity |
| --- | ---: | ---: | --- | --- | ---: | --- | ---: | ---: |
| L1 | 570 | 122 | logistic | B0 | 0.834976946721 | [0.7582078942101302, 0.8997569280154378] | 0.706163912074 | 0.688524590164 |
| L1 | 570 | 122 | logistic | full | 0.825920301522 | [0.7271351501303023, 0.9297406671888345] | 0.682940726347 | 0.426229508197 |
| L1 | 570 | 122 | lightgbm | B0 | 0.828006074356 | None | 0.687146819074 | 0.680327868852 |
| L1 | 570 | 122 | lightgbm | full | 0.828481776932 | None | 0.711858512321 | 0.483606557377 |
| L2 | 3899 | 610 | logistic | B0 | 0.837643361628 | [0.7810386944743393, 0.8564168435788136] | 0.577893639903 | 0.752459016393 |
| L2 | 3899 | 610 | logistic | full | 0.894625153891 | [0.8564379691394812, 0.9197421401713595] | 0.657526937743 | 0.708196721311 |
| L2 | 3899 | 610 | lightgbm | B0 | 0.834118447483 | None | 0.55820263082 | 0.747540983607 |
| L2 | 3899 | 610 | lightgbm | full | 0.885491878044 | None | 0.621652327772 | 0.490163934426 |
| L3 | 829 | 49 | logistic | B0 | 0.704788069074 | [0.6522997181964573, 0.8900641025641026] | 0.322856586677 | 0.448979591837 |
| L3 | 829 | 49 | logistic | full | 0.752380952381 | [0.6433009174902449, 0.8773654897015554] | 0.322355025303 | 0.448979591837 |
| L3 | 829 | 49 | lightgbm | B0 | 0.703165881737 | None | 0.27140532155 | 0.448979591837 |
| L3 | 829 | 49 | lightgbm | full | 0.748273155416 | None | 0.284166499702 | 0.367346938776 |
| L4 | 5716 | 767 | logistic | B0 | 0.866440825494 | [0.8145743977883696, 0.8973707545438446] | 0.669383661916 | 0.765319426336 |
| L4 | 5716 | 767 | logistic | full | 0.889707612168 | [0.8794215893518919, 0.9180970775744405] | 0.687286960271 | 0.70925684485 |
| L4 | 5716 | 767 | lightgbm | B0 | 0.855503449395 | None | 0.640766751443 | 0.745762711864 |
| L4 | 5716 | 767 | lightgbm | full | 0.871447697413 | None | 0.65109596615 | 0.641460234681 |

### CFZ

| Lineage | n | R | family | rung | AUROC | AUROC CI | AUPRC | sensitivity |
| --- | ---: | ---: | --- | --- | ---: | --- | ---: | ---: |
| L1 | 538 | 15 | logistic | B0 | 0.532249840663 | [0.3974785259074536, 0.5971041863393138] | 0.0928406999873 | 0.933333333333 |
| L1 | 538 | 15 | logistic | full | 0.611854684512 | [0.4153050108932462, 0.7698961937716262] | 0.077214798733 | 0.866666666667 |
| L1 | 538 | 15 | lightgbm | B0 | 0.5321861058 | None | 0.059507366654 | 0.933333333333 |
| L1 | 538 | 15 | lightgbm | full | 0.517335882728 | None | 0.0485989448746 | 0.333333333333 |
| L2 | 3653 | 198 | logistic | B0 | 0.545202385651 | [0.4991756416950353, 0.5614112646425511] | 0.0949604172024 | 0.0959595959596 |
| L2 | 3653 | 198 | logistic | full | 0.303652297212 | [0.25745267261750726, 0.4408959225940714] | 0.0928866275472 | 0.0707070707071 |
| L2 | 3653 | 198 | lightgbm | B0 | 0.545230159774 | None | 0.0969806192226 | 0.0959595959596 |
| L2 | 3653 | 198 | lightgbm | full | 0.465228990338 | None | 0.0932849978942 | 0.0505050505051 |
| L3 | 681 | 35 | logistic | B0 | 0.510393631137 | [0.4984358706986444, 0.5182600347106828] | 0.0546884833228 | 0.0285714285714 |
| L3 | 681 | 35 | logistic | full | 0.594869526758 | [0.5017045603335402, 0.6385837765957447] | 0.103655581078 | 0.0857142857143 |
| L3 | 681 | 35 | lightgbm | B0 | 0.510415745245 | None | 0.0546884833228 | 0.0285714285714 |
| L3 | 681 | 35 | lightgbm | full | 0.601371074746 | None | 0.0707616117668 | 0.0285714285714 |
| L4 | 4935 | 156 | logistic | B0 | 0.500987895762 | [0.49419239174673957, 0.5050660248949779] | 0.0319772786971 | 0.0128205128205 |
| L4 | 4935 | 156 | logistic | full | 0.536049811944 | [0.4946352085211208, 0.5714098126907559] | 0.0527285969041 | 0.0641025641026 |
| L4 | 4935 | 156 | lightgbm | B0 | 0.500969787693 | None | 0.031680507567 | 0.0128205128205 |
| L4 | 4935 | 156 | lightgbm | full | 0.52148622982 | None | 0.0341945466121 | 0.0192307692308 |

### BDQ

| Lineage | n | R | family | rung | AUROC | AUROC CI | AUPRC | sensitivity |
| --- | ---: | ---: | --- | --- | ---: | --- | ---: | ---: |
| L1 | 537 | 4 | logistic | B0 | 0.65243902439 | [0.5323129712308305, 0.7543409887159886] | 0.256024096386 | 1 |
| L1 | 537 | 4 | logistic | full | 0.782833020638 | [0.6562842243376042, 0.9037234042553193] | 0.138879066478 | 1 |
| L1 | 537 | 4 | lightgbm | B0 | 0.65243902439 | None | 0.256024096386 | 1 |
| L1 | 537 | 4 | lightgbm | full | 0.690900562852 | None | 0.0851638943249 | 0.5 |
| L2 | 3902 | 59 | logistic | B0 | 0.639101690505 | [0.49753554987529625, 0.6740062274723156] | 0.0988993041378 | 0.28813559322 |
| L2 | 3902 | 59 | logistic | full | 0.85536546748 | [0.5895660411807331, 0.8940755229453239] | 0.235437486782 | 0.322033898305 |
| L2 | 3902 | 59 | lightgbm | B0 | 0.639123742486 | None | 0.0998238033674 | 0.28813559322 |
| L2 | 3902 | 59 | lightgbm | full | 0.85215028866 | None | 0.123292992289 | 0.0338983050847 |
| L3 | 761 | 25 | logistic | B0 | 0.619347826087 | [0.5, 0.6544445927129264] | 0.239252862775 | 0.24 |
| L3 | 761 | 25 | logistic | full | 0.755951086957 | [0.67904218768943, 0.9119270454482965] | 0.394652958735 | 0.2 |
| L3 | 761 | 25 | lightgbm | B0 | 0.619375 | None | 0.242110005632 | 0.24 |
| L3 | 761 | 25 | lightgbm | full | 0.638614130435 | None | 0.17775183456 | 0 |
| L4 | 5443 | 39 | logistic | B0 | 0.545759076847 | [0.4940531385415113, 0.6120620634819744] | 0.0120001716103 | 0.102564102564 |
| L4 | 5443 | 39 | logistic | full | 0.610151075177 | [0.521066631183616, 0.6870942210687749] | 0.0256800226085 | 0.102564102564 |
| L4 | 5443 | 39 | lightgbm | B0 | 0.545716373437 | None | 0.0117111834459 | 0.102564102564 |
| L4 | 5443 | 39 | lightgbm | full | 0.611524701551 | None | 0.02862114926 | 0.102564102564 |

Bedaquiline L1 has 4 resistant isolates. Its forest interval resamples those rows by site. It is descriptive.

## Binary versus MIC-supervised

The ordinal model is fit on B0 and on the logistic full rung. The ranking score is the linear predictor. Essential agreement is the mean of the three target-fold essential-agreement values. A higher ordinal AUROC does not replace the binary primary.

| Drug | rung | binary AUROC | ordinal AUROC | ordinal minus binary | essential agreement |
| --- | --- | ---: | ---: | ---: | ---: |
| ETH | B0 | 0.841891680252 | 0.849065115833 | 0.0071734355817 | 0.819027207534 |
| ETH | full | 0.88396936064 | 0.787735616503 | -0.0962337441371 | 0.82173079228 |
| CFZ | B0 | 0.448734917437 | 0.52384202969 | 0.0751071122536 | 0.855848749855 |
| CFZ | full | 0.406813931541 | 0.523959563677 | 0.117145632136 | 0.845998817121 |
| BDQ | B0 | 0.519617496085 | 0.604403502214 | 0.0847860061291 | 0.815085083139 |
| BDQ | full | 0.69694374746 | 0.696613918458 | -0.000329829001986 | 0.810681123229 |

## Leaky WHO v2 reference

Labelled leaky. Not a feature. `outputs/stage11/leaky_reference.json`, produced by `scripts/studyf_leaky_reference.py` with the same cohort and the same cryptic gene-and-mutation match as the runner. The match is reconstructed second-edition grades 1 and 2. It is not a reimplementation of a published WHO sensitivity.

| Drug | keys | n | R | sensitivity | specificity | PPV | called |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ETH | 82 | 10444 | 1426 | 0.031556802244 | 0.995120869372 | 0.505617977528 | 89 |
| CFZ | 17 | 9269 | 389 | 0.0179948586118 | 0.999099099099 | 0.466666666667 | 15 |
| BDQ | 31 | 10106 | 123 | 0.0406504065041 | 0.997595913052 | 0.172413793103 | 29 |

## Tests, commits, and what stays closed

`python3 -m pytest -o addopts=` after the result files: 137 passed, 5 failed, 1 skipped. The five failures are the existing environmental checks (`test_custodian_outer.py`, `test_stage2_t6.py`, `test_stage3_age.py`, `test_stage5.py`, `test_stage6.py`). They were not weakened.

- `studyF-plan` is `380c841100ae8320b56173faade998cef2f9da6b`.
- Implementation commits on `main`: `474fa7516e0bb9557058de55d05e072a07f619d2`, `ba5ea0af55f44570085be8db9c29f5ca63f41045`, `055158516c4cb1ad2d1992059cb5670382c7a114`, `4a64f4659b4977edb40faa05ec96586abda3c2d6`. The result tag `studyF-dev` points at the commit that adds this file.
- The sealed-run spec remains written and unexecuted. It needs Freeze 1 and Dr Singh's sign-off. `eval/outer.py` still raises at the Stage 1 boundary. The custodian script was not run.

