# Study F plan

Development folds only. No Study F model has been fit. No sealed file is read. This is not a clinical claim. Association is not causation.

The attached literature reviews and the Gemini notes are claims. Their guessed margins and effect sizes are not margins and are not targets. A citation from those notes is not used here unless this session resolved it; none of those note citations is used as a source for a margin.

## Question

Studies A through E2 changed intercepts and scales. Study F asks whether a pre-specified genotype ladder changes ranking. The metrics are AUROC, AUPRC, and sensitivity at a fixed specificity.

Ethionamide is primary. Clofazimine is co-primary and uses the same rules. Bedaquiline is fit with the same features and is descriptive only. A bedaquiline or clofazimine result is not an ethionamide success.

## Cohort and split

The cohort uses `data_build.labels.build_labels` and then `data_build.dedup.deduplicate`. The binary endpoint is the reported laboratory phenotype. It is not replaced by the ECOFF call. UKMYC MIC intervals are kept for the MIC-supervised comparison. ECOFF values stay the Stage 6 plate rule: ethionamide 4.0 mg/L, clofazimine 0.25 mg/L, bedaquiline 0.25 mg/L. They are not re-estimated.

The split is leave-one-lineage-out. Targets are L2, L3, and L4. L1 is descriptive: it is scored from a model trained on L2+L3+L4, and it is not in the primary pool. The primary metrics are computed on the pooled out-of-fold predictions for L2+L3+L4. Each isolate is scored once. L3 is reported in the forest and is not judged alone. L3 was already seen for ethambutol, moxifloxacin, and levofloxacin. It was not a Study E or Study E2 target for ethionamide, clofazimine, or bedaquiline.

## Genes

Ethionamide: ethA, ethR, mshA, inhA, fabG1.

Clofazimine and bedaquiline: Rv0678, pepQ, mmpL5, mmpS5, atpE, Rv1979c.

Forbidden as features: katG, rpoB, any isoniazid phenotype, and lineage or sublineage identifiers. The split uses lineage. The model does not receive it.

fabG1 protein length uses the coordinates in `config/study.yaml`. The Stage 6 inventory did not confirm those coordinates on the WHO gene sheet. Truncation weights for fabG1 use that length and are labelled with that limitation. Other genes use the WHO coordinate spans in `outputs/stage6/inventory.json`. Protein length in codons is `(end - start + 1) // 3`.

## De-leaked catalogue

The published WHO v2 catalogue was built partly on CRyPTIC. Inside each fold, a variant is source-catalogued only from the source lineages. The rule is all of the following:

- at least 5 source carriers after the allele-frequency filter and the clade filter
- one-sided Fisher's exact test, alternative that the odds of resistance are higher when the variant is present, p ≤ 0.05
- the point odds ratio is greater than 1

PPV is reported for those variants. It is not a second gate. An uncorrected p-value admits more variants into the baseline than a multiplicity-adjusted rule would. That makes the baseline harder to beat, which is the direction required here.

The clade filter uses genotypes only. A variant is removed if its frequency is at least 0.90 in one source lineage or one source sublineage and at most 0.10 outside that group. Phenotype labels are not used.

The hard rule calls an isolate resistant when it carries a source-catalogued variant or a truncating loss-of-function allele in an expert gene. Truncating means nonsense, frameshift, or start loss. Expert genes are ethA for ethionamide, and Rv0678 or pepQ for clofazimine and bedaquiline. The published WHO v2 grade 1 or 2 calls, restricted to the same candidate genes, are scored only as a reference and are labelled leaky. They are not features.

A present call uses allele frequency at least 0.75. A consensus row with missing FRS is kept only when it is not null and not minor, which is the existing `passes_allele_frequency` rule.

## Strata

Strata are defined inside each target fold from source counts. An isolate may sit in more than one. Each stratum is reported on its own rows.

- Uncatalogued, non-truncating: no source-catalogued variant, no expert-gene truncating allele, and at least one missense in a candidate gene with fewer than 5 source carriers.
- Low-count shared: at least one candidate-gene allele with 1 to 4 source carriers, and no source-catalogued variant.
- Strictly unseen: at least one candidate-gene allele with 0 source carriers, and no source-catalogued variant.
- inhA/fabG1 wild-type, ethionamide only, co-primary: no confident call in inhA or fabG1.

## Ladder

Each rung is fit with L2 logistic regression and with LightGBM. The primary family is logistic regression. LightGBM is reported with the same margins. A LightGBM pass is not an ethionamide success.

- B0: one-hot indicators for source-catalogued variants, plus one indicator for any expert-gene truncating allele.
- B1: B0 plus, per candidate gene, the sum of truncation weights `1 - codon / L`. A start loss has weight 1. A codon past L has weight 0.
- B2: B1 plus, per candidate gene, the count of missense variants that are not source-catalogued and have fewer than 5 source carriers. inhA and fabG1 also get a count of uncatalogued promoter alleles.
- B3: B2 plus, per candidate gene, the sum of BLOSUM62 scores of those rare missense variants. The matrix is the one already stored in `features/blosum62.py`. The distance-to-domain term is dropped. No functional-residue list was verified in this session.
- B4: B3 plus, per candidate gene, the sum of zero-shot ESM-2 masked-marginal log-likelihood ratios for those rare missense variants. The checkpoint is fixed as `esm2_t12_35M_UR50D`. ESM-2 is a protein model. It is not the editor. The only editor is Grok 4.7. If the weights cannot be downloaded, B4 is not fit.
- B5: B4's features without the ESM block when B4 is absent, otherwise B4, plus the sum of allele-frequency dosages of those rare missense variants. Dosage is the recorded FRS, or 1.0 for a kept consensus row with missing FRS.

For clofazimine and bedaquiline, a gate feature is `Rv0678` burden times `(1 - truncating LoF in mmpL5 or mmpS5)`. It is compared with B5. That comparison has no success rule.

The structure-smoothed ridge, the empirical-Bayes residue prior, and a bivariate clofazimine-plus-bedaquiline ordinal MIC model are named and are not fit. They are not part of the success test.

## Training target

The primary training target is the binary phenotype. That is the label the primary metrics rank.

The comparison is a proportional-odds model on the same features, with the interval-censored UKMYC likelihood used in Study E, at most 20 L-BFGS iterations. Its ranking score is the linear predictor. LightGBM has no interval-censored objective in this study, so there is no MIC-supervised LightGBM. The MIC comparison has no success rule. A higher MIC-model AUROC does not replace the primary.

## Hyperparameters

Chosen by 3-fold stratified cross-validation on the source binary labels, seed 20261114, criterion AUROC. Target rows are not in that search.

Logistic `C` is in {0.1, 1, 10}, L2 penalty. LightGBM uses learning rate 0.05, 200 trees, `num_leaves` in {15, 31}, `min_child_samples` in {20, 50}, no bagging, one thread, seed 20261114.

If every inner fold fails, the fallback is `C = 1`, `num_leaves = 31`, `min_child_samples = 50`, and the fallback is recorded.

Within a fold, the full model is B4 or B5, whichever has the higher mean source inner-CV AUROC. A tie goes to B5. If B4 was not fit, the full model is B5. The choice does not look at target labels.

## Primary test

On the pooled L2+L3+L4 out-of-fold predictions, logistic full model versus logistic B0. All three of the following are required. The same numbers are used for ethionamide and for clofazimine.

- Sensitivity at the de-leaked rule's specificity rises by at least 0.03. The site-resample 95% lower bound is greater than 0, and the wild Rademacher 95% lower bound is greater than 0.
- AUROC rises by at least 0.02, with the site-resample 95% lower bound greater than 0.
- AUPRC rises by at least 0.02, with the site-resample 95% lower bound greater than 0.

The rule specificity is computed on the pooled out-of-fold isolates. The model threshold is the lowest score whose specificity is at least that value. If no threshold reaches it, sensitivity is undefined and the test fails.

These margins are a pre-specified detection bar. Three additional true positives per 100 resistant isolates, and two hundredths on the rank metrics, together with intervals that exclude a loss. They are not a clinical-utility threshold. The same bar is used for both drugs so the co-primary is not given a softer rule.

The interval uses 2000 replicates and seed 20261114. Sites are resampled with replacement inside each lineage, and the same draw is applied to both arms. A replicate with fewer than 5 positives or 5 negatives is skipped. The wild interval for sensitivity uses one Rademacher weight per site on the fixed-threshold true-positive indicators, by the Study E2 site-sum method. Fewer than 5 sites means the test does not pass.

Tier 2, inside the uncatalogued non-truncating stratum, logistic family: B5 versus B1, and B4 versus B2, each need a ΔAUROC of at least 0.02 with a site-resample lower bound greater than 0. If B4 is absent, or B4 does not beat B2 on that rule, the protein-language-model claim is dropped.

The inhA/fabG1-wild-type stratum is co-primary for ethionamide and uses the same three primary margins.

## Secondary

At the same operating point: PPV, specificity, and the CLSI very-major and major error rates. Very-major error is resistant isolates called susceptible, divided by all resistant isolates. Major error is susceptible isolates called resistant, divided by all susceptible isolates. Brier and a calibration slope are reported. They are not the claim. Essential agreement is reported for the proportional-odds MIC models.

Per-lineage AUROC, AUPRC, and sensitivity are reported for L1, L2, L3, and L4. That is the forest data. L1 and the single-lineage L3 row are not the primary test.

## Sealed run

Not run. After Freeze 1 and Dr Singh's sign-off, one custodian run keeps this gene list, catalogue rule, hyperparameter grid, rung-choice rule, training target, and these margins. No retune. L1 stays descriptive.
