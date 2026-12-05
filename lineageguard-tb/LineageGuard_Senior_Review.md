# LineageGuard-AMR: Senior Research-Team Review (Zeroth Review)

**Proposal:** *LineageGuard-AMR: LLM-Guided Post-hoc Weight Editing for Lineage-Robust Antimicrobial Resistance Prediction* (2026–2027). Students: Moksh Maheshwari, Nipun Gupta. Guide: Dr. A Robert Singh.
**Review date:** 10 November 2026 (IST). **Review type:** skeptical, academically conservative pre-protocol review.

## Method note

- **Who reviewed.** Five reviewers, each with a separate role, worked independently and used live web research: (1) TB microbiology, the WHO mutation catalogue and AST/MIC; (2) AMR machine learning, population structure and benchmarks; (3) model editing, weight-space programming and LLM correction; (4) study design, leakage and statistics; (5) an adversarial novelty audit. A synthesis lead then ran a cross-critique round (`cross_critique.md`). In that round, each reviewer's conclusions were tested from the other four perspectives. Every factual conflict was re-checked against the primary source on 10 Nov 2026 (IST). Agreement between reviewers was not counted as evidence.
- **What was not done.** No model results were produced or reproduced. All performance figures quoted below are what the cited authors report. One exception: the synthesis lead recounted CRyPTIC v3.4.1 label counts per lineage from the public tables, whose MD5 hashes match the Zenodo v3.4.1 release.
- **Labels used.** **[O]** = observed in a source. **[A]** = the source authors' interpretation. **[I]** = this review's inference. "UNVERIFIED" means we could not open or confirm the item.
- **Blocked or limited searches.**
  - The Semantic Scholar API returned HTTP 429 twice (Role 5 and the synthesis lead).
  - OpenReview showed a browser challenge, which was not bypassed.
  - PMC returned 403 and OUP timed out for the fetch tool; PubMed E-utilities and Crossref metadata were used instead.
  - The WHO page fetch timed out, but a plain HTTP request succeeded.
  - Firecrawl was rate-limited for several reviewers.
  - A search that finds nothing is not proof that nothing exists.
- **No claims made here.** This review makes no claims of clinical validity, breakthrough or publishability.

## A. Verdict

**Approve the research question. Do not approve the current protocol. Major revision is required.**

- **Why the question is worth asking [I].** It is legitimate and useful to ask whether a bounded, knowledge-conditioned LLM edit to a trained TB resistance classifier improves prediction on sealed, held-out lineages beyond what simpler corrections achieve with the same information. A well-run null result would also be informative.
- **Why the protocol is not approvable as written [O, from the deck]:**
  1. **No fixed study design.** The deck has no pathogen–drug endpoint, label rule, data release, primary metric, primary comparator, editor information boundary, edit contract, nested tuning scheme, sample-size reasoning or stop/go rule.
  2. **The core premise is biologically wrong.** The deck treats "lineage-associated" as if it meant "shortcut". Lineage-associated variation also includes genuine determinants, compensatory and epistatic variants, and lineage-intrinsic MIC shifts (WHO 3rd ed. FAQ; Fenner 2012; Comas 2012; Kulkarni 2026).
  3. **The no-target-label "identification" claim is not identifiable in general.** Two target lineages can share identical source data, feature names and catalogue grades, yet need opposite edits (formal argument, Roles 2–5).
  4. **The novelty wording is overbroad.** Lineage-aware TB benchmarking (BIG-TB, ALPAR), LLM feature priors (FREEFORM, LLM-Select), LLM post-hoc correction (LLMCorr), and LLM weight editing of genomic or biological predictors (Wu's DNABERT-2 note; WeightLoop) already exist.
  5. **Citations are out of date.** The deck cites the WHO catalogue 2nd ed. (2023) and the 2022 CRyPTIC compendium. The current versions are WHO 3rd ed. (30 Oct 2026) and CRyPTIC v3.4.1 (12 Sep 2026).
- **What would change the verdict to "approve protocol".** A pre-registered protocol that closes every item in Section D, together with a custodian-run feasibility table of label counts.

## B. Novelty map

| Tier | Work (status, date) | What it already covers | Consequence for LineageGuard |
|---|---|---|---|
| Established | Billows et al., *Bioinformatics* 39(7):btad428 (peer-reviewed, Jul 2023); Yu, Wheeler & Barquist, *PLoS Biol* 23(12):e3003539 (peer-reviewed, 16 Dec 2025); Roberts et al. 2017 (block CV) | Population structure and biased sampling distort AMR ML. Lineage-informed weighting and stratification already exist. | Re-demonstrating the problem is a benchmark control, not novelty. |
| Established | WHO catalogue 2nd ed. (15 Nov 2023) and 3rd ed. (30 Oct 2026); TB-Profiler (*Genome Med*, 14 Sep 2026); Chen et al., *Genome Med* 2025; Green et al., *Nat Commun* 2022; Kulkarni et al., *Nat Commun* 24 Apr 2026 | Biological knowledge is already built into TB prediction through rules, restricted loci, lineage-aware MIC models and ensembles. | "Conventional methods lack biological domain knowledge" is false as a general claim. |
| Established | FREEFORM (Lee, Yang et al., AMIA Jt Summits 2025:250–259); LLM-Select (Jeong et al., TMLR Apr 2025); LLM-Lasso (preprint 2025) | LLMs use feature names and domain knowledge to select or penalise features. | Using an LLM on biological feature names is not new. |
| Established | LLMCorr (Zhong, Zhou & Mottin, Findings of ACL 2024) | LLM post-hoc correction of a trained predictor's outputs without retraining (uses validation labels). | "No retraining" plus "LLM correction" is not new. Output-level correction is a mandatory comparator. |
| Established | LLMTB (Testagrose et al., *Bioinformatics* 41(Suppl 1):i40–i48, 2025); resLens (*npj AMR* 2026); Yoo et al., BioNLP 2025 | Language-model AMR prediction, including on TB CRyPTIC genomes. | This is not the first LLM use in TB AMR. |
| Close overlap | BIG-TB (Tasmin et al., bioRxiv v1 2 Feb 2026; repository README with L1–L4 leave-one-major-lineage-out, maintained 2026); ALPAR (*Bioinformatics* 42(8), 22 Jul 2026, DataSAIL splits); TB-Bench (preprint, 13 Apr 2026) | Reproducible TB benchmarks, including lineage-held-out evaluation in the BIG-TB repository. | A "reproducible lineage-held-out TB benchmark" is not a novel objective. Build on BIG-TB and compare against it. |
| Close overlap | Takehi et al., "Sparks of Weight-Space Programming" (research blog, 2 Nov 2026); Hu et al. arXiv:2611.09382 (6 Nov 2026); Hakemi et al. arXiv:2501.14182 (preprint) | Direct LLM read/write of network weights; single-weight post-hoc spurious-feature edits. | Post-hoc weight editing is not new. Neither is LLM-driven weight editing. |
| Close overlap (biology) | Wu, "Weight-Space Programming of DNABERT-2" (research note, 3 Nov 2026); WeightLoop (Li et al., arXiv:2611.07319, 5 Nov 2026) | An LLM directly edits a genomic foundation model. An LLM writes a bounded editor for biological predictors (readout weights, ridge coefficients, tree leaves) that is driven by measured labels. | "LLM weight editing in genomics remains largely unexplored" is untenable. |
| **Narrow candidate gap** | No verified exact match was found (bounded search; Semantic Scholar 429) | A pre-registered, leakage-audited test of whether a frozen, WHO-catalogue-grounded LLM policy for bounded coefficient edits to an interpretable TB resistance classifier improves sealed held-out-lineage prediction beyond (i) an equal-information deterministic editor, (ii) refitting, (iii) output-level correction and calibration, while preserving WHO Group 1/2 determinants. Zero-target-label and few-target-label regimes are reported separately. | This is an application and evaluation contribution, not a new general method, and it must not be written as "first". |

## C. Corrected, testable primary hypothesis

> **H1 (Study A, zero target labels):** In a frozen, accession- and relatedness-audited CRyPTIC v3.4.1 benchmark of ECOFF-defined MTBC–rifampicin resistance, consider a frozen LLM editor of a source-trained penalised logistic-regression model. The editor sees only source-derived coefficients and statistics plus a dated WHO 3rd-edition knowledge pack, makes bounded attenuation-only edits within a pre-registered budget, and may not edit protected WHO Group 1/2 features. H1 states that this editor achieves a lower equal-lineage macro-Brier score on the sealed, eligible held-out major lineages than an equal-information deterministic editor selected on inner source folds. It must also not reduce sensitivity or specificity beyond pre-registered margins at source-locked thresholds.
>
> **H0:** No such improvement (ΔBrier ≤ 0), or a safety margin is violated.

- **Scope of the claim.** The hypothesis concerns predictive utility in a named benchmark under *knowledge-assisted* lineage transfer. It is not about causal shortcut discovery.
- **A separate hypothesis for Study B.** Few-target-label adaptation (H2) is pre-registered on its own. It has a target support set, a sealed target query set, and equal-label-budget comparators.

## D. Concrete experimental protocol (to pre-register before any outcome is modelled)

### D1. Data and version
- **Primary source.** CRyPTIC Consortium Dataset **v3.4.1**: Zenodo DOI 10.5281/zenodo.22128395, published 12 Sep 2026, CC-BY 4.0. Freeze the file MD5s listed on Zenodo. Cite the 2022 *PLoS Biol* compendium for methods and v3.4.1 for the data. Do not mix in Release One reuse tables.
- **Tables that must never become labels.** Do not use `PREDICTIONS` or `EFFECTS` (catalogue-derived) as labels or as editor inputs that leak test genotypes.
- **Feasibility audit.** A custodian (someone who will not develop models or prompts) runs it before any modelling. It reports lineage × site × drug × R/S counts after sequence QC, patient de-duplication and genomic near-identity blocking. It also reports censoring, mixed-lineage, missingness and WHO-overlap status.
- **Pre-de-duplication counts [O, computed by the synthesis lead from v3.4.1 files].** Filters: day-14 read, `PHENOTYPE_QUALITY=HIGH`, `BINARY_PHENOTYPE` R/S, `TRUST_PHENOTYPES=true`, `DUPLICATED_IMAGE=false`, L1–L4. These reproduce Role 1's table exactly:

| Lineage | RIF R / S | RIF R after crude (site, SUBJID) de-dup | INH R / S | INH R after crude de-dup |
|---|---|---|---|---|
| L1 | 121 / 471 | 119 | 175 / 430 | 163 |
| L2 | 1,939 / 2,353 | 1,847 | 2,473 / 1,869 | 2,289 |
| L3 | 379 / 473 | 370 | 411 / 464 | 405 |
| L4 | 1,956 / 3,825 | 1,938 | 2,664 / 3,361 | 2,634 |

- **Site concentration [O, computed].** 70% of L3 RIF-resistant isolates (265/379) come from one site (06). 57% of L4 RIF-resistant isolates (1,107/1,956) come from site 05. Holding out a lineage therefore partly holds out sites as well.

### D2. Endpoint and label rule
- **Primary endpoint.** MTBC–**rifampicin**, ECOFF-defined binary resistance (UKMYC plate; ECOFF 0.5 mg/L per CRyPTIC *Eur Respir J* 2022). Call it a "research ECOFF endpoint", not clinical resistance.
- **First secondary endpoint.** **Isoniazid** (0.1 mg/L), gatekept by Holm or hierarchical testing.
- **Excluded as primary endpoints.** BDQ (L1 has 4 R) and LEV (L1 has 42 R).
- **Label rule:**
  - Day-14 read only.
  - HIGH quality only.
  - `TRUST_PHENOTYPES=true` and `DUPLICATED_IMAGE=false`.
  - **Censoring.** A censored MIC interval that lies wholly on one side of the ECOFF supports a label. An interval that straddles the ECOFF gets no label; exclude it and report the exclusion. Keep raw MIC strings for an exploratory interval-censored MIC analysis. Never impute midpoints.
  - **Lineage.** L1–L4 only, using the label-blind `GENOMES.LINEAGE` barcode field. Exclude mixed or `N_LINEAGES ≥ 2` calls, *M. bovis*/BCG and L5–L7 from the primary analysis, and report their counts.
  - **De-duplication.** Remove duplicates by run/sample/BioSample accession, then by subject, then by genomic near-identity. Pre-declare blocks at 5, 12 and 25 SNPs as sensitivity analyses. 12 SNPs is a blocking choice, not a validated transmission rule. Keep each block within a single partition.
- **Eligibility.** A held-out lineage is *confirmatory* only if, after de-duplication, it meets the pre-registered precision rule. Example: at least 203 independent resistant isolates gives ±3 pp at Se 0.95 (Role 4 calculation, re-checked). The numbers above suggest L1 will be **descriptive only** for RIF and INH. L3 is borderline once clustering is accounted for.

### D3. Model
- **Primary model.** Penalised logistic regression (elastic net). Inputs are binary, reference-normalised variants (SNPs plus short indels) in pre-specified drug-relevant loci, mapped to H37Rv coordinates.
- **Preprocessing inside the source data.** Fit the vocabulary, frequency filter, scaling and penalty on source data only. Report the encoding, carrier counts and bootstrap coefficient stability.
- **Unseen or no-call variants.** Handle them by a frozen rule, never treated as "reference = susceptible" by default.
- **The MLP.** A small MLP is **exploratory only**. If used, apply only column-level input gates (the same gate on the whole first-layer column of a named feature). Do not interpret or edit individual hidden weights, because they are not identifiable.

### D4. Editor inputs and allowed edits
- **Inputs (source-only).**
  - Variant ID, reference/alternate allele, encoding/units, coefficient.
  - Source carrier counts and source R/S counts.
  - Source lineage association and linkage-block summary.
  - Drug-specific WHO 3rd-edition grade, applied *with* the additional grading rules. Keep Group 3, Group 4/5 and "unlisted" as distinct categories. Unlisted ≠ neutral.
  - A dated, hashed evidence bundle.
- **Excluded inputs.** No accessions, isolate rows, target genotypes or frequencies, target labels, predictions or errors. No browsing or retrieval outside the hashed pack.
- **Allowed operation.** β′_j = s_j·β_j with s_j ∈ {1, 0.75, 0.5, 0}.
  - The value 0 is allowed only for non-protected features. WHO Group 1/2 features after rules are protected (s_j = 1).
  - No sign reversal, no new features, no edits to the intercept or threshold.
  - Explicit no-op.
  - An edit budget (number of linkage blocks and a cap on the change in summed source contribution) chosen on inner source folds, then frozen.
- **Output format.** Validated JSON: feature ID, scale, cited evidence ID, short falsifiable rationale, abstain option. Invalid output fails closed to no-op. No unlimited retries.
- **Logging.** Log the model snapshot, all prompts, raw outputs, hashes, tokens/cost and wall time.

### D5. Train / validation / test boundaries
- **Outer loop.** Leave one eligible major lineage out (L2, L3, L4; L1 descriptive). The outer lineage files are physically absent from the development environment.
- **Inner loop.** Source-lineage-held-out (or sublineage/cluster-blocked) folds within the source data. Everything is chosen here: preprocessing, penalty, editor prompt version, edit budget, the deterministic-editor family, calibration and the operating threshold (e.g. a source-estimated specificity target of 98%).
- **One-shot test.** Freeze the code, manifests, prompts, model snapshot and knowledge pack. The custodian then runs the outer test once. Any redesign after seeing results is a new exploratory study.
- **Secondary shift tests.** A cluster-blocked isolate-stratified split (interpolation reference) and a site-held-out split. Report these separately, never as a substitute for the lineage test.

### D6. Baselines (same splits; same information where marked "=info")
1. Unedited LR, plus a constant-prevalence predictor.
2. **WHO 3rd-edition catalogue rule predictor** (Groups 1/2 → R, with rules; explicit handling of indeterminate cases), plus version-pinned TB-Profiler with a frozen database. The TB-Profiler database may encode the same WHO data, so it gets the same leakage audit.
3. **Equal-information deterministic rule editor (=info).** Same table, same grades, same budget and grid, selected on inner folds. Variants: (a) a naive rule, "lineage-associated and not Group 1/2 → shrink" (diagnostic only); (b) a grade-aware rule that never treats unlisted features as neutral.
4. **Masking vs refit.** Zero the flagged features in place, *and* remove the flagged features then refit LR so that the remaining coefficients and intercept can readjust.
5. Regularised retraining: L1/L2 and annotation-weighted penalties (LLM-Lasso-style penalty factors from the same pack).
6. Billows-style parsimony-weighted RF and PRPS-filtered LR/RF, where feasible.
7. Source-group reweighting and regularised Group DRO with adequately populated source lineage×phenotype groups.
8. **Calibration-only arm.** Platt or intercept-slope fitted on source validation. Note: monotone calibration cannot change AUROC.
9. **Output-level correction.** The exact logit-offset equivalent of each edit (a sanity check), plus a source-only LLMCorr-style corrector where feasible.
10. Diagnostics: a lineage-only predictor and a nearest-genomic-neighbour predictor.
11. **Study B only:** equal-label-budget intercept recalibration, ridge/LR update, last-layer refit (DFR/AFR-style), and a WeightLoop-style numerical editor.

### D7. Metrics
- **Primary.** ΔBrier = macro-Brier(deterministic =info editor) − macro-Brier(LLM editor), averaged with equal weight over the confirmatory held-out lineages. Positive values favour the LLM.
- **Safety co-primary.** Paired change in sensitivity (VME = FN/(TP+FN)) and specificity (ME = FP/(TN+FP)) at source-locked thresholds. Report these per lineage with simultaneous intervals.
- **Secondary.**
  - Per-lineage ROC-AUC.
  - PR-AUC, with the estimator and the prevalence of resistance shown next to each value.
  - Log loss.
  - Calibration intercept and slope, and reliability plots (assessment only).
  - Worst-lineage results.
  - False-susceptible counts by WHO grade.
  - Edit validity and stability.
  - Cost, tokens and wall time.

### D8. Uncertainty
- **Main method.** A paired cluster/block bootstrap within each held-out lineage (e.g. 2,000 replicates, fixed seed). Resample patient and near-clone blocks intact. Disclose that site and phylogeny are crossed. Use clustered-ROC methods, not independent-sample DeLong.
- **Editor variability.** Run at least 5 complete, independent editor and pipeline realizations. Choose the primary realization (or a fixed ensemble rule) before unsealing.
- **Limits of the claim.** With only 2–4 lineages, report a named, finite set of transfer results. There is no population-of-lineages claim and no t-test across folds or seeds.

### D9. External validation
- **What counts as independent.** An external cohort counts as independent only if it is disjoint by accession, subject and genomic block from the development data, from the WHO 3rd-edition source data where traceable, and from BIG-TB/ReSeqTB. It should ideally be collected after the knowledge-pack freeze, using a compatible AST method.
- **What does not count.** BIG-TB and the CRyPTIC sub-releases are **not** independent of each other: both draw on public ENA/NCBI genomes and CRyPTIC sources (per WHO and BIG-TB documentation). WHO's full catalogue microdata are not public, so complete independence cannot be shown.
- **If no independent cohort exists.** Label the study "internal lineage-transfer benchmark" and claim no external validation.

### D10. Biological safeguards
- **Protected set.** Freeze the protected set: WHO 3rd-edition Group 1/2 entries for RIF (and INH), applied with the grading rules (RRDR, loss of function, epistasis, *ahpC* compensatory rule for INH).
- **Uncertain and unlisted variants.** Never treat Group 3 or unlisted variants as neutral. Never suppress every lineage-associated feature.
- **Challenge panel.** Report false-susceptible calls stratified by WHO grade. Report every edit to a feature with published lineage-background or epistasis evidence.
- **Planted-confound benchmark.** Include both neutral proxies *and* genuine lineage-specific determinants, so that indiscriminate suppression is penalised. Score false-positive "shortcut" flags. Do not use planted results to tune the real-data pipeline.
- **Claims to avoid.** Do not claim causation, clinical validity, or compliance with the WHO target product profile (TPP).

### D11. Ablations
- Feature names masked; names shuffled relative to annotations (two separate controls).
- **Matched-budget random edits** (matched on number, scale, coefficient magnitude, prevalence and linkage block; many seeds).
- **Distilled-rule replica.** Before unsealing, translate the frozen LLM rubric into deterministic rules using development decisions only, then run it on the test.
- **No-weights, annotation-only LLM** (sees names and grades but not coefficients) vs weights + annotations.
- WHO-only, lineage-summary-only and no-WHO factorial information arms.
- A knowledge pack frozen to WHO 2nd edition (sensitivity analysis).
- Input-mask implementation vs checkpoint edit (should be numerically identical for LR).
- Repeated full sessions with the temperature fixed.

### D12. Repeatability and reporting
- Pin the environment, code, data and model hashes; the LLM snapshot and settings; and the knowledge pack.
- Release the manifests and every editor run, including failures and no-ops.
- Report against TRIPOD+AI and TRIPOD-LLM, and self-appraise with PROBAST+AI. These are reporting tools, not validation.

### D13. Stop/go criteria
- **Pre-test no-go (any one stops the study):**
  - Fewer than two lineages are eligible after de-duplication.
  - Unresolved duplicate overlap, or catalogue overlap that makes a "label-isolated" claim impossible. In that case rename the study and proceed only as knowledge-assisted.
  - Invalid edit execution, or uncontrolled target information.
  - No credible =info comparator.
- **Research-go after the single test.** All of the following must hold:
  - The ΔBrier lower confidence bound is above 0. A pre-registered minimum worthwhile effect must be justified *before* unsealing; Role 4's 0.01 is a placeholder only.
  - Safety margins are met in every confirmatory lineage.
  - The direction of effect is consistent across lineages and across ≥5 realizations.
  - The effect is not driven by a single site.
  - The cost is reported.
  - Broader transportability claims require replication on an independent external cohort.

### D14. The result that means the LLM added no value
Conclude **"no demonstrated LLM value"** if any of the following holds:
- The LLM editor does not beat the equal-information deterministic editor, the distilled-rule replica, refitting, or calibration/output correction (lower bound ≤ 0).
- The annotation-only, no-weights LLM performs as well as the weights-aware LLM. In that case, call the method "LLM feature prior", not weight reading.
- The shuffled- or masked-name arms perform as well.
- Gains appear only on planted data, in one lineage, at one site, or in one selected run.
- A safety margin fails.

How to report the outcome:
- A wide interval is *inconclusive*, not evidence of equivalence.
- A tight interval inside a pre-declared negligible-effect band supports practical equivalence.
- Either outcome is reportable as a valid benchmark result.

### D15. Keep the two studies separate
| | Study A: zero target labels | Study B: few target labels |
|---|---|---|
| Editor sees | Source coefficients and statistics plus a frozen knowledge pack; no target genotypes or labels | The same, plus a pre-assigned labelled target support set (fixed budgets, e.g. pre-registered k per class) |
| Test | The whole held-out lineage, sealed | A disjoint, block-separated target query set, sealed |
| Correct name | Knowledge-assisted domain generalisation | Supervised few-shot adaptation (not "zero-shot") |
| Key comparators | =info deterministic editor, refit, calibration, catalogue rule | Equal-budget recalibration, LR/ridge update, DFR/AFR-style refit, WeightLoop-style numerical editor |
| Rule | Pre-registered separately. A failed Study A must not be relabelled as Study B. | |

### D16. Answers to the scientific questions

**1. Is lineage-associated variation necessarily a shortcut? No.**
- **[O]** At least four classes of lineage-associated variation exist:
  - (i) Neutral phylogenetic barcodes (Coll 2014; Napier 2020).
  - (ii) Genuine determinants whose frequency varies by lineage or geography.
  - (iii) Compensatory and epistatic variants: *rpoA/rpoC* compensation (Comas 2012); *mmpL5* loss of function negating *Rv0678* (WHO rules; Vargas 2021); *ahpC* compensatory upgrade rule (WHO 3rd ed.).
  - (iv) Lineage-intrinsic MIC shifts. WHO 3rd ed. reports PZA catalogue sensitivity of 31.6% in L1 and lower MFX PPV in L3, attributed to intrinsic MIC differences.
- **[O]** Further evidence that lineage can be real signal:
  - Fenner 2012 reports a background × mutation interaction for INH resistance level.
  - Kulkarni 2026 found a 62-SNP lineage barcode *improved* cross-validated MIC error for five drugs, made no significant difference for RIF/INH, and worsened PZA.
- **[I]** "Lineage-associated" is a flag for investigation, not a verdict. The target of correction should be *dependence that is unstable under a specified shift*.

**2. Can the editor identify harmful proxies without target labels? Not in general.**
- **[I, formal argument]** Two target worlds can share the source distribution, names and grades yet differ in whether a linked marker stays predictive. Any editor sees the same inputs in both worlds, so it must be wrong in one of them.
- **[I]** WHO grades and LLM knowledge supply *priors*, not identification. A held-out benefit would be an empirical domain-generalisation result, not proof that shortcuts were identified.
- **[I]** Planted benchmarks can score recovery only of the known artificial nuisance.

**3. How interpretable are LR weights, and are MLP hidden weights identifiable?**
- **LR coefficients [I, mathematics].**
  - An LR coefficient is a *conditional* log-odds association per feature unit, given the other columns and the penalty. It is not a biological effect.
  - Scaling: rescaling x_j changes β_j without changing predictions, so encoding and units must be reported.
  - Linkage: with clonal linkage or collinearity, only sums such as β₁+β₂ are identified. L1 picks an arbitrary representative and L2 spreads the weight across linked features. Editing one representative can therefore change predictions arbitrarily across equivalent fits.
  - Rare variants give unstable coefficients, and the reference/alternate coding can flip signs.
  - An LR edit β→β+δ is exactly a logit offset δᵀx. Coefficient gating is therefore exactly input gating; it is not a new function class.
- **MLP hidden weights [I, mathematics].** They are not identifiable: hidden units can be permuted, and ReLU units can be rescaled positively with inverse rescaling of their outgoing weights, without changing the function. A hidden weight has no SNP identity. Only input-column gates are auditable.

**4. Could simpler corrections do it more reliably or cheaply? Plausibly yes; this must be tested.**
- **[I]** Refitting a small LR without the flagged features is cheap and lets the remaining coefficients compensate.
- **[I]** Deterministic grade-aware shrinkage uses the same knowledge without LLM stochasticity.
- **[I]** Calibration fixes prior shift but cannot change ranking.
- **[O]** WeightLoop itself reports that its ridge "editor" is a closed-form supervised residual fit, and compares it against affine calibration (edits were better in 3 of 4 settings).
- **[I]** Count all costs: LLM tokens, wall time and validation search.

**5. Leakage through WHO data, public genomes and LLM pretraining: how to audit and seal it.**
- **[O]** CRyPTIC BMD data are a Category 3 source for both WHO editions. The WHO grading algorithm was adapted from CRyPTIC methods. Public ENA/NCBI genomes were ingested. The full WHO dataset is not public.
- **[O]** CRyPTIC v3.4.1 ships catalogue-derived `PREDICTIONS`/`EFFECTS` tables.
- **[I] Audit steps:**
  - Build an accession/alias crosswalk and genomic near-identity blocks across CRyPTIC, BIG-TB and the external cohort. Record any overlap with WHO sources that cannot be resolved.
  - Pin and hash the knowledge pack, and run an arm frozen to the older WHO 2nd edition.
  - Strip IDs from prompts; allow no browsing.
  - Disclose the LLM snapshot and its training cut-off.
  - Run annotation-only and masked-name controls.
  - Prefer a temporally later external cohort.
  - Name the study "knowledge-assisted". Contamination from closed-model pretraining cannot be proven absent.

**6. Is the data source appropriate and current?**
- **Yes, with conditions [O/I].** CRyPTIC v3.4.1 (12 Sep 2026) is current. It supports a single-assay UKMYC MIC endpoint with quality, trust and duplicate-image flags. All of the following must be handled explicitly:
  - **Binary rule:** ECOFF, not a clinical breakpoint.
  - **Censoring:** 69,941 "≤" and 21,631 ">" MIC strings across all drugs (Role 1 count).
  - **Read day:** day-10 and day-21 reads exist alongside day-14.
  - **Duplication:** 511 duplicated images.
  - **Site structure:** 15 sites; strong site–lineage concentration.
  - **Lineage counts:** L1 is small.
- **The 2022 compendium:** its 12,289 isolates are historical figures, not the current release.
- **External validation:** BIG-TB and ReSeqTB-derived cohorts are not automatically independent.

**7. The strongest defensible novelty claim.**
"We provide a pre-registered, leakage-audited test of whether a frozen, WHO-catalogue-grounded LLM policy for bounded coefficient edits adds predictive value beyond equal-information deterministic editing, refitting and output correction for TB rifampicin resistance under sealed held-out lineages, with zero-label and few-label regimes reported separately. Related work already covers lineage-aware TB benchmarking, LLM feature priors, LLM output correction and LLM weight editing of biological models."

**8. Results that would justify a useful claim.**
- The ΔBrier lower bound is above 0 against the =info deterministic editor *and* against refitting, calibration and output correction, with safety margins met in every confirmatory lineage.
- The weights-aware LLM beats the annotation-only LLM and the distilled-rule replica.
- Effects are consistent across ≥5 realizations and are not driven by one site.
- Any claim beyond this benchmark requires replication on an independent cohort.
- A precise null result against these comparators is also a legitimate, reportable *benchmark finding*. This review makes no promise about publication.

## E. Required deck changes, slide by slide

| Slide | Current wording / issue | Problem | Suggested replacement |
|---|---|---|---|
| 1 (title) | "…for Lineage-Robust Antimicrobial Resistance Prediction" | "Lineage-robust" presents an untested objective as if it were a property. | "LineageGuard-AMR: Testing LLM-Guided Post-hoc Coefficient Editing for Out-of-Lineage TB Drug-Resistance Prediction" |
| 2 (abstract) | "models learn lineage-associated markers instead of true resistance determinants" | Treats every lineage-associated marker as spurious, which the evidence does not support. | "Population structure and biased sampling can make models rely on lineage-correlated variants whose predictive value may not transfer; some lineage-related variation is also biologically real (genetic background, compensation, intrinsic MIC differences)." |
| 2 | "LLM-guided post-hoc editing … to mitigate lineage-driven shortcuts without retraining" | Claims a mechanism the study has not shown. | "…tests whether bounded, catalogue-grounded LLM edits to a trained classifier improve held-out-lineage prediction beyond equal-information rule-based editing, refitting and calibration." |
| 2 | Pathogen, drug and data are not named | Underspecified. | "M. tuberculosis, rifampicin (primary) and isoniazid (secondary); CRyPTIC v3.4.1 (Zenodo, 12 Sep 2026)." |
| 3 | "Existing approaches … often require model retraining or manually designed feature weighting" | Leaves out post-hoc output correction (LLMCorr), parameter editing (Hakemi; WSP) and calibration. | "Prior work includes lineage-informed training and feature weighting, post-hoc output correction and parameter editing; their relative value for sealed TB lineage transfer is untested." |
| 3 | "use LLMs to identify and modify lineage-associated shortcuts directly in trained model weights … [11]" | Overstates what can be identified; cites a blog as if it were a method source. | "propose bounded coefficient attenuations informed by a frozen WHO 3rd-edition knowledge pack and source-only statistics, and test whether they help on held-out lineages." |
| 4 (Green) | "Cross-validated on pooled isolates; lineage robustness not an aim" | Incomplete: Green et al. also tested a 12,848-isolate rolling hold-out and checked saliency against lineage SNP sets. | "Cross-validation plus a 12,848-isolate rolling hold-out; saliency checked against lineage-defining SNPs; no major-lineage-held-out test. Inputs from ReSeqTB/WHO SRLN, not CRyPTIC v3.4.1." |
| 4 (CRyPTIC) | "Largest matched genotype–phenotype dataset" | The superlative is out of date. | "2022 compendium: 12,289 isolates, 13 drugs, 6,814 resistant to ≥1 drug (resistance-enriched; not suitable for prevalence or real-world error-rate estimation). Current release: v3.4.1, 12 Sep 2026, DOI 10.5281/zenodo.22128395." |
| 4 (WHO) | "WHO (2023) … 2nd ed. … over 52,000 isolates in 67 countries … over 30,000 variants across 63 genes" | Outdated edition. "63 genes" UNVERIFIED (not on the official page or in the PDF). "Known resistance status" is too simple a description of graded evidence. | "WHO (2026) Catalogue … 3rd ed., 30 Oct 2026 (ISBN 978-92-4-012465-3): >71,000 isolates (71,784 analysed) from >75 countries; five confidence groups plus grading rules; Group 3 = uncertain; unlisted variants are not neutral. 2nd ed. (15 Nov 2023; >52,000 isolates, 67 countries, >30,000 variants) used only as a sensitivity analysis." Remove "63 genes" unless it is recounted from the catalogue file. |
| 4 (WHO) | "A reference, not a predictor" | A catalogue can be run as a rule predictor and is a mandatory baseline. | "Graded reference that can be run as a rule-based predictor (baseline); its source data overlap CRyPTIC, so overlap must be audited." |
| 5 (Billows) | "Hand-built weights; only two major lineages stratified" | Inaccurate: the weights are parsimony-based, derived from the training phylogeny. | "Phylogeny-derived parsimony weights controlling RF split selection; L2/L4 separate models; 80/20 lineage-preserving split, not leave-lineage-out." 18,396 and btad428 are correct. |
| 5 (Yurtseven) | "Feature-level score, not a model repair" | Understates the work: PRPS filtering plus retraining is an operational mitigation. | "PRPS-based SNP filtering with retraining (4,869 genomes); random-split evaluation." |
| 5 (Yu) | "Diagnoses the problem, proposes no repair"; title "ML" | Too strong. The species studied are not TB. | "Over 24,000 genomes, five non-TB pathogens, 6,740 models; engineered confounding; more data did not rescue biased designs; recommends population-aware models, evolutionary feature selection and phylogeny-aware validation, without validating one universal repair." Use the full title ("…confounds machine learning prediction…"). |
| 5 | Stray duplicated "5" | Typo. | Delete. |
| 6 (Hakemi) | "No group labels needed" | Incomplete. | "No training-set group annotations, but assumes a known spurious attribute and fine-tunes an auxiliary model copy's final layer to localise it; arXiv preprint (v2 Sep 2025), venue not verified." |
| 6 (Sun) | "Average improvement of 5.61% across NLP tasks" | Correct as reported, but it is an NLP retraining result. | Keep, adding "reported aggregate in NLP; method retrains on LLM-generated data; not an editing result." |
| 6 (Takehi) | "(preprint/blog, Nov. 2026)"; "Identified a network's training game from 17,253 raw weights" | Not a preprint. 17,253 = all parameters of a tiny 500→32→32→5 policy whose input channels and actions were described to the LLM. The Qwen edit used forward passes on math *training* problems. | "Research blog (not peer-reviewed; no DOI), 2 Nov 2026. Small-network demonstrations with semantic input/output descriptions; Qwen3.5-0.8B loop-fix used up to 50 batched forward passes on training problems; no gain on Gemma-3-270M; sycophancy not identifiable from weights alone." |
| 6 (missing rows) | — | Major omissions. | Add BIG-TB (bioRxiv 2 Feb 2026 + repository), WeightLoop (arXiv 2611.07319, 5 Nov 2026), Wu DNABERT-2 research note (3 Nov 2026), LLMCorr (Findings ACL 2024), FREEFORM (AMIA 2025), LLM-Select (TMLR 2025), LLMTB (*Bioinformatics* 2025), Kulkarni et al. (*Nat Commun* 2026), Hu et al. WSP limitations (arXiv 2611.09382). |
| 7 (gap 1) | "…learn lineage-associated patterns rather than genuine resistance determinants due to overlap between training and testing isolates" | Mixes two separate issues: overlap or close-relative leakage, and genuine lineage effects. | "Random splits that keep close relatives across train and test measure same-population accuracy; performance on unseen lineages can differ, for reasons that include sampling proxies, site effects and real biology." |
| 7 (gap 2) | "Most existing approaches … rely on retraining or manually designed feature weights" | No systematic denominator supports "most". | Name specific approach classes and the information each requires. |
| 7 (gap 3) | "Conventional shortcut mitigation methods often lack biological domain knowledge" | False as a general statement (WHO rules, restricted loci, PRPS, lineage-aware MIC models, LLM-Lasso, FREEFORM). | "Biological knowledge can be integrated by rules and statistical models; whether an LLM adds value beyond these, with equal information, is untested." |
| 7 (gap 4) | "LLM-guided post-hoc weight editing … in genomic ML remains largely unexplored" | Untenable after Wu (3 Nov 2026) and WeightLoop (5 Nov 2026). | Use the candidate-gap sentence in Section D16, item 7. Never use "first". |
| 7 (gap 5) | "Existing weight-editing approaches require further validation…" | Defensible. | Keep, and add "under a sealed, leakage-audited lineage-transfer design against equal-information baselines". |
| 8 (obj 1) | "establish a reproducible AMR prediction benchmark" | BIG-TB already exists. | "Reuse and extend an established TB benchmark design (BIG-TB) with a frozen CRyPTIC v3.4.1 endpoint, overlap audit and nested lineage splits." |
| 8 (obj 2–3) | LR and MLP as equal baselines; Group DRO; single-weight editing | Too broad for 12 weeks; Hakemi's method does not fit LR. | "Penalised LR primary; MLP exploratory (input gates only); add refit-after-removal, calibration, catalogue rule predictor, equal-information deterministic editor." |
| 8 (obj 4) | "framework … to identify and mitigate lineage-driven shortcuts" | Overclaims identification. | "Evaluate whether a catalogue-grounded LLM editor improves pre-specified held-out-lineage outcomes, with protected WHO Group 1/2 determinants and a no-op option." |
| 8 (obj 5) | "confidence intervals and ablation studies" | Resampling unit unspecified. | "Paired cluster-block bootstrap; ≥5 editor realizations; pre-registered primary metric (macro-Brier) and safety margins; ablations listed in Section D11." |
| 9 (SDG) | "Promotes more reliable AMR prediction…" | Implies impact before any result. | "May inform the design of more reliable genomic AMR prediction research; no clinical or surveillance use is claimed." |
| 10 (pipeline) | "LLM reasons (flags shortcuts) → Apply edits (no retraining)" | No information boundary and no comparator parity. | Replace with: "Custodian freeze & audit → source-only inner folds (fit, edit-budget and threshold selection) → LLM proposes bounded edits (validator, protected set, no-op) → once-only held-out-lineage test → audited external replication"; draw Study A and Study B as separate branches; show the =info deterministic editor and refit arms in parallel. |
| 11 (Gantt) | "Report and paper draft" | Implies a publishable outcome; no feasibility gate. | Add a W2–W3 "feasibility and count audit — go/no-go" gate and a W8 "freeze and preregister" gate; rename the final activity "Report (including null results)". |
| 12 [8] | WHO 2nd ed. 2023 | Outdated. | Add: World Health Organization, *Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance*, 3rd ed. Geneva: WHO; 30 Oct 2026. ISBN 978-92-4-012465-3. Keep the 2nd edition as a dated historical reference. |
| 12 [7] | CRyPTIC 2022 only | Missing the data version actually used. | Add: The CRyPTIC Consortium; Fowler P (curator). *The CRyPTIC Consortium Dataset*, v3.4.1. Zenodo; 12 Sep 2026. doi:10.5281/zenodo.22128395. |
| 12 [10] | Sun et al. | Correct. | Add DOI 10.18653/v1/2025.coling-main.543. |
| 12 [11] | "R. Takehi et al., … preprint/blog, Nov. 2, 2026" | Status. | "R. Takehi, J. Teoh, A. Zhang, O. Khattab, 'Sparks of Weight-Space Programming…', research blog post, 2 Nov 2026. https://rikiyat.github.io/blog/weight-space-programming/ (accessed 10 Nov 2026)." |
| 12 [12] | Ge et al. 2021, *J Comput Biol* (single-cell RNA-seq adversarial alignment) | Exists (DOI 10.1089/cmb.2020.0439) but is cited nowhere and is off-topic. | Remove, or cite it explicitly as the source of an adversarial-alignment baseline. |
| 12 [6] | Freschi et al. 2021 *Nat Commun* 12:6099 | The reference exists but is not used in the text. | Use it for population structure on slide 3, or drop it. |
| 12 [5] | Yu et al. | Correct (PLoS Biol 23(12):e3003539, 16 Dec 2025). | Keep. |

## F. Source table

Verification key:
- **Y-lead**: the primary page, record or metadata was re-opened by the synthesis lead on 10 Nov 2026 (IST).
- **Y-role**: verified in a role report from its primary full text, and not re-opened by the lead.
- **Partial**: only metadata or abstract was seen.
- **UNVERIFIED**: could not be confirmed.

| Title | Authors / year | Status | Date | Direct link | What it supports | Limitation | Verified |
|---|---|---|---|---|---|---|---|
| Catalogue of mutations in *M. tuberculosis* complex and their association with drug resistance, 3rd ed. | WHO, 2026 | Official report (technical document) | 30 Oct 2026 | https://www.who.int/publications/i/item/9789240124653 | Current annotation reference: >71,000 isolates (71,784 analysed), >75 countries; Groups 1–5 + rules; unlisted variants not neutral; lineage effects (PZA L1, MFX L3); CRyPTIC as a Category 3 source | Full microdata not public; overlaps CRyPTIC/public genomes | Y-lead (page); PDF figures Y-role |
| Catalogue of mutations…, 2nd ed. | WHO, 2023 | Official guideline | 15 Nov 2023 (corrigenda Jan 2024) | https://www.who.int/publications/i/item/9789240082410 | Deck figures >52,000 isolates, 67 countries, >30,000 variants | Superseded; "63 genes" not found | Y-lead; "63 genes" UNVERIFIED |
| The CRyPTIC Consortium Dataset v3.4.1 | CRyPTIC Consortium; Fowler P (curator), 2026 | Dataset/repository (CC-BY 4.0) | 12 Sep 2026 | https://doi.org/10.5281/zenodo.22128395 | Current data release; quality, trust and duplicate flags; lineage field; VCF/FASTA | 53,897 / 54,057 / 53,916 are different denominators; PREDICTIONS/EFFECTS are not labels | Y-lead (+ local recount) |
| A data compendium associating the genomes of 12,289 *M. tuberculosis* isolates with quantitative resistance phenotypes to 13 antibiotics | CRyPTIC Consortium, 2022 | Peer-reviewed, *PLoS Biol* 20(8):e3001721 | 9 Aug 2022 | https://doi.org/10.1371/journal.pbio.3001721 | 12,289 isolates; 6,814 resistant to ≥1 drug; ECOFF binarisation; "not suitable for measuring prevalence or estimating real-world error rates" | Historical cohort; resistance-enriched | Y-lead (local full text) |
| Epidemiological cut-off values for a 96-well broth microdilution plate… | CRyPTIC Consortium, 2022 | Peer-reviewed, *Eur Respir J* 60:2200239 | 13 Oct 2022 | https://doi.org/10.1183/13993003.00239-2022 | RIF 0.5 / INH 0.1 mg/L research ECOFFs | Not clinical breakpoints; some values disputed | Y-role |
| BIG-TB: A benchmark for prediction and interpretability of sequence-based ML using *M. tuberculosis* genomes | Tasmin, Mohanty, Kulkarni, Farhat, Green, 2026 | Preprint (bioRxiv v1 only) | 2 Feb 2026 | https://doi.org/10.64898/2026.01.30.702134 | 17,942 isolates, 11 drugs; prediction + WHO-variant recovery; high AUC ≠ canonical-variant recovery | No lineage holdout in v1; not peer-reviewed | Y-lead |
| Big-TB-benchmark (README) | SAGE Lab, UMass, 2026 | Repository | Living; read 10 Nov 2026 | https://github.com/SAGE-Lab-UMass/Big-TB-benchmark | L1–L4 leave-one-major-lineage-out; RIF held-out-lineage AUC ~0.96 (README-reported) | Mutable; unlabelled-lineage isolates used in training (Evo2 workflow); not reproduced | Y-lead |
| A convolutional neural network highlights mutations relevant to antimicrobial resistance in *M. tuberculosis* | Green et al., 2022 | Peer-reviewed, *Nat Commun* 13:3817 | 2 Jul 2022 | https://doi.org/10.1038/s41467-022-31236-0 | 10,201 training isolates; 12,848 hold-out; MD-CNN AUC 82.6–99.5%; lineage-variant saliency check | No leave-lineage-out test | Y-lead |
| Feature weighted models to address lineage dependency in drug-resistance prediction from *M. tuberculosis* genome sequences | Billows et al., 2023 | Peer-reviewed, *Bioinformatics* 39(7):btad428 | Online 10 Jul 2023 | https://doi.org/10.1093/bioinformatics/btad428 | 18,396 isolates; parsimony-weighted RF | L2/L4 only; stratified split | Y-lead (metadata); content Y-role |
| Machine learning and phylogenetic analysis allow for predicting antibiotic resistance in *M. tuberculosis* | Yurtseven et al., 2023 | Peer-reviewed, *BMC Microbiol* 23:404 | 20 Dec 2023 | https://doi.org/10.1186/s12866-023-03147-7 | PRPS filtering + ML | Random splits | Y-role |
| Biased sampling driven by bacterial population structure confounds machine learning prediction of antimicrobial resistance | Yu, Wheeler, Barquist, 2025 | Peer-reviewed, *PLoS Biol* 23(12):e3003539 | 16 Dec 2025 | https://doi.org/10.1371/journal.pbio.3003539 | >24,000 genomes, 5 pathogens, 6,740 models; more data does not rescue biased designs; mitigation recommendations | No TB | Y-lead (abstract/metadata); recommendations Y-role |
| Quantitative measurement of antibiotic resistance in *M. tuberculosis* reveals genetic determinants… | CRyPTIC Consortium, 2024 | Peer-reviewed, *Nat Commun* 15:488 | 12 Jan 2024 | https://doi.org/10.1038/s41467-023-44325-5 | Interval/mixed-effects MIC models with lineage and site terms | Observational | Y-lead (metadata); content Y-role |
| Convolutional neural networks quantify antibiotic resistance in *M. tuberculosis* with diagnostic grade accuracy and predict treatment response | Kulkarni, Green, Mann et al., 2026 | Peer-reviewed, *Nat Commun* 17 | 24 Apr 2026 | https://doi.org/10.1038/s41467-026-72225-x | Lineage barcode helps some MIC endpoints; no change for RIF/INH | Stratified CV, not leave-lineage-out | Y-lead (metadata); content Y-role |
| ALPAR: automated learning pipeline for antimicrobial resistance | Yurtseven, Joeres, Kalinina, 2026 | Peer-reviewed, *Bioinformatics* 42(8):btag545 | 22 Jul 2026 | https://doi.org/10.1093/bioinformatics/btag545 | PRPS/GWAS/ML pipeline; DataSAIL splits | Full text not read | Y-lead (metadata) |
| TB-Bench: A Systematic Benchmark of ML and DL Methods for Second-Line TB Drug Resistance Prediction | Brintha VP et al., 2026 | Preprint (bioRxiv) | 13 Apr 2026 | https://doi.org/10.64898/2026.04.08.717138 | Neither ML nor DL clearly beat the catalogue externally (abstract) | Abstract only | Partial |
| Updated TB-Profiler… database of over 171,000 *M. tuberculosis* genomes | Phelan et al., 2026 | Peer-reviewed, *Genome Med* | 14 Sep 2026 | https://doi.org/10.1186/s13073-026-01767-y | Rule-based comparator | Database version must be frozen | Y-lead (metadata) |
| Leveraging large language models to predict antibiotic resistance in *M. tuberculosis* (LLMTB) | Testagrose, Pandey, Serajian, Marini, Prosperi, Boucher, 2025 | Peer-reviewed, *Bioinformatics* 41(Suppl 1):i40–i48 | 2025 (issue 1 Jul 2025) | https://doi.org/10.1093/bioinformatics/btaf232 | Language-model TB AMR prediction on 12,185 CRyPTIC isolates | A trained predictor, not an editor; author claims of "novel mechanisms" are interpretation | Y-lead (PubMed) |
| Knowledge-Driven Feature Selection and Engineering for Genotype Data with LLMs (FREEFORM) | Lee J, Yang S, Baik JY, Liu X, Tan Z, Li D et al., 2025 | Peer-reviewed, AMIA Jt Summits Transl Sci Proc 2025:250–259 | Epub 10 Jun 2025 | https://pubmed.ncbi.nlm.nih.gov/40502214/ | LLM genotype feature selection | Human genotype tasks, not AMR | Y-lead (PubMed; arXiv comment) |
| LLM-Select: Feature Selection with Large Language Models | Jeong, Lipton, Ravikumar, 2025 | Peer-reviewed, TMLR | Apr 2025 (arXiv v2 17 Apr 2025) | https://arxiv.org/abs/2407.02694 | Feature-name-driven selection | Specialised domains | Y-lead (author-stated venue) |
| LLM-Lasso: A Robust Framework for Domain-Informed Feature Selection and Regularization | Zhang et al., 2025 | Preprint (arXiv 2502.10648) | Feb 2025 (v3 Aug 2025) | https://arxiv.org/abs/2502.10648 | Annotation-weighted penalties as a comparator | Not peer-reviewed | Y-role |
| Harnessing Large Language Models as Post-hoc Correctors (LLMCorr) | Zhong, Zhou, Mottin, 2024 | Peer-reviewed, Findings of ACL 2024 | Aug 2024 | https://aclanthology.org/2024.findings-acl.867/ | LLM output correction without retraining (uses validation labels) | No weight edits; not TB | Y-lead |
| Single-weight Model Editing for Post-hoc Spurious Correlation Neutralization | Hakemi, Akhtar, Hassan, Mian, 2025 | Preprint (arXiv 2501.14182) | v1 24 Jan 2025; v2 26 Sep 2025 | https://arxiv.org/abs/2501.14182 | Post-hoc spurious-feature weight edit | Auxiliary fine-tuned probe; presumed spurious attribute; vision | Y-lead (history); methods Y-role |
| Mitigating Shortcut Learning via Smart Data Augmentation based on LLM | Sun, Tan, Guo, Qiang, Li, Zhang, 2025 | Peer-reviewed, COLING 2025, pp. 8160–8172 | Jan 2025 | https://aclanthology.org/2025.coling-main.543/ | LLM shortcut detection; 5.61% reported average | NLP; retraining | Y-lead |
| Sparks of Weight-Space Programming: LLMs can natively read & write neural network weights | Takehi, Teoh, Zhang, Khattab, 2026 | Research blog (not peer-reviewed; no DOI) | 2 Nov 2026 | https://rikiyat.github.io/blog/weight-space-programming/ | Feasibility of LLM weight reading/writing; 17,253-parameter policy MLP; Qwen loop fix | Small/narrow demonstrations; Qwen used training-problem forward passes; Gemma failure | Y-lead |
| Weight-Space Programming of DNABERT-2 | Weimin Wu, 2026 | Research note/blog + repository | 3 Nov 2026 | https://weiminwu2000.github.io/blog/weight-space-programming-dnabert2.html | LLM direct weight editing of a genomic model already exists | One run per arm; strongest arm uses labels; not AMR | Y-lead |
| WeightLoop: Weight-Space Programming with Experimental Feedback | Li M et al., 2026 | Preprint (arXiv 2611.07319) | 5 Nov 2026 | https://arxiv.org/abs/2611.07319 | LLM-written bounded editor for biological predictors driven by measured labels; random-edit and affine-calibration controls | Functional screens, not genomic AMR; label-driven | Y-lead |
| Exploring Weight-Space Programming: Capabilities, Generalization, and Limitations | Hu J et al., 2026 | Preprint (arXiv 2611.09382) | 6 Nov 2026 | https://arxiv.org/abs/2611.09382 | Stochastic trajectories; no-ops; held-out regressions | LLM benchmarks only | Y-lead (history); content Y-role |
| What Did Astra's Edit Actually Do? / No Free Lunch / Does "Sparks" hold up? | Zhang, Shang, Li; Lin; Achintya K J, 2026 | Independent blogs | 4–8 Nov 2026 | https://xxlya.github.io/editlens/ ; https://jonneslin.github.io/weight-space-tax-en.html ; https://achintyakj.tech/blog/weight-space-audit | Edit rationales are not ground truth; side effects | Blogs; narrow tests | Y-role |
| Decode-gLM: Tools to Interpret, Audit, and Steer Genomic Language Models | Maiwald et al., 2025/2026 | Preprint (bioRxiv v3) | 25 Jan 2026 (v3) | https://doi.org/10.1101/2025.10.31.685860 | Genomic-model steering; contamination audit | Activation steering, not LLM editing | Y-role |
| Effect of mutation and genetic background on drug resistance in *M. tuberculosis* | Fenner et al., 2012 | Peer-reviewed, *AAC* 56:3047–3053 | 2012 | https://doi.org/10.1128/AAC.06460-11 | Background × mutation interaction (INH) | Small Swiss cohort | Y-role |
| Whole-genome sequencing of rifampicin-resistant *M. tuberculosis* strains identifies compensatory mutations in RNA polymerase genes | Comas et al., 2012 | Peer-reviewed, *Nat Genet* 44:106–110 | 18 Dec 2011 | https://doi.org/10.1038/ng.1038 | Compensatory *rpoA/rpoC* variants | Association + fitness assays | Y-role |
| Role of epistasis in amikacin, kanamycin, bedaquiline, and clofazimine resistance | Vargas et al., 2021 | Peer-reviewed, *AAC* 65:e01164-21 | 2021 | https://doi.org/10.1128/aac.01164-21 | Epistasis can negate resistance mutations | Body not re-read | Partial |
| A robust SNP barcode for typing *M. tuberculosis* complex strains | Coll et al., 2014 | Peer-reviewed, *Nat Commun* 5:4812 | 1 Sep 2014 | https://doi.org/10.1038/ncomms5812 | Lineage barcodes | Superseded details | Y-role |
| Identifying lineage effects when controlling for population structure improves power in bacterial association studies | Earle et al., 2016 | Peer-reviewed, *Nat Microbiol* 1:16041 | 4 Apr 2016 | https://doi.org/10.1038/nmicrobiol.2016.41 | Risk of over-correcting real lineage effects | GWAS, not prediction | Y-role (abstract) |
| Distributionally Robust Neural Networks for Group Shifts | Sagawa, Koh, Hashimoto, Liang, 2020 | Peer-reviewed, ICLR 2020 | 2020 | https://arxiv.org/abs/1911.08731 | Group DRO baseline | Needs populated source groups | Y-role |
| Last Layer Re-Training is Sufficient for Robustness to Spurious Correlations (DFR) | Kirichenko, Izmailov, Wilson, 2023 | Peer-reviewed, ICLR 2023 | 2023 | https://arxiv.org/abs/2204.02937 | Study B refit comparator | Needs labelled reweighting set | Y-role |
| Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure | Roberts et al., 2017 | Peer-reviewed, *Ecography* 40 | Online 8 Dec 2016 | https://doi.org/10.1111/ecog.02881 | Block CV matched to the transfer task | Ecology methods | Y-role |
| Nonparametric analysis of clustered ROC curve data | Obuchowski, 1997 | Peer-reviewed, *Biometrics* 53:567–578 | Jun 1997 | https://doi.org/10.2307/2533958 | Clustered ROC inference | No TB cluster rule | Y-role |
| Minimum sample size for external validation of a clinical prediction model with a binary outcome | Riley et al., 2021 | Peer-reviewed, *Stat Med* 40:4230–4251 | 24 May 2021 | https://doi.org/10.1002/sim.9025 | Precision-based planning | Not clustered/paired | Y-role |
| TRIPOD+AI / TRIPOD-LLM / PROBAST+AI | Collins 2024; Gallifant 2025; Moons 2025 | Peer-reviewed guidelines (*BMJ*; *Nat Med*; *BMJ*) | 16 Apr 2024; 8 Jan 2025; 24 Mar 2025 | https://doi.org/10.1136/bmj-2023-078378 ; https://doi.org/10.1038/s41591-024-03425-5 ; https://doi.org/10.1136/bmj-2024-082505 | Reporting and appraisal | Not validation | Y-role |
| Target product profiles for TB diagnosis and detection of drug resistance | WHO, 2024 | Official report | 2024 | https://www.who.int/publications/i/item/9789240097698 | Context only (RIF sensitivity >95%; specificity ≥98%) | Not applicable to a retrospective ECOFF benchmark | Y-role |
| Supervised adversarial alignment of single-cell RNA-seq data (deck ref [12]) | Ge et al., 2021 | Peer-reviewed, *J Comput Biol* 28(5):501–513 | May 2021 | https://doi.org/10.1089/cmb.2020.0439 | Exists | Off-topic; not cited in the deck body | Y-lead (Crossref) |
| Population structure, biogeography and transmissibility of *M. tuberculosis* (deck ref [6]) | Freschi et al., 2021 | Peer-reviewed, *Nat Commun* 12:6099 | 20 Oct 2021 | https://doi.org/10.1038/s41467-021-26248-1 | Population structure | Not used in the deck text; numbers not audited | Y-lead (Crossref) |
| Applications of machine learning to the problem of antimicrobial resistance (deck ref [1]) | Anahtar, Yang, Kanjilal, 2021 | Peer-reviewed, *J Clin Microbiol* 59(7):e01260-20 | 2021 | https://doi.org/10.1128/jcm.01260-20 | Background | Review | Y-lead (Crossref) |

## G. Unknowns that cannot be resolved from the deck alone (no guessing)

1. **Counts after cleaning.** Per-lineage R/S counts after sequence QC, subject de-duplication and genomic near-identity blocking. Only the pre-de-duplication counts and a crude subject-level de-duplication are known (Section D1).
2. **Lineage assignment.** Which method the students will use: the `GENOMES.LINEAGE` field, TB-Profiler/Napier, or Coll 2014.
3. **Feature representation.** The exact variant representation, encoding, reference allele, loci, and handling of indels and no-calls.
4. **LLM details.** Which model and snapshot will be used, its training cut-off, cost budget, prompt, and whether tools or browsing are allowed.
5. **What "known resistance status" means.** Whether it is a frozen WHO grade (and which edition), a whole-cohort association, or something derived from the test data.
6. **Target information given to the editor.** Whether the editor receives target genotypes or frequencies (a transductive setup) or any target labels.
7. **MLP edit scope.** What the MLP editor would change: input gates, first-layer columns, readout, or arbitrary hidden weights.
8. **Overlap with WHO data.** The exact overlap between CRyPTIC v3.4.1 accessions and the WHO 2nd/3rd-edition source isolates. WHO states that its complete dataset is not public.
9. **External cohort.** Whether any independent external cohort is available, with compatible AST and no genomic or knowledge overlap.
10. **Margins.** Justified minimum worthwhile effect and safety margins; the 0.01 Brier and 2 pp / 1 pp figures are placeholders.
11. **Clustering parameters.** Block sizes and intraclass correlation (ICC) needed for a power simulation.
12. **Governance.** Whether a test custodian and pre-registration are available.
13. **Deck figure "63 genes".** Its source could not be found.
14. **Pretraining contamination.** Whether a closed LLM was pretrained on CRyPTIC/WHO tables or papers. This cannot be audited fully.
15. **Later BIG-TB versions.** Whether a later, peer-reviewed BIG-TB version will include the repository's lineage-holdout results.

## Appendix 1. Cross-critique highlights (full detail in `cross_critique.md`)

- **Reviewer claims rejected after re-checking:**
  - R1's statement that "63 genes" is landing-page wording: not found → UNVERIFIED.
  - R1's statement that the CRyPTIC 2022 prevalence/error-rate limitation was not in the paper: it is stated explicitly.
  - R5's status for LLM-Select (withdrawn ICLR 2024): it is published in TMLR, Apr 2025.
- **Weakened:**
  - R1's acceptance of the deck's Green et al. limitation: there was a 12,848-isolate hold-out.
  - R2 and R5 treating WHO 2nd ed. as current: the 3rd ed. was published 30 Oct 2026.
  - R3's log-loss primary metric: unbounded and unstable with about 120 resistant isolates in L1.
  - R4's go margins: reviewer-chosen placeholders.
  - LLMTB date: cited as 2025, issue date 1 Jul.
- **Reconciled design conflicts:**
  - **Endpoint:** RIF primary, conditional on the feasibility audit; INH gatekept secondary. R2's argument that RIF is a high-ceiling endpoint is recorded, and a null result is expected to be informative.
  - **Metric:** macro-Brier primary, log loss secondary.
  - **Edit grid:** {1, 0.75, 0.5, 0}, with 0 only for non-protected features.
- **New evidence from the synthesis lead:**
  - The independent recount of CRyPTIC v3.4.1 exactly matched R1.
  - L1 RIF-R is about 119–121, below the 203 needed for ±3 pp at Se 0.95, so L1 is descriptive only.
  - Strong site concentration: L3 RIF-R 70% from one site; L4 57% from another.
  - BIG-TB's Evo2 lineage workflow trains on isolates without a lineage annotation (repository-stated).
  - Deck ref [12] is off-topic.

## Appendix 2. Condensed search log (all 10 Nov 2026, IST)

| Terms / route | Result |
|---|---|
| WHO catalogue 3rd edition 9789240124653 (WebFetch timed out → curl) | 30 Oct 2026; >71,000 isolates; >75 countries; ISBN confirmed |
| WHO 2nd edition 9789240082410 (curl); "63 genes" string search | 15 Nov 2023; 52,000 / 67 / 30,000 confirmed; "63 genes" absent |
| zenodo.org/records/22128395 | v3.4.1, 12 Sep 2026, CC-BY 4.0; file MD5s match local copies |
| BIG-TB bioRxiv 10.64898/2026.01.30.702134; bioRxiv API; GitHub README | v1 only (2 Feb 2026); lineage holdout only in README |
| arXiv abs 2611.07319, 2611.09382, 2501.14182, 2407.02694, 2410.01795 (submission histories) | Dates and author venue comments confirmed |
| weiminwu2000.github.io DNABERT-2 note; rikiyat.github.io WSP blog | 3 Nov 2026 research note; 2 Nov 2026 blog; details confirmed |
| aclanthology 2024.findings-acl.867; 2025.coling-main.543 | LLMCorr venue; Sun et al. pages 8160–8172, 5.61% |
| PubMed E-utilities: FREEFORM; LLMTB; Yu 2025 | AMIA 2025:250–259 (10 Jun 2025); *Bioinformatics* 41(Suppl 1):i40–i48; Yu abstract numbers |
| Crossref: btad428, s41467-026-72225-x, btag545, s13073-026-01767-y, TB-Bench, s41467-023-44325-5, Ge 2021, Freschi 2021, Anahtar 2021 | Metadata and dates confirmed |
| nature.com Green 2022 (curl) | 10,201; 12,848 hold-out; 82.6–99.5% |
| Semantic Scholar API "LLM guided weight editing lineage antimicrobial resistance" | **HTTP 429 (blocked)** |
| PMC12150712 (WebFetch) / OUP LLMTB and Billows pages | 403 / timeout; metadata routes used instead |
| Local CRyPTIC v3.4.1 parquets (pandas recount) | RIF/INH × lineage table reproduced; site concentration computed |

Role-level search logs are in the five role reports.
