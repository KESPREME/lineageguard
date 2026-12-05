# LineageGuard-AMR: failure analysis of Studies A to F

Compiled 14 Nov 2026, Asia/Kolkata (IST). DEV-ONLY. No sealed file was opened, no model was fit, and no labels were read for this document. It feeds a later Gemini critique.

Rules kept: no invented numbers or citations; no test-set tuning; unlisted variants are not treated as neutral; association is not causation; no clinical claims; no contact with anyone.

## 0. Source availability (read this first)

| Requested source | Status |
|---|---|
| Cloud agent store `/cursor/stores/bc-23c3fd0f-a65a-565c-b408-bdbe8d5c6615` | Contains only `artifacts/custodian_bundle/` and `artifacts/reseal_v2/`. **No repo tree, no `prereg/*.md`, no `outputs/stage8`–`stage11`.** |
| `prereg/StudyE_DevResult.md` | NOT FOUND on the box. Study E numbers are taken from `/workspace/gemini_ask/prompt3.txt`, which summarises the dev result. |
| `prereg/StudyE2_DevResult.md` | NOT FOUND. Study E2 numbers are taken from the summary in `/workspace/gemini_ask/prompt4.txt`. |
| `prereg/StudyF_DevResult.md` | NOT FOUND. Study F numbers are taken from the task brief (the parent's summary). Three further numbers come from the parent's chat relay and are marked "chat relay". |
| Stage 8 | `/workspace/lineageguard/paper/evidence/stage8/Stage8_Exploratory.md` and `paper/main.tex` §4.7. |
| Stages 9–11 outputs | NOT FOUND. The Stage 11b bug audit is still running and has no output here. |

A secondary-source warning: `prompt3.txt`, `prompt4.txt` and the task brief are summaries we wrote. They are not result files. Every E, E2 and F number below should be re-checked against the repo's JSON when the store is synced.

One structural fact from the store matters for every next study. The sealed bundle holds **INH and RIF labels only**: `artifacts/reseal_v2/fold_L{1..4}_{INH,RIF}_labels.lgseal.age2`, and the same eight files are listed in `custodian_bundle/RUN.md`. **Ethionamide, clofazimine and ethambutol have no sealed hold-out.** Their lineage labels were open from the start: `LitReview_ML.md` §0 counted them from the CRyPTIC parquet. The Stage 6 screen also scored ETH on all pseudo-targets, L1 included (`paper/main.tex`, Table 3 note).

## 1. Per-study table

Failure classes: **D** = design, **P** = power, **M** = metric or operating point, **L** = leakage or bug, **S** = model selection, **B** = biology ceiling.

| Study | Hypothesis | Primary result (CI) | Source | Why it failed | Class |
|---|---|---|---|---|---|
| **A** (zero-label LLM edit, RIF/INH) | A frozen Grok editor improves the elastic-net B0 by at least δ=0.005 Brier under LOLO | Not tested. AP-4 veto: median greedy-oracle gain was RIF 0.001134 (6 pseudo-targets) and INH 0.002474 (9), both below δ | `paper/main.tex` §4.1, Table 1 | Even an oracle editor could not reach δ. RIF and INH are saturated. WHO v2 combined sensitivity is RIF 93.3% and INH 91.6% (`LitReview_ML.md` §1). A Brier margin cannot be met when the catalogue already explains almost all resistance. | B, D |
| **B** (n=50-label editor, RIF/INH) | Same, with 50 target labels | Not tested. AP-11 veto: median oracle gain was RIF 0.000896 and INH 0.002646. An intercept-only refit (arm F1) *raised* query Brier on average in every fold. | `paper/main.tex` §4.1 | Same ceiling as A. The k-label update had nothing to correct. | B, D |
| **C** (source-only methods, Stage 5) | Some source-only method in this feature space beats B0 by δ | Gate G0 failed. Median target-trained ceiling gain was RIF 0.000682 and INH 0.003584. No Study C method was run. On 5 of 15 rows the target-trained ceiling was *worse* than B0. | `results_src/STAGE5_REPORT.md` §1; `paper/main.tex` §4.2 | Even a model trained on the target itself does not reach δ. That is a ceiling, not a method failure. | B |
| **D** (LLM editor vs equal-label baselines, EMB) | The editor beats the strongest equal-information baseline by δ at k=50 | Δ(frozen head − editor) = 0.0000574, 95% CI [−0.0000605, 0.000173]. The 90% CI [−0.0000456, 0.000156] lies inside ±0.005, so this is practical equivalence. No-edit was kept on 66 of 80 draws. | `paper/main.tex` §4.5 (Study D primary) | The frozen-head intercept refit already captures the gain: identity 0.102674 → editor 0.093069, frozen head 0.093126. The editor usually declines to edit, so it collapses to the intercept refit. The four-target mean counts the same 3,832 L2 isolates twice (`Stage8_Exploratory.md` check 1). The source model was chosen using Stage 6 ceilings on the same pseudo-targets (`Stage8_Exploratory.md`, "Held"). | D (recalibration absorbs the gain), S |
| **Stage 8** (exploratory, EMB) | Some anchored or augmented few-label arm clears δ over the frozen head | Selection on L3 picked L2-SP. On the L4 confirmation, Δ(frozen head − L2-SP) = 0.001757, CI [0.000678, 0.002885]; with targets also resampled, [0.000497, 0.003146]. `beats_delta` = false. | `Stage8_Exploratory.md` (L4 confirmation); `paper/main.tex` §4.7 | The effect is real but sits wholly below δ. AUROC across eligible arms on the L3 slice spans only 0.868142–0.872471 (interval-MIC arm excluded), so no arm changed ranking; gains were calibration only. L2-SP's λ selection was unstable: λ=100 on 19 draws and λ=0.01 on 18. Stage 8 reused Study D's pseudo-targets, so it is exploratory by construction. | D, M, S |
| **E** (ordinal MIC + L2-SP, EMB primary; MXF, LEV secondary) | L2-SP cuts censoring-masked RPS by ≥5% vs unadapted source ordinal at k=50, site-cluster LB > 0.05 | **EMB passed its own primary.** RPS fell 15.0% (seed CI 12.1–17.8%; site-cluster CI 8.1–25.5%), from 0.09268 to 0.07877. But at the ECOFF, ordinal Brier was 0.128 vs 0.081 for the binary frozen head. VME among called-R was 0.65 and abstention was 0. MXF L4 −1.1%. LEV site-cluster CI −0.8% to 21.8%, so LEV fails. | `gemini_ask/prompt3.txt` | The comparator used zero target labels, so any k=50 method should beat it. RPS mass sits mostly inside the wild-type MIC range, so a gain there need not mean better resistance calls. The shift arm (0.09352) was worse than no update, which points to overfitting J−1 thresholds on 50 isolates. Triage abstention of 0 is a rule bug, and "VME among called resistant" is not the CLSI definition (`StudyE2_MethodsResearch.md` §0 items 2–5). | D, M, L |
| **E2** (E against a fair baseline) | The E candidate beats a 2-parameter calibration-slope (intercept + slope) refit | EMB ratio 0.11, CI lower bound 0.049, below the pre-set 0.05. Failed on L3 (−6.6% to −10.7%). The 2-parameter refit recovers 53% (EMB) and 89% (LEV) of full L2-SP. | `gemini_ask/prompt4.txt` ("WHERE WE ARE"). Per-arm A0–A4, PPO and k-only results: NOT FOUND. | Once the baseline is fair, most of E's gain is intercept and scale recalibration. The near-miss lower bound (0.049 vs 0.05) rests on 7–8 site clusters. The confirmation fold went the wrong way. | D (recalibration absorbs the gain), P |
| **F** (ETH discrimination: LoF burden + rare missense + ESM + AF; CFZ secondary) | ETH model beats the de-leaked catalogue rule on ΔAUROC, ΔAUPRC **and** Δsensitivity at the rule's specificity (conjunction) | Pooled L2+L3+L4, n=10444, R=1426. ΔAUROC +0.042 [0.017, 0.089]. ΔAUPRC +0.018 [−0.018, 0.080]. Δsensitivity at the rule's specificity of 0.931 was −0.079. **Primary failed.** | Task brief; `StudyF_DevResult.md` NOT FOUND | (1) **Operating point.** The rule is one ROC point at specificity 0.931 (sensitivity 0.749, chat relay: "0.749 → 0.670"). The model's ROC passes below that point, so curves cross. Its gain sits at lower specificity and among rule-negatives. (2) **Conjunction.** ΔAUPRC's CI includes 0, so the rule fails on two of three legs. (3) **Selection.** Source inner CV picked B4 (ESM, AUROC 0.884). B2 (naive rare-missense count) had AUROC 0.901. (4) **Possible bug.** CFZ B0 AUROC was 0.449, below chance. Leaky WHO v2 string-match sensitivity was 0.03 for ETH, against about 0.75 published. Both point to variant-key mapping, and the Stage 11b audit is open. (5) **PLM claim.** In the uncatalogued stratum, B4 vs B2 = −0.031. | M, S, L, D |

Study F secondaries, from the task brief: inhA-wt ΔAUROC +0.129 (CI [0.069, 0.230], chat relay). Uncatalogued stratum, B5 vs B1: +0.183 [0.104, 0.315]. B4 vs B2: −0.031. Baseline AUROC 0.842 → 0.884 (chat relay). Stratum sizes for inhA-wt and uncatalogued: NOT FOUND. The pre-registered numeric margins for F: NOT FOUND in a file. `gemini_response4_notes.md` §6 lists Gemini's *suggested* margins, labelled "Gemini guesses, not results". Whether the locked plan adopted them is NOT FOUND.

## 2. Cross-cutting failure patterns

### P1. The gain was calibration, and recalibration baselines absorbed it (A–E2)

Every binary EMB study improved Brier through the intercept or scale, not through ranking.

- Study D: the editor and the frozen-head intercept refit agree to 0.0000574 Brier (`main.tex`).
- Stage 8: arm AUROCs on the L3 slice span 0.868–0.872. L2-SP's resolution was 0.076980 against 0.077208 for the target editor, while reliability differed more: 0.007455 vs 0.008836 (`Stage8_Exploratory.md`).
- E2: a 2-parameter refit recovers 53% (EMB) and 89% (LEV) of L2-SP (`prompt4.txt`).

Lesson: under LOLO on CRyPTIC, P(Y) and calibration shift are cheap to fix with k labels. A method claim must win on discrimination or on a stratum where recalibration is neutral by construction. Study F was the first study designed that way, and it is the first to show a ranking gain.

### P2. The pass rule was a conjunction of legs, or an absolute margin that the ceiling cannot reach

- δ=0.005 Brier is unreachable for RIF and INH even by the target-trained ceiling (Study C: 0.000682 and 0.003584). Stage 6 also failed ETH on the Brier ceiling (0.003851 vs δ=0.005317, `main.tex` Table 3). Yet Study F later found ΔAUROC +0.042 on ETH. **The Brier-based headroom gate screened out the one drug where a ranking gain existed.** Brier mixes calibration and ranking, so it is the wrong gate for a discrimination hypothesis.
- Study F required ΔAUROC, ΔAUPRC and Δsens to all pass. With three legs that are correlated but not identical, the chance of passing all three is below the chance of passing any one, and AUPRC is noisy at 14% prevalence (CI width 0.098). This is not a reason to relax F after the fact. It is a reason to pre-register one primary and treat the rest as secondaries in the next study.

### P3. The operating point was set at the extreme specificity of a rule

A deterministic catalogue rule is a single ROC point. Study F compared at that point's specificity, 0.931. The de-leaked rule is stricter than WHO's own published ETO operating point, which is 85.9% specificity (`LitReview_ML.md` §1). A model with higher AUROC can sit below a single point when the curves cross, which is what F shows: +0.042 AUROC and −0.079 sensitivity at 0.931.

Partial AUC over a pre-specified high-specificity range (McClish 1989 [C]; Dodd & Pepe 2003 [C]; Ma et al. 2013 [C]) summarises that region instead of one knife-edge point. The field mostly reports sensitivity/specificity pairs against the catalogue and accepts a specificity cost. Kulkarni 2025 [C] reports ETH +9.4 pp sensitivity with −3.7 pp specificity versus SOLO (`LitReview_ML.md` §3.2). F's matched-specificity primary was therefore stricter than published practice. That makes it defensible, but it is a design choice, not a law.

### P4. Source inner-CV chose the worse rung (F, Stage 8)

- F: inner CV picked B4 (0.884) over B2 (0.901).
- Stage 8: L2-SP λ was split almost evenly between 100 and 0.01 across draws.

Inner CV inside the source pool assumes the source distribution matches the target. Under lineage shift it rewards features that fit source-lineage idiosyncrasies. ESM scores are per-variant and continuous, so they can fit lineage-linked alleles. Varma & Simon 2006 [C] and Krstajic et al. 2014 [C] show that CV-tuned error estimates are biased unless selection is nested. Roberts et al. 2017 [C] argue for blocked CV, by phylogenetic or other structure, when data are structured.

Fix: select rungs by **leave-one-source-lineage-out** inside each outer fold, with a pre-registered parsimony rule (pick the simplest rung within one standard error of the best). Do not switch to B2 now for Study F. That would be selection on evaluation results.

### P5. Possible feature-pipeline bugs (E, F)

- F: CFZ B0 AUROC 0.449, below chance. WHO v2 string-match ETH sensitivity 0.03 vs about 0.75 published. A below-chance AUROC usually means a sign, label or key mismatch, not biology.
- E: the triage rule could not abstain, and VME used a non-CLSI denominator (`StudyE2_MethodsResearch.md` §0.5).
- Stage 8: an embB × embA-promoter product was fit without literature support (`Stage8_Exploratory.md`).

Direction of bias is unknown. If the key mismatch degrades B0 and the de-leaked rule more than the burden features, F's ΔAUROC is inflated. If it drops LoF or missense calls from the model, ΔAUROC is understated. **All F numbers are provisional until Stage 11b reports.**

### P6. Small resistant counts and few clusters (E, E2, F)

Resistant counts per lineage, pre-QC, from `LitReview_ML.md` §0:

| Drug | Resistant isolates per lineage | Total |
|---|---|---|
| ETH | 52 in L3 | |
| CFZ | 15/208/35/156 | |
| BDQ | 4/60/26/39 | 191 |
| LZD | 16/53/8/75 | |
| DLM | 15/65/18/49 | |

Study E site-cluster CIs rest on 7–8 sites (`prompt3.txt`). Study F's ΔAUROC CI implies an SE of about 0.018 (computed in `fa_sources/power_out.txt`). A naive Hanley–McNeil SE for a single AUC of 0.88 at R=1426 is about 0.006. The cluster and lineage resampling therefore costs a large variance inflation, and margins set without that in mind are underpowered. With only 7–8 clusters, wild cluster bootstrap is the better-supported option (Cameron, Gelbach & Miller 2008 [C]).

### P7. Reuse of the same development pseudo-targets (D, Stage 8, F)

- Stage 6 ceilings selected the source model on the same pseudo-targets that Study D evaluated.
- Stage 8 reused Study D's targets.
- The L2 evaluation set (3,832 isolates) appears twice in four-target means (`Stage8_Exploratory.md`).
- ETH has no sealed set (Section 0), and all four lineages' ETH labels have been seen at least through Stage 6 Brier medians.

Every later ETH study is exploratory unless it uses data none of A–F touched.

### P8. Comparator strength was uneven

- Study E compared against a zero-label model, so it passed easily.
- E2 compared against a fair 2-parameter refit, and the gain shrank and failed.
- Study D's warm start was unanchored (`Stage8_Exploratory.md` check 4).

The pattern: results look positive against weak comparators and vanish against fair ones.

## 3. Methods from the literature that address these failures

All DOIs were checked on Crossref on 14 Nov 2026. Raw JSON is in `fa_sources/*.json` and the summary table is `fa_sources/crossref_checks.tsv`. Abstracts were read from Europe PMC where marked [A] (`fa_sources/epmc_abstracts.txt`). Claims about a source go no further than its title or the abstract read.

### 3.1 Comparing classifiers at matched operating points

- McClish DK. *Analyzing a portion of the ROC curve.* Med Decis Making 1989. doi:10.1177/0272989X8900900307 [C]. Standardised partial AUC (pAUC) over a specificity range.
- Dodd LE, Pepe MS. *Partial AUC estimation and regression.* Biometrics 2003. doi:10.1111/1541-0420.00071 [C].
- Ma H, Bandos AI, Rockette HE, Gur D. *On use of partial area under the ROC curve for evaluation of diagnostic performance.* Stat Med 2013. doi:10.1002/sim.5777 [C][A]. The standardised pAUC rises as the range widens, and its uncertainty can be lower than for the full AUC. **The range must be fixed before looking.**
- DeLong ER, DeLong DM, Clarke-Pearson DL. Biometrics 1988. doi:10.2307/2531595 [C]. A test for correlated AUCs.
- Demler OV, Pencina MJ, D'Agostino RB. *Misuse of DeLong test to compare AUCs for nested models.* Stat Med 2012. doi:10.1002/sim.5328 [C][A]. For nested models, the DeLong test is conservative when the added predictor has no association. Test the association first, then estimate ΔAUC with a CI. The B0 ⊂ B1 ⊂ … ⊂ B5 ladder is nested.
- Pepe MS, Kerr KF, Longton G, Wang Z. *Testing for improvement in prediction model performance.* Stat Med 2013. doi:10.1002/sim.5727 [C][A]. "No improvement" nulls are equivalent to "Y is not a risk factor given X". The authors recommend estimation, not testing, for performance gains.

Implications for LineageGuard:

- Pre-register one primary, a standardised pAUC over a specificity range fixed by an external anchor. An example anchor is WHO's published ETO specificity of 85.9% (`LitReview_ML.md` §1), giving a range of [0.859, 1.0].
- Report Δsensitivity at fixed specificities as secondaries.
- For nested rungs, test the feature association (likelihood-ratio test in the source fit), then estimate ΔAUC with a lineage/site-cluster CI.

### 3.2 Model selection under distribution shift

- Varma S, Simon R. BMC Bioinformatics 2006. doi:10.1186/1471-2105-7-91 [C][A]. Error estimates from CV-tuned models are biased. Nested CV fixes this.
- Krstajic D et al. *Cross-validation pitfalls when selecting and assessing regression and classification models.* J Cheminform 2014. doi:10.1186/1758-2946-6-10 [C].
- Roberts DR et al. *Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure.* Ecography 2017. doi:10.1111/ecog.02881 [C]. Title-level support for blocked or phylogenetic CV.
- Yu, Wheeler, Barquist. PLOS Biol 2025. doi:10.1371/journal.pbio.3003539 [C]. Population structure inflates AMR accuracy under random splits (already in `LitReview_ML.md` §3.11).
- Steyerberg EW et al. *Validation and updating of predictive logistic regression models.* Stat Med 2004. doi:10.1002/sim.1844 [C]. The updating ladder (intercept → slope → refit) behind the E2 baseline.
- Nosek BA et al. *The preregistration revolution.* PNAS 2018. doi:10.1073/pnas.1708274114 [C].
- Gulrajani I, Lopez-Paz D. *In search of lost domain generalization* (ICLR 2021; arXiv:2007.01434). **UNVERIFIED.** The arXiv DOI 10.48550/arXiv.2007.01434 returned 404 on Crossref (it is a DataCite DOI), and the paper was not opened this session. It is commonly cited for the point that the model-selection method matters under domain shift. Do not cite until checked.

Implications for LineageGuard: inside each outer fold, select a rung by leave-one-source-lineage-out, not by pooled inner CV. Add a pre-registered tie-break: the simplest rung within one SE of the best. Never select on the outer or pseudo-target fold.

### 3.3 Rare-variant aggregation

- Li B, Leal SM. AJHG 2008. doi:10.1016/j.ajhg.2008.06.024 [C]. Collapsing (CMC).
- Madsen BE, Browning SR. PLoS Genet 2009. doi:10.1371/journal.pgen.1000384 [C]. Weighted-sum burden.
- Wu MC et al. *SKAT.* AJHG 2011. doi:10.1016/j.ajhg.2011.05.029 [C][A]. A variance-component test that adjusts for covariates, with analytic power and sample-size calculations.
- Lee S et al. *SKAT-O.* AJHG 2012. doi:10.1016/j.ajhg.2012.06.007 [C].
- Lee S, Abecasis GR, Boehnke M, Lin X. *Rare-variant association analysis: study designs and statistical tests.* AJHG 2014. doi:10.1016/j.ajhg.2014.06.009 [C].

Implications for LineageGuard:

- Burden tests are powerful when most rare variants act in one direction. SKAT-type tests are powerful when effects are mixed. ethA LoF fits the burden case.
- Rare-missense effects may be mixed. B2's naive count beating B4 is consistent with that, but this is not tested.
- Use these as **association** evidence (gene-level, lineage as a covariate) that justifies a burden feature. They are not themselves predictors.
- Rare unlisted variants enter as their own burden term, never as zero or "neutral".

### 3.4 Homoplasy and phylogeny-aware resistance discovery

- Farhat MR et al. Nat Genet 2013. doi:10.1038/ng.2747 [C][A]. Convergent-evolution scan (phyC). It recovered 100% of a set of known markers in 123 genomes, 47 of them resistant.
- Collins C, Didelot X. *treeWAS.* PLoS Comput Biol 2018. doi:10.1371/journal.pcbi.1005958 [C][A]. Phylogenetic GWAS robust to population structure and recombination.
- Lees JA et al. *pyseer.* Bioinformatics 2018. doi:10.1093/bioinformatics/bty539 [C].
- Earle SG et al. *Identifying lineage effects when controlling for population structure improves power in bacterial association studies.* Nat Microbiol 2016. doi:10.1038/nmicrobiol.2016.41 [C].
- Coll F et al. Nat Genet 2018. doi:10.1038/s41588-017-0029-0 [C]. Genome-wide analysis of MDR/XDR TB.
- Hicks ND et al. Nat Microbiol 2018. doi:10.1038/s41564-018-0218-3 [C].

Implications for LineageGuard:

- Gemini's critique asked for a label-blind filter on lineage marker alleles (`gemini_response4_notes.md` §2b).
- A homoplasy count (independent emergences on an unlabelled tree) is label-free, so it is leak-safe.
- Distinct alleles at the same codon arising independently are a stronger resistance prior than an allele that marks one clade.
- treeWAS and pyseer give phylogeny-aware association tests for the burden features.

### 3.5 How published TB WGS models report gains against the catalogue

- Walker TM et al. Lancet Infect Dis 2015. doi:10.1016/S1473-3099(15)00062-6 [C].
- CRyPTIC Consortium & 100,000 Genomes Project. NEJM 2018. doi:10.1056/NEJMoa1800474 [C]. First-line susceptibility prediction.
- Walker TM et al. *2021 WHO catalogue.* Lancet Microbe 2022. doi:10.1016/S2666-5247(21)00301-3 [C].
- CRyPTIC. *Data compendium of 12,289 isolates.* PLOS Biol 2022. doi:10.1371/journal.pbio.3001721 [C].
- Green AG et al. *CNN for M. tuberculosis AMR.* Nat Commun 2022. doi:10.1038/s41467-022-31236-0 [C][A]. Reports AUCs, and "higher sensitivity" or "higher specificity than state-of-the-art" for each model.
- Kulkarni S et al. Nat Commun 2025. doi:10.1038/s41467-025-57174-1 [C]. Sensitivity and specificity versus SOLO on the grading data; ETH +9.4 pp sensitivity, −3.7 pp specificity (`LitReview_ML.md` §3.2).
- Billows N et al. Bioinformatics 2023. doi:10.1093/bioinformatics/btad428 [C]. Lineage-aware random forests, AUC 0.60–0.98.

Implication for LineageGuard: the norm is a sensitivity/specificity pair against the catalogue, often with a specificity cost, and often on non-independent data. A LOLO, de-leaked comparison with a pre-registered high-specificity pAUC primary is stricter than this norm and is defensible to a reviewer. "Higher AUROC" alone is not enough, because the catalogue is a single point, not a curve.

## 4. Ranked next-study designs

**Prerequisite gate G0′ (not a study).** Close the Stage 11b audit first. Then pass a pre-registered positive control: the WHO v2 Group 1+2 rule, applied by string match to CRyPTIC ETH, must give a sensitivity in a band set *before* re-running. WHO's 74.8% (73.6–76.0) was computed on overlapping data, so the band should be wide, and it must be written down first. CFZ B0 AUROC must also be above 0.5. If G0′ fails, no model result is reported.

**Confirmation data problem (applies to all ETH designs).** ETH has no sealed labels (Section 0). Every A–F ETH number came from labels already viewed. Options, in order of honesty:

1. An external cohort not in CRyPTIC. Not yet identified; overlap with WHO and BIG-TB data must be checked; UNVERIFIED.
2. A pre-registered site hold-out or other untouched partition, frozen before any new fit. It is weaker, because ETH site labels were seen in aggregate.
3. Pooled LOLO on L2–L4 re-run as an **exploratory replication**, labelled so.

Option 3 cannot support a confirmatory claim.

### Rank 1: Study G1, catalogue-anchored rescue of rule-negatives (ETH)

- **Design.** Keep every de-leaked rule-positive call. Rank rule-negatives with a fixed, simple burden model (ethA truncating-LoF + rare-missense count + AF). This is the structure of rungs B1/B2; it is not a choice among F's rungs made on evaluation results. The burden model is fitted in source lineages only, with the catalogue re-derived per fold as in F. katG and rpoB are banned as features. Rare unlisted variants count in the burden; they are not set to zero.
- **Pre-registered primary.** Δsensitivity of rule+rescue vs rule alone, with a fixed specificity allowance: specificity ≥ rule specificity − 0.03, a non-inferiority margin. The allowance is anchored on the published ETH trade-off of −3.7 pp in Kulkarni 2025, not on our data. Use the pooled L2+L3+L4 lineage/site-cluster bootstrap. Success: lower bound of Δsensitivity > 0 **and** lower bound of Δspecificity > −0.03.
- **Why it should now pass.** By construction it cannot lose rule-positive true positives, so it removes the curve-crossing that sank F's sensitivity leg. F's uncatalogued-stratum gain (+0.183 [0.104, 0.315], B5 vs B1) shows ranking signal exactly where rescue spends its false-positive budget.
- **Power** (`fa_sources/power_out.txt`, binomial approximation). Rule-negative R ≈ 358 (1,426 × (1 − 0.749)). Overall detectable Δsensitivity at 80% power is 0.023–0.033 for paired discordance of 0.10–0.20. Cluster resampling inflates the variance. F's empirical SE of ΔAUROC (≈0.018) suggests a design effect of several-fold, so expect a detectable Δsensitivity nearer 0.05–0.08. L3 alone (52 R) is not powered (MDE 0.12–0.17).
- **P-hacking risk: high.** F's results are known, so the allowance (0.03), the rescue rule and the stratum were all chosen with that knowledge. Mitigations:
  - Fix every number in a dated amendment before running.
  - Run it once.
  - Report it as exploratory unless confirmed on option 1 or 2 above.
  - Report the full ROC and the strict 0.931-specificity point too.

### Rank 2: Study G2, pAUC primary with leave-one-source-lineage-out rung selection (ETH)

- **Design.** The same B0–B5 ladder. Rungs are selected per outer fold by leave-one-source-lineage-out, with the parsimony tie-break (simplest rung within one SE).
- **Pre-registered primary.** Standardised pAUC (McClish) over specificity [0.859, 1.0], the WHO-published ETO specificity, against the de-leaked rule treated as a one-point ROC (linearly interpolated). Secondaries: ΔAUROC, and Δsensitivity at 0.931 and at 0.859. For nested rungs, test association first, then estimate ΔAUC (Demler 2012; Pepe 2013).
- **Why it should now pass.** It fixes F's two non-bug failures: the single-point comparison and inner-CV rung selection. F's ΔAUROC lower bound (0.017) was already above 0.
- **Power.** At F's empirical SE of about 0.018, a ΔAUROC near 0.05 is needed for 80% power on a lower bound above 0, and about 0.06 for a lower bound above 0.01 (`power_out.txt`). F's observed +0.042 is below that, so a pAUC primary is likely to be noisier still. **Honest expectation: borderline.**
- **P-hacking risk: high.** We know B2 scored 0.901 and that F lost at 0.931. Choosing the [0.859, 1] range now is informed by that knowledge. The range is anchored on an external number, which helps, but this still needs untouched confirmation data.

### Rank 3: Study G3, phylogeny-aware burden association with MIC (ETH), as an association claim and not a predictor claim

- **Design.**
  - Gene-level burden (ethA truncating, ethA rare missense) against log2 ETH MIC, interval-censored.
  - Lineage effects and a phylogenetic or kinship term are included (Earle 2016; pyseer/treeWAS).
  - SKAT-O as a sensitivity analysis.
  - A label-free homoplasy count from the unlabelled tree is used to down-weight clade-marker alleles.
- **Pre-registered primary.** The burden effect size, with CI, in the inhA/fabG1-wild-type subset, estimated within each lineage and then pooled (random effects).
- **Why it should pass.** It asks a smaller question that F already supports: inhA-wt ΔAUROC +0.129 (chat relay), and B2 strong. It does not need to beat the catalogue at its operating point.
- **Power.** Within inhA-wt, the R count is NOT FOUND, so it must be computed before registration. L3 (52 R) contributes little; L2 (627) and L4 (779) carry the estimate (pre-QC, `LitReview_ML.md` §0).
- **Claim limit.** Association conditional on lineage, not causation and not clinical utility. **P-hacking risk: moderate.** The feature definitions exist already; fix the variant classes and the AF threshold before running.

### Rank 4: CFZ (and BDQ, descriptive) Rv0678 burden, only after G0′

CFZ pooled L2+L3+L4 R = 399 (pre-QC). The detectable paired Δsensitivity is 0.044–0.063 before cluster inflation (`power_out.txt`). BDQ has 4–60 R per lineage and stays descriptive. This design is meaningless until the AUROC of 0.449 is explained. **Risk:** if the bug fix changes CFZ dramatically, any margin set afterwards is post hoc.

### What can and cannot be claimed from Study F as it stands

**Can claim (DEV-ONLY, exploratory, provisional on Stage 11b):**

- Under pooled leave-one-lineage-out on L2–L4 ETH, the pre-specified model ranked resistant isolates above susceptible ones better than the de-leaked catalogue: ΔAUROC +0.042, 95% CI [0.017, 0.089].
- The gain was larger in the inhA-wt subset (+0.129) and among uncatalogued isolates (B5 vs B1 +0.183 [0.104, 0.315]).
- The PLM score added nothing over a naive rare-missense count (B4 vs B2 −0.031). The PLM-novelty claim is dropped, as pre-registered.

**Cannot claim:**

- That the primary passed. It failed: Δsensitivity −0.079 at specificity 0.931, and the ΔAUPRC CI includes 0.
- Superiority over the catalogue at its operating point.
- That B2 is "the model". It was not selected by the registered procedure.
- Any CFZ result.
- That the numbers are final before the bug audit.
- Generalisation to unseen lineages beyond L2–L4, or confirmation on untouched data. ETH has no sealed set.
- Causation, or any clinical or diagnostic utility.

## 5. Verification ledger

- Crossref: 35 DOIs queried; 34 resolved. The arXiv DOI for Gulrajani & Lopez-Paz 2021 returned 404 and is UNVERIFIED. Two resolved DOIs turned out to be unrelated papers and were **dropped**: 10.1186/s13073-019-0650-x (Phelan 2019) and 10.1186/s13073-019-0675-1 (Lindstrand 2019). Neither is the Chen 2019 WDNN paper. One resolved paper is not cited above: Yang 2019 *DeepAMR* (10.1093/bioinformatics/btz067). Files: `fa_sources/crossref_checks.tsv`, `fa_sources/*.json`.
- Europe PMC abstracts: `fa_sources/epmc_abstracts.txt`, 8 abstracts read.
- Power arithmetic: `fa_sources/power.py` → `fa_sources/power_out.txt`. These are normal and binomial approximations with labelled assumptions: discordance 0.10–0.20, S = 7R in the Hanley–McNeil line. They are not study results.
- Not opened this session: full texts of any cited paper. Claims are limited to titles and the abstracts read.
- Gemini critique numbers (`gemini_response*.md`, `gemini_response4_notes.md`) are Gemini's claims. Its suggested margins are not results.
