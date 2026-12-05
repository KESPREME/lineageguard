# LineageGuard-AMR: new directions with a realistic chance of an honest positive result

Status: COMPLETE (first pass). Date: 14 Nov 2026 (IST).
Scope: dev folds only. Nothing here touches the sealed outer lineages. Every new direction must be pre-registered before any fit, and any gain must be confirmed on untouched data.

## 0. Where we stand (from our own files)
- Study D (EMB, k=50): editor vs frozen-head intercept refit, mean diff 0.0000574 (95% CI -0.0000605 to 0.000173). Null / practically equivalent.
- Stage 8 (exploratory): L2-SP best; fold L4 Brier 0.093620 vs 0.095376 frozen head; diff 0.001757 (95% CI 0.000678 to 0.002885) < delta 0.005.
- Stage 6: only EMB passed the headroom gate of 10 screened drugs. MXF ceiling median > 0.005 but oracle medians not. ETH SSX median > delta, ceiling not.
- Stage 8 interval MIC model (Gaussian interval likelihood mapped to P(MIC>4)) was the worst eligible arm (Brier 0.169). That is a binary-mapped MIC model, not an MIC-primary endpoint.
- Diagnosis: the cross-lineage gap on binary Brier is mostly prevalence / intercept shift. Once the intercept is refit, little binary-Brier headroom is left for EMB. A positive result needs an estimand where headroom exists.

## 1. Raw source log (verification status filled in Section 5)

### 0.1 Our own numbers that set the headroom (copied from main.tex / STAGE6_REPORT.md)
- EMB pseudo-target sizes and resistant counts (main.tex Table, Study D rows): L2 3832 isolates / 1035 R; L4 5423 / 762 R; L3 785 / 162 R. So prevalence ranges from about 14% to 27% across confirmatory targets (L1 descriptive).
- EMB identity (no labels) mean Brier 0.102674; editor 0.093069; frozen-head intercept refit essentially equal. So about 0.0096 Brier is recovered by refitting one intercept on k = 50 labels.
- EMB target-trained ceiling (Stage 5/6 G0) per confirmatory target: 0.009670, 0.019607, 0.008568, 0.014029 (vs identity). After the intercept refit, almost none of that ceiling is left. Conclusion: more binary-Brier adaptation methods on EMB are unlikely to clear delta = 0.005 against the intercept refit. L2-SP (+0.0018) is roughly what is left.
- RIF/INH ceiling medians 0.000682 / 0.003584: no binary-Brier headroom on drug-locus features.
- MXF: Stage 6 per-target ceiling gains 0.0012 to 0.0324 (median above 0.005) but neither edit oracle reached delta. Headroom exists for a better model of MXF; the multiplier action space cannot reach it. This points at features (minor alleles), not edits.

Implication: an honest positive result needs either (a) a setting where the intercept refit is not available (zero target labels), (b) an endpoint other than binary Brier where headroom is real (coverage/very-major-error control, MIC), or (c) a stratum the current feature set cannot see (uncatalogued / rare variants, minor alleles).

## 2. Literature survey 2022-2026 (by theme)
Verification key: [C] DOI resolved on Crossref this session (14 Nov 2026), title/first author matched. [A] abstract text read this session (Crossref abstract, publisher page, or PDF). [S] seen only through a search-result snippet of the page; details beyond title are UNVERIFIED. [X] arXiv abstract page opened. Venue claims not opened are marked UNVERIFIED.

### 2.1 Protein language model (PLM) and structure-based variant-effect features
- **FARM** - Tasmin, Barethiya, Wang, Kang, Chen, Green. bioRxiv 2026, doi:10.64898/2026.07.23.740359 [C][A, PDF p.1]. Variant-level forecasting of resistance for uncertain-significance Mtb missense variants from structure, Rosetta energetics, ESM-2 likelihoods and AAIndex. Trained on 345 WHO-2021 labelled mutations; temporal test on 62 reclassified mutations: recall 80.7%, AUC 0.735; 696 of 4,525 uncertain mutations prioritised. *Closest prior work for direction D4.* It is variant-level, not isolate-level, and not evaluated leave-lineage-out.
- **Fused Ridge** - Tasmin & Green, MLGenX @ ICLR 2025 tiny paper (OpenReview id cwi0o5rrVG) [S: OpenReview abstract text in search result; no DOI]. Structure-smoothness penalty on ridge coefficients; mean AUC 0.766 vs ridge 0.755 vs ESM-2 zero-shot LLR 0.603. Warning sign for D4: zero-shot ESM-2 alone is weak.
- **AMRscope** - Wood et al., bioRxiv 2025, doi:10.1101/2025.09.12.672331 [C][A via search abstract]. ESM-2 embeddings of single mutations; random-split accuracy 0.88; transfer to unseen organisms/genes.
- **Rifampicin structure/chemistry ML** - Lynch et al., bioRxiv 2024, doi:10.1101/2024.08.15.608097 [C]. Sensitivity/specificity figures only from search synthesis [S].
- **Pyrazinamide structure ML** - Carter et al., JAC-AMR 2024, doi:10.1093/jacamr/dlae037 [C]. **PZA GCN** - Dissanayake et al., BMC Microbiology 2026, doi:10.1186/s12866-026-04876-1 [C]. (PZA has no UKMYC phenotype rows in our cohort, so PZA is not usable.)
- **Bedaquiline / Rv0678** - Rivière et al. bioRxiv 2022, doi:10.1101/2022.12.19.521152 [C][A]: RF on 3 sequence + 9 structure features, LOOCV AUC 0.766 on n=44; indels not handled. Rojas et al. bioRxiv 2026, doi:10.64898/2026.02.12.705543 [C][A via search]: 62 missense variants, 5-feature model AUC 0.826, lower in external validation. Sonnenkalb et al., Lancet Microbe 2023, doi:10.1016/S2666-5247(23)00002-2 [C][A via search]. Anlay et al. PLOS ONE 2023, doi:10.1371/journal.pone.0287019 [C][A via search]: Bayesian expert-prior estimates of P(BDQ-R | variant class), wide intervals.
- PLM foundations: Meier et al. 2021 (ESM-1v), bioRxiv doi:10.1101/2021.07.09.450648 [C]; Lin et al. Science 2023 (ESM-2), doi:10.1126/science.ade2574 [C].

### 2.2 Catalogue and regression-based grading (WHO v2 priors)
- **Kulkarni et al., Nature Communications 2025**, doi:10.1038/s41467-025-57174-1 [C][A publisher page]. Multivariable logistic regression on >52,000 MTBC isolates, 15 drugs, benchmarked against WHO catalogue 2nd edition; +3.2 pp mean sensitivity vs SOLO; largest gains for ethambutol, clofazimine, streptomycin, ethionamide. *Closest prior work for any "regression grading" claim; our source model family is already close to this.*
- Verboven et al., PLOS ONE 2022 (TBProfiler association calling), doi:10.1371/journal.pone.0279644 [C]. The "about 82% of catalogue variants uncertain" figure came from a search synthesis only: UNVERIFIED.
- WHO catalogue 2nd ed (2023) and 3rd ed (2026) are already in refs.bib (who2023catalogue2, who2026catalogue3).

### 2.3 MIC regression / ordinal / interval-censored models
- **CRyPTIC GWAS**, PLOS Biology 2022, doi:10.1371/journal.pbio.3001755 [C][A]. Using MIC instead of binary phenotype "increased sample heritability for the new and repurposed drugs by 26% to 37%".
- **CRyPTIC data compendium**, PLOS Biology 2022, doi:10.1371/journal.pbio.3001721 [C].
- **CRyPTIC target-gene LMM**, Nature Communications 2024, doi:10.1038/s41467-023-44325-5 [C][A full text]. Linear mixed model of log2 MIC on 15,211 isolates, lineage and site as fixed effects, cluster random effect; 492 MIC-elevating variants, 91 hypersensitivity-linked. Reports lineage effects "tended to be small" (mean lineage effect 0.41 log2MIC; ratio to median primary allele effect 0.15). Not a transfer / held-out-lineage prediction study.
- **k-mer XGBoost MIC prediction**, PLOS Computational Biology 2024, doi:10.1371/journal.pcbi.1012260 [C][A]. 10,859 CRyPTIC isolates, essential agreement >90-92% (random 75/25 split), external binary check on 15,239 isolates.
- Wang et al., Research Square 2025 preprint, doi:10.21203/rs.3.rs-7621453/v1 [C][A via search]: XGBoost vs CNN for MIC classes.
- Censored-likelihood guidance for MIC: ordinalMIC R package page and a Zenodo record (doi:10.5281/zenodo.23279194) seen only in search [S]: UNVERIFIED.
- Our own Stage 8 interval arm (Gaussian interval likelihood mapped to binary) was the worst eligible arm. It was not an MIC-endpoint study.

### 2.4 Heteroresistance / minor alleles
- **Brankin & Fowler, JAC-AMR 2023**, doi:10.1093/jacamr/dlad039 [C][A]. CRyPTIC; lowering the FRS threshold raised moxifloxacin sensitivity of the WHO catalogue from 85.4% to 94.0% without significant specificity loss; no correlation between minor-allele fraction and MIC magnitude. *Closest prior work for D5.* Catalogue-rule, random cohort, not lineage-held-out, not probabilistic.
- Zhang et al., J Clin Microbiol 2023, doi:10.1128/jcm.00485-23 [C]. Snippet suggests minority resistance variants were more common in Lineage 1: UNVERIFIED (snippet only).
- AAC 2014 gyrA/gyrB heteroresistance study (authors not checked), doi:10.1128/aac.02066-13: title from search only [S], pre-2022 background.

### 2.5 Phylogeny-aware / lineage-aware / hierarchical models
- Billows et al., Bioinformatics 2023, doi:10.1093/bioinformatics/btad428 [C] (lineage feature weighting; already cited as billows2023).
- Yurtseven et al., BMC Microbiology 2023, doi:10.1186/s12866-023-03147-7 [C][A]. Phylogeny-related parallelism score for feature filtering (PATRIC data).
- CRyPTIC 2024 LMM above (lineage fixed effects small). No paper found that fits partial-pooling (hierarchical Bayesian) lineage-specific variant effects and evaluates on a held-out lineage: candidate gap, but the expected gain is small given our L2-SP result and the small CRyPTIC lineage effects.

### 2.6 Conformal / selective prediction / abstention
- Papangelou et al., Frontiers in Bioinformatics 2025, doi:10.3389/fbinf.2025.1507448 [C][A via search]. Conformal predictors in genomic medicine, incl. Mondrian/label-conditional variants under label shift.
- Inda-Díaz et al., mBio 2026, doi:10.1128/mbio.03431-25 [C][A]. Deep model on 3 million AST results + conformal prediction; not genomic.
- Hessel et al., medRxiv/openRxiv 2026, doi:10.64898/2026.08.27.26361401 [C][A via search]. Prospective evaluation (99 E. coli isolates) with conformal abstention: 9.6% / 14% / 22% abstention at 90/95/97.5% confidence.
- Corvelo Benz et al., J Comput Biol 2025, doi:10.1177/15578666251396558 [C]. Knowledge-graph conformal for MALDI-TOF AMR.
- VAMP-Net (arXiv 2512.21786, Dec 2025) [X title/date only]: TB resistance with quality-aware confidence; no abstention per search synthesis [S].
- Theory: Podkopaev & Ramdas, "Distribution-free uncertainty quantification for classification under label shift", arXiv 2103.03323 [X]; UAI 2021 / PMLR v161 (proceedings URL seen in search) [S]. Gibbs, Cherian & Candès, "Conformal prediction with conditional guarantees", arXiv 2305.12616 [X].
- No TB-WGS paper was found that evaluates conformal or selective prediction under leave-one-lineage-out with label-shift correction: candidate gap (search limits in Section 6).

### 2.7 Label-shift / test-time adaptation (unlabelled target)
- Saerens et al. 2002 (already cited, saerens2002).
- Lipton, Wang & Smola, "Detecting and correcting for label shift with black box predictors", arXiv 1802.03916 [X]; ICML 2018 venue UNVERIFIED this session.
- Alexandari, Kundaje & Shrikumar, "Maximum likelihood with bias-corrected calibration is hard-to-beat at label shift adaptation", arXiv 1901.06852 [X]; ICML 2020 venue UNVERIFIED this session.
- Sun, Murphy, Ebrahimi & D'Amour, "Beyond invariance: test-time label-shift adaptation for distributions with spurious correlations", arXiv 2211.15646 [X].
- No AMR/TB genomic paper found that applies MLLS/BBSE prior correction to a held-out lineage: candidate gap.

### 2.8 Genomic / bacterial foundation models
- BIG-TB (already cited, tasmin2026bigtb): DNA foundation models did not beat the best simple DNA baselines in its setting (per our Novelty_LitCheck.md).
- Bacformer: Wiatrak et al., bioRxiv 2025, doi:10.1101/2025.07.20.665723 [C]; BacBench benchmark repo [S].
- LLMTB: Testagrose et al., Bioinformatics 2025, doi:10.1093/bioinformatics/btaf232 [C][A], transformer LLM on 12,185 CRyPTIC isolates.
- Verdict: low chance of an honest positive on our budget and the field's own benchmark is negative.

### 2.9 Compensatory mutations
- Napier et al., Sci Rep 2023, doi:10.1038/s41598-023-27516-4 [C]; Goig et al., Lancet Microbe 2023, doi:10.1016/S2666-5247(23)00110-6 [C]; Lempens et al., Microbial Genomics 2023, doi:10.1099/mgen.0.001109 [C]. These link rpoA/rpoC compensation to transmission and fitness, not to MIC. RIF failed the ceiling gate. Compensatory features are also lineage-linked, so they are a shortcut risk. Not recommended as a primary direction.

### 2.10 Multi-drug / multitask
- Chen et al., EBioMedicine 2019 (multitask WDNN), doi:10.1016/j.ebiom.2019.04.016 [C][A via search]; Green et al., Nat Commun 2022 (multitask CNN), doi:10.1038/s41467-022-31236-0 [C]; MuseAMR (Liu et al. 2026, doi:10.64898/2026.07.20.26358475) [C] is multi-label with few-shot transfer. Multitask is not novel, and co-resistance (MDR) borrowing is a predictive-association shortcut. Not recommended as primary.

## 3. Candidate assessment (novelty, feasibility, hypothesis, headroom, risk)
Feasibility key: data = CRyPTIC v3.4.1 genotypes (with allele fraction, already used in Stage 8 features arm), UKMYC MIC/LOG2MIC and PHENOTYPE_QUALITY (UKMYC_PHENOTYPES.parquet on box), lineage labels. Dev folds L2-L4 only, pseudo-targets as in Study D. Student budget = CPU, hours not weeks.

| # | Candidate | Closest prior work | Novel vs that? | Feasible? | Where is headroom (our numbers) | Main risks | Verdict |
|---|---|---|---|---|---|---|---|
| C1 | Zero-label prior-shift correction on all unlabelled target genotypes (MLLS/EM with bias-corrected calibration; BBSE as a second arm) | Saerens 2002; Lipton 2018; Alexandari 2020 (general ML). No TB/AMR lineage-transfer use found | Yes for the application + estimand; not a new algorithm | Very cheap; reuses B0 | The k=50 intercept refit recovers ~0.0096 Brier vs identity on EMB. If the prior can be estimated without labels, most of that is available at k=0, where the comparators are identity and E3 | Label-shift assumption P(X given Y) invariant may fail (site/lineage confounding); EM is sensitive to miscalibration; must confirm protocol allows using unlabelled target genotypes | **Shortlist #1** |
| C2 | Label-shift-aware conformal / selective prediction with very-major-error (VME) control | Papangelou 2025 (genomic conformal); Inda-Díaz 2026, Hessel 2026 (AST conformal); Podkopaev & Ramdas 2021 (theory) | Yes for TB WGS under leave-lineage-out; modest methods novelty | Cheap | Prevalence 14-27% across targets: marginal split-conformal from source is not guaranteed under label shift; label-conditional calibration is (if P(X given Y) is invariant) | Coverage gains may be small in marginal terms; abstention rate may be large; needs a pre-set abstention cap | **Shortlist #2** |
| C3 | MIC-primary interval-censored (or cumulative-link ordinal) model, cross-lineage, with source-anchored few-label adaptation | CRyPTIC 2024 LMM; PLoS CB 2024 k-mer XGBoost (random split); Wang 2025 | Yes: held-out-lineage MIC transfer + anchored adaptation not found | Moderate; UKMYC MIC on box | CRyPTIC GWAS: MIC raised heritability 26-37% for new drugs; mean lineage effect 0.41 log2MIC (a large fraction of one dilution) is exactly the kind of shift an MIC intercept can absorb | Plate reading noise, censoring, essential agreement near ceiling (>90%); our Stage 8 interval arm failed (but on binary Brier) | **Shortlist #3** |
| C4 | Variant-effect priors (ESM-2 masked-marginal LLR + 3D distance to catalogued resistance residues, FARM-style) as prior means / penalty factors for rare and uncatalogued variants | FARM 2026; Tasmin & Green 2025 fused ridge; AMRscope 2025; Kulkarni 2025 | Yes: isolate-level integration + leave-lineage-out + evaluated on the uncatalogued stratum | Moderate: ESM-2 150M/650M on CPU for a few proteins | Current model pools variants with <5 source carriers, so any isolate whose only candidate variant is rare is effectively invisible. Gains concentrate there | Stratum may be too small (needs a count gate); zero-shot ESM is weak (AUC 0.603 in Tasmin & Green); PZA unusable; must not treat unlisted as neutral, and must not over-call | **Shortlist #4** |
| C5 | Minor-allele (FRS-dosage) features for fluoroquinolones | Brankin & Fowler 2023 | Partial: probabilistic, lineage-held-out, plus lineage dependence of minor alleles | Cheap if AF is in the genotype table (Stage 8 used AF 0.10-0.75 counts) | MXF Stage 6 ceiling gains 0.0012-0.0324 with oracles below delta; Brankin: +8.6 pp sensitivity. Back-of-envelope: rescuing 8% of resistant at 7% prevalence ≈ 0.0045 Brier; at 18% prevalence ≈ 0.011 | Novelty incremental; specificity loss from sequencing noise / mixed infection; gain may sit near delta | **Shortlist #5** |
| C6 | Hierarchical Bayesian partial pooling of lineage effects | CRyPTIC 2024 LMM (fixed lineage effects) | Partial | Yes | Low: L2-SP already gives +0.0018 and lineage effects are small | Duplicates L2-SP | Not shortlisted |
| C7 | Genomic/bacterial foundation models (DNABERT-2, Evo, Bacformer) | BIG-TB, Bacformer, LLMTB | Low | Heavy compute | BIG-TB reports FMs not beating simple baselines | Budget, null risk | Not shortlisted |
| C8 | Compensatory-mutation features | Napier 2023; Goig 2023 | Low | Yes | RIF ceiling 0.000682 | Lineage shortcut; affects fitness not MIC | Not shortlisted |
| C9 | Multitask / cross-drug label borrowing | Chen 2019; Green 2022; MuseAMR 2026 | Low | Yes | Possibly at k=10 | Co-resistance shortcut; association not mechanism | Not shortlisted |
| C10 | More LLM weight-edit variants | WeightLoop; our Study D | Low | Yes | ~0 after intercept refit | Already null twice | Stop |

## 4. Ranked shortlist
General rules for every direction: (1) write and commit a pre-registration (hypothesis, estimand, primary metric, delta or tolerance, comparators, seeds, stopping rule) before any fit; (2) dev folds L2-L4 only; the sealed outer lineages stay sealed; (3) a dev-fold gain is exploratory until it is confirmed on untouched data (the sealed outer run after Freeze 1 and Dr. Singh's sign-off, or an external cohort); (4) no tuning on evaluation rows; (5) associations are not causation; no clinical-validation claim.

### #1 Zero-label prior-shift correction ("label shift, not mechanism shift")
- **Idea.** Re-estimate the target-lineage resistance prevalence from the source model's scores on all unlabelled target isolates (MLLS/EM after bias-corrected temperature scaling fitted on a source inner fold; BBSE confusion-matrix estimator as a second arm), then shift the intercept. No target labels are used.
- **Why it can clear delta honestly.** Our own decomposition says the cross-lineage gap is mostly intercept. On EMB, the k=50 intercept refit recovers ≈0.0096 Brier vs identity (0.102674 to ≈0.093). Stage 8's Saerens EM used only the 50 k-set scores, which is a noisy prior estimate; using thousands of unlabelled target isolates is a different, much lower-variance estimator.
- **Primary metric.** Equal-target mean Brier(identity) − Brier(MLLS) on EMB confirmatory pseudo-targets; superiority if the 95% CI lower bound > delta = 0.005. Key secondary: Brier(MLLS) − Brier(frozen-head at k=10, 20, 50) ("how many labels is unlabelled correction worth"). Also report the absolute prevalence-estimation error.
- **Comparators.** Identity, E3, Saerens EM on k-set only (Stage 8), and frozen-head intercept refit at each k (as an upper reference, not a competitor).
- **Pre-registration sketch.** H1: mean Brier gain vs identity ≥ 0.005 with CI excluding 0.005. H0 otherwise. Calibration set = source inner fold; target scores = all pseudo-target genotypes, labels untouched by the estimator; seeds for bootstrap only. Secondary drugs fixed in advance: the Stage 6 eligible list, Holm-corrected.
- **Fastest dev-fold pilot (≈1 hour CPU).** For fold L4 / target L3 only: fit BCTS on the source inner fold, run MLLS on all L3 scores, report estimated vs true prevalence and Brier vs identity. Stop if the prevalence error is larger than the k=50 binomial SE.
- **Risks.** P(X given Y) shift through site confounding; must confirm with the protocol that unlabelled target genotypes may be used (they are not labels, but this is a new use and must be written into an amendment).

### #2 Label-shift-aware selective prediction with VME control
- **Idea.** Split-conformal on top of B0 with (a) source-pooled calibration (standard), (b) label-conditional (Mondrian by class) calibration, (c) weighted conformal using the C1 prior ratio (Podkopaev & Ramdas). Isolates whose prediction set is {R, S} are abstained ("refer to phenotypic DST").
- **Why positive is plausible.** Label-conditional coverage is preserved under pure label shift by construction; the standard method is not. With target prevalence 14-27% the resistant-class (VME) coverage of the standard method can drift. The study then also tests, honestly, whether P(X given Y) is invariant across lineages.
- **Primary metric.** Worst-target absolute deviation of resistant-class coverage from 1 − alpha (alpha = 0.05) on dev pseudo-targets; success if method (b) or (c) is within a pre-set tolerance (e.g. 2 pp) on every confirmatory target and standard (a) is not, with abstention ≤ a pre-set cap (e.g. 15%). Secondary: selective Brier at fixed coverage; abstention rate.
- **Pre-registration sketch.** alpha, tolerance, abstention cap, calibration split and bootstrap seeds fixed before fit; all three methods run on the same calibration rows; report per-target and per-class.
- **Fastest pilot.** Same fold L4 / L3 target: compute class-conditional coverage of (a) vs (b) from existing Study D source predictions. No retraining.
- **Risk.** The positive may be "coverage is valid" rather than "accuracy is higher". That is still an honest, publishable positive (reliability), but must be described as such.

### #3 MIC-primary cross-lineage prediction with anchored adaptation
- **Idea.** Interval-censored regression on log2 MIC (or cumulative-link ordinal over dilution steps) using drug-locus features; source fit; transfer to the pseudo-target with (i) no adaptation, (ii) MIC-intercept refit on k labels, (iii) L2-SP in MIC space. Drugs pre-specified: EMB, MXF, LEV, plus one new drug from Stage 6 eligible list (BDQ or CFZ) as secondary.
- **Why plausible.** MIC carries more information than the binary call (CRyPTIC GWAS heritability +26-37% for new drugs). EMB canonical embB M306 variants sit near the ECOFF, so the binary label is noisy exactly where the model is uncertain. A 0.41 log2MIC mean lineage effect (CRyPTIC 2024) is a sizeable fraction of one dilution, so an MIC intercept can move essential agreement.
- **Primary metric.** Essential agreement (predicted within ±1 doubling dilution) on pseudo-targets; pre-set delta, e.g. +3 pp vs (i) and vs a mode-MIC-per-genetic-signature baseline. Secondary: censored log-likelihood; derived binary Brier (only secondary, to avoid repeating the Stage 8 failure).
- **Fastest pilot.** EMB fold L4 / L3: fit interval regression on source, report EA of (i) vs mode-MIC baseline. Quality filter fixed in advance (PHENOTYPE_QUALITY).
- **Risks.** EA ceiling effects; plate/reading noise; MIC has more site effects (reader method). Pre-specify the site covariate handling.

### #4 Variant-effect priors for uncatalogued and rare variants
- **Idea.** Compute ESM-2 masked-marginal LLR and distance-to-catalogued-resistance-residue for every missense variant in candidate genes (embB/embA/embC/ubiA for EMB; Rv0678/atpE/pepQ for BDQ/CFZ; ethA/inhA for ETH; katG for INH as a secondary). Use them as prior means or as adaptive penalty factors in the elastic net, so rare variants are no longer pooled to zero. Unlisted variants are not treated as neutral; they get a prior-informed coefficient with uncertainty.
- **Why plausible.** The source model pools variants with <5 source carriers. Isolates whose only candidate-gene change is such a variant are the place where both identity and the intercept refit are blind. Stage 6 says the edit oracles could not reach the ETH/MXF ceilings; new features can.
- **Primary metric.** AUROC and Brier on the pre-defined "uncatalogued stratum" of each pseudo-target (isolates with ≥1 rare/uncatalogued non-synonymous candidate-gene variant and no WHO Group 1/2 variant), vs the same model with pooled rare variants. Pre-set delta (e.g. AUROC +0.05).
- **Gate first (pre-registered).** Count the stratum before any fit, like Stage 6: e.g. ≥30 resistant and ≥30 susceptible isolates per pseudo-target. If no drug passes, stop and report.
- **Fastest pilot.** Count the stratum for EMB, ETH, BDQ, CFZ (genotypes + counts only; Stage 6 style). Then ESM-2 150M LLR for embB variants only.
- **Risks.** Small stratum; ESM zero-shot weak; structure files and residue mapping errors; over-calling resistance.

### #5 Minor-allele (FRS-dosage) features for fluoroquinolones
- **Idea.** Replace the AF ≥ 0.75 binary call for catalogued gyrA/gyrB QRDR variants with an AF-dosage feature (and a depth-aware minor-allele indicator), keep everything else fixed.
- **Why plausible.** Brankin & Fowler: +8.6 pp MXF sensitivity on CRyPTIC; our Stage 6 MXF ceiling headroom exists but the edit oracles cannot reach it.
- **Primary metric.** MXF and LEV mean Brier gain vs the same model with AF ≥ 0.75 calls, delta = 0.005, Holm across the two drugs. Secondary: sensitivity at fixed specificity; per-lineage minor-allele rate (descriptive).
- **Fastest pilot.** Count MXF-resistant isolates in each pseudo-target whose only QRDR variant has 0.10 ≤ AF < 0.75. If that count is too small, the expected gain is below delta: stop.
- **Risks.** Incremental novelty; sequencing-error minor alleles; mixed infections.

**Recommended package.** #1 + #2 together form one coherent, honest story that follows from our null: lineage transfer failure in TB resistance models is mainly label shift; it can be corrected without labels (C1) and made reliable with label-shift-aware abstention (C2). #3 or #4 is the second study if the team wants biological novelty.

## 5. Verification ledger (14 Nov 2026)
Crossref-resolved this session (raw output: `newdir_sources/crossref_check.txt` plus lookups below): 10.64898/2026.07.23.740359 (FARM), 10.1101/2025.09.12.672331, 10.64898/2026.02.12.705543, 10.1101/2022.12.19.521152, 10.1371/journal.pone.0287019, 10.1093/jacamr/dlae037, 10.1101/2024.08.15.608097, 10.1186/s12866-026-04876-1, 10.1128/jcm.00485-23, 10.1038/s41467-023-44325-5, 10.1371/journal.pbio.3001755, 10.1371/journal.pbio.3001721, 10.1371/journal.pcbi.1012260, 10.21203/rs.3.rs-7621453/v1, 10.1016/j.ebiom.2019.04.016, 10.1038/s41467-022-31236-0, 10.1101/2025.07.20.665723, 10.3389/fbinf.2025.1507448, 10.1177/15578666251396558, 10.64898/2026.08.27.26361401, 10.64898/2026.07.20.26358475, 10.1093/bioinformatics/btad428, 10.1038/s41598-023-27516-4, 10.1016/S2666-5247(23)00110-6, 10.1126/science.ade2574, 10.1101/2021.07.09.450648, 10.1371/journal.pone.0279644, 10.1038/s41598-024-77947-w, 10.1016/S2666-5247(23)00002-2, 10.1093/jacamr/dlad039, 10.1186/s12866-023-03147-7, 10.1093/bioinformatics/btaf232, 10.1099/mgen.0.001109, 10.1038/s41467-025-57174-1, 10.1128/mbio.03431-25.
arXiv abstract pages opened: 1802.03916, 1901.06852, 2103.03323, 2211.15646, 2305.12616, 2512.21786.
UNVERIFIED: conference venues for Lipton 2018 / Alexandari 2020 (not opened); Tasmin & Green MLGenX 2025 (OpenReview text via search only, no DOI); ordinalMIC and Zenodo 10.5281/zenodo.23279194 (search only); TBProfiler "82% uncertain" figure; JCM 2023 "more common in Lineage 1" fragment; AAC 2014 heteroresistance authors; Lynch 2024 and Chen 2019 performance numbers (search synthesis only); ORA thesis 10.5287/ora-pydxk5zp0 (Crossref lookup failed).
Not checked against full text: most papers were checked at abstract level only. Novelty statements are "not found in this search", not proofs of priority.

## 6. Search methods and limits
WebSearch queries (14 Nov 2026) covered: ESM / PLM TB resistance; conformal AMR; CRyPTIC MIC ML; Rv0678 structure ML; minor alleles fluoroquinolone; hierarchical Bayesian lineage; Fowler-lab structure / GNN; multitask TB; bacterial foundation models; uncertain-significance abstention; ordinal / censored MIC; CRyPTIC GWAS; Mondrian conformal; compensatory rpoC ML; MuseAMR; label-shift AMR; PLM prior + leave-lineage-out; Podkopaev & Ramdas; Bayesian catalogue priors; TB uncertainty/abstention. PubMed Central pages returned 403 to the fetch tool; Crossref and publisher pages were used instead. Google Scholar, Scopus and full-text searches were not run. No subagents and no Gemini call were used to write this file; the Gemini critique prompt is in `/workspace/gemini_ask/prompt2.txt` and has not been sent.

## 7. Status
Research and shortlist complete. Next step: send prompt2.txt to Gemini (Argon), assess its critique against sources, then pre-register the chosen direction(s) before any fit.
