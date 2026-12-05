## 1. Novelty Assessment and Missed Prior Work for #1–#5 (Up to Late 2026)

Your core empirical finding—that the cross-lineage binary Brier gap on ethambutol (EMB) shrinks from 0.102674 to 0.093069 via a 1-parameter intercept refit on $k=50$ target labels, leaving virtually no headroom for your Grok 4.7 weight-multiplier editor (mean difference 0.0000574, 95% CI -0.0000605 to 0.000173) or L2-SP (0.001757 gain, below $\delta = 0.005$)—shows that complex weight editing is solving a non-existent problem on catalogued loci. Across your five proposed pivots, methodological novelty is low to absent; any publishable novelty rests entirely on domain-specific diagnostics under leave-one-lineage-out (LOLO) evaluation.

**Direction #1: Zero-Label Prior-Shift Correction (MLLS/BCTS and BBSE)**

Applying Black Box Shift Estimation (BBSE; Lipton, Wang & Smola, 2018, *Proceedings of the 35th International Conference on Machine Learning (ICML)*, PMLR 80:3122–3130, arXiv:1802.03916 [Verified]) and Maximum Likelihood Label Shift with Bias-Corrected Temperature Scaling (MLLS/BCTS; Alexandari, Kundaje & Shrikumar, 2020, *Proceedings of the 37th International Conference on Machine Learning (ICML)*, PMLR 119:222–232, arXiv:1901.06852 [Verified]) has zero algorithmic novelty. In the tuberculosis (TB) genomics literature up to late 2026, LOLO benchmarks—specifically Tasmin, Mohanty, Kulkarni, Farhat & Green (2026, *bioRxiv*, doi:10.64898/2026.01.30.702134, BIG-TB [Verified]) and Billows et al. (2023, *Bioinformatics*, doi:10.1093/bioinformatics/btad428 [Verified])—evaluate static source classifiers without unsupervised target prior estimation. You missed two foundational statistical papers that directly govern whether #1 can work on your data:

* Garg, Wu, Balakrishnan & Lipton (2020, *Advances in Neural Information Processing Systems (NeurIPS)*, 33:3310–3320, arXiv:2003.07554 [Verified]) unify BBSE and MLLS and prove that MLLS error scales inversely with the minimum eigenvalue of the score Fisher information matrix plus predictor miscalibration error.
* Azizzadenesheli, Liu, Yang & Anandkumar (2019, *International Conference on Learning Representations (ICLR)*, arXiv:1903.09734 [Verified]) introduce Regularized Learning under Label Shifts (RLLS) to shrink noisy prior-ratio weights toward 1 when target shift estimation is unstable.

**Direction #2: Label-Shift-Aware Selective Prediction (Conformal Abstention)**

Methodologically, Mondrian and label-shifted split conformal prediction are fully established by Podkopaev & Ramdas (2021, *Proceedings of the Thirty-Seventh Conference on Uncertainty in Artificial Intelligence (UAI)*, PMLR 161:429–439, arXiv:2103.03323 [Verified]) and Gibbs, Cherian & Candès (2023, *arXiv*, arXiv:2305.12616 [Verified]), building on covariate-shift weighted conformal prediction by Tibshirani, Barber, Candès & Ramdas (2019, *Advances in Neural Information Processing Systems (NeurIPS)*, 32, arXiv:1904.06019 [Verified]). In AMR, your literature search correctly identified the closest prior works: Papangelou et al. (2025, *Frontiers in Bioinformatics*, doi:10.3389/fbinf.2025.1507448 [Verified]), Inda-Díaz et al. (2026, *mBio*, doi:10.1128/mbio.03431-25 [Verified]), Hessel et al. (2026, *medRxiv*, doi:10.64898/2026.08.27.26361401 [Verified]), Corvelo Benz et al. (2025, *Journal of Computational Biology*, doi:10.1177/15578666251396558 [Verified]), and VAMP-Net (2025, *arXiv*, arXiv:2512.21786 [Verified]). While none of those papers test conformal abstention under TB LOLO shift, your experimental design contains a theoretical error: for **class-conditional coverage on the resistant class** ($1 - \text{VME}$), Mondrian calibration (arm b) computes its quantile exclusively within source $Y=1$ calibration instances. Multiplying every $Y=1$ instance by a constant prior ratio $\hat{w}(1) = \hat{q}(1)/p(1)$ in Podkopaev & Ramdas's weighted conformal method (arm c) cancels out identically upon weight normalization within class $Y=1$; Podkopaev & Ramdas's prior weighting adjusts **marginal** coverage, not class-conditional Mondrian coverage.

**Direction #3: MIC-Primary Cross-Lineage Prediction with Anchored Adaptation**

You correctly cite the CRyPTIC GWAS heritability paper (The CRyPTIC Consortium, 2022, *PLOS Biology*, doi:10.1371/journal.pbio.3001755 [Verified]), the target-gene linear mixed model (LMM) study (The CRyPTIC Consortium, 2024, *Nature Communications*, doi:10.1038/s41467-023-44325-5 [Verified]), the k-mer XGBoost MIC predictor (The CRyPTIC Consortium, 2024, *PLOS Computational Biology*, doi:10.1371/journal.pcbi.1012260 [Verified]), and Wang et al. (2025, *Research Square*, doi:10.21203/rs.3.rs-7621453/v1 [Verified]). You missed the critical CRyPTIC plate-design and epidemiological cut-off (ECOFF) paper:

* The CRyPTIC Consortium (2022, *European Respiratory Journal*, 60(4):2200239, doi:10.1183/13993003.00239-2022 [Verified]), which documents how CRyPTIC MICs are truncated at plate boundaries, differ between UKMYC5 and UKMYC6 plate layouts, and require a borderline MIC zone for INH, EMB, and ETH.

Because the 2024 *Nature Communications* LMM (doi:10.1038/s41467-023-44325-5) fitted fixed lineage and site effects jointly across all 15,211 isolates rather than predicting on held-out lineages, LOLO ordinal MIC transfer with few-label anchored adaptation is genuinely unstudied on CRyPTIC.

**Direction #4: Variant-Effect Priors (ESM-2 + 3D Distance) for Rare/Uncatalogued Variants**

This space is heavily saturated by works you already listed: FARM by Tasmin, Barethiya, Wang, Kang, Chen & Green (2026, *bioRxiv*, doi:10.64898/2026.07.23.740359 [Verified]), Fused Ridge by Tasmin & Green (2025, *MLGenX Workshop @ ICLR*, OpenReview id:cwi0o5rrVG [Verified in source log]), AMRscope by Wood et al. (2025, *bioRxiv*, doi:10.1101/2025.09.12.672331 [Verified]), Kulkarni et al. (2025, *Nature Communications*, doi:10.1038/s41467-025-57174-1 [Verified]), Rivière et al. (2022, *bioRxiv*, doi:10.1101/2022.12.19.521152 [Verified]), and Rojas et al. (2026, *bioRxiv*, doi:10.64898/2026.02.12.705543 [Verified]). Also relevant are structural resistance predictors such as Carter et al. (2024, *JAC-Antimicrobial Resistance*, doi:10.1093/jacamr/dlae037 [Verified]), Lynch et al. (2024, *bioRxiv*, doi:10.1101/2024.08.15.608097 [Verified]), Dissanayake et al. (2026, *BMC Microbiology*, doi:10.1186/s12866-026-04876-1 [Verified]), and Portelli et al. (2020, *EBioMedicine*, SUSPECT-BDQ [From memory / unsure of exact DOI]). Evaluating on an "uncatalogued stratum" (isolates with $\ge 1$ rare candidate-gene variant and no WHO Group 1/2 mutation) reduces isolate-level prediction to single-variant classification, making #4 an incremental repackaging of FARM (doi:10.64898/2026.07.23.740359) and Fused Ridge (OpenReview id:cwi0o5rrVG).

**Direction #5: Minor-Allele (Allele-Fraction Dosage) Features for Fluoroquinolones**

Novelty is negligible. Brankin & Fowler (2023, *JAC-Antimicrobial Resistance*, doi:10.1093/jacamr/dlad039 [Verified]) already showed on CRyPTIC that lowering the fraction of read support (FRS) threshold increases WHO-catalogue moxifloxacin sensitivity from 85.4% to 94.0% without significant specificity loss and that minor-allele fraction does not correlate with MIC magnitude. Alongside Zhang et al. (2023, *Journal of Clinical Microbiology*, doi:10.1128/jcm.00485-23 [Verified]) and VAMP-Net (2025, *arXiv*, arXiv:2512.21786 [Verified]), replacing a hard $\text{AF} \ge 0.75$ cutoff with continuous AF in an elastic-net classifier is a pipeline preprocessing fix rather than a standalone research contribution.

## 2. Feasibility on CRyPTIC v3.4.1 and Specific Data Traps

Computationally, all five directions are feasible within days on a student CPU budget: #1, #2, #3, and #5 operate on cached logits or sparse drug-locus matrices ($N \approx 10^4$), and #4 requires masked-marginal ESM-2 (Lin et al., 2023, *Science*, doi:10.1126/science.ade2574 [Verified]) forward passes only once per wild-type protein sequence (<15 candidate proteins total), not once per isolate. However, four severe data traps in CRyPTIC v3.4.1 threaten validity:

**Trap 1: Pseudo-Replication from Duplicated L2 Targets**

In Study D, two of your four "confirmatory pseudo-targets" are the **exact same 3,832 L2 isolates** (1,035 resistant), paired with L4 (5,423 isolates / 762 resistant) and L3 (785 isolates / 162 resistant). Averaging unweighted across 4 pseudo-targets double-counts L2 (giving L2 a 50% weight in your mean Brier score) and treats correlated predictions on identical test isolates as independent replicates, invalidating your 95% confidence intervals. You must evaluate on the **3 unique dev target lineages (L2, L3, L4)** or block-bootstrap at the unique isolate/SNP-cluster level.

**Trap 2: UKMYC5 vs UKMYC6 Plate Transition, Censoring, and ECOFF Borderline Noise**

CRyPTIC combined two plate designs (UKMYC5 and UKMYC6) with 5 to 10 doubling dilutions per drug and heavy left-censoring at the lowest well (The CRyPTIC Consortium, 2022, *European Respiratory Journal*, doi:10.1183/13993003.00239-2022 [Verified]). For EMB, the MIC distribution is unimodal/overlapping and canonical *embB* M306 mutants sit directly on the 4 mg/L ECOFF. Your Stage 8 Gaussian interval model failed (Brier 0.169) because fitting a continuous homoscedastic Gaussian likelihood to discrete, heavily left-censored wild-type wells inflates the variance estimate $\hat{\sigma}^2$, severely distorting tail probabilities $P(\text{MIC} > 4\text{ mg/L})$.

**Trap 3: Geographical Site, Plate-Reader, and MDR-Enrichment Confounding with Lineage**

CRyPTIC oversampled MDR isolates and pooled laboratories across 22+ countries where lineage is strongly collinear with collection site, plate batch (UKMYC5 vs UKMYC6), and clinical sampling strategy (The CRyPTIC Consortium, 2022, *PLOS Biology*, doi:10.1371/journal.pbio.3001721 [Verified]; The CRyPTIC Consortium, 2024, *Nature Communications*, doi:10.1038/s41467-023-44325-5 [Verified]). What you call "lineage shift" between L2 (27.0% EMB-R) and L4 (14.1% EMB-R) is heavily confounded with laboratory site and MDR-clinic sampling enrichment.

**Trap 4: Unfiltered Minor-Allele Artifacts in CRyPTIC v3.4.1**

In the genotype tables, calls with $0.10 \le \text{AF} < 0.75$ conflate genuine within-host heteroresistance with cross-sample contamination, mixed-lineage co-infections, and low-coverage sequencing errors. Using raw AF without filtering on sequencing depth/support and excluding mixed-lineage calls will fit laboratory sequencing noise.

## 3. Most Likely Failure Modes and Pre-Registrable Fast Pilots + Stop Rules

**Direction #1 (Zero-Label Prior-Shift Correction)**

* **Why it will likely fail:** Statistical confusion between **prior shift under fixed $P(X \mid Y)$** and **conditional penetrance shift $P(Y \mid X)$**. Supervised intercept refitting on $k=50$ labels adjusts $P(Y \mid X)$ (the log-odds of resistance *given* the same genotype $X$). By contrast, MLLS and BBSE observe only unlabelled genotypes $X$ in the target lineage. If $P(Y \mid X)$ were invariant across lineages and only the frequency of *embB* mutations $P(X)$ changed, your unadapted source model B0 would already be calibrated in the target lineage, and MLLS/BBSE would *corrupt* it by shifting the intercept! Conversely, because the `0.0096` EMB Brier gap in Study D arises from a shift in $P_T(Y=1 \mid X)$ (borderline *embB* mutants crossing the 4 mg/L ECOFF at higher rates in L2 than L4), unlabelled genotypes $X$ contain no direct information about how $P_T(Y=1 \mid X)$ changed.


* **Pre-registrable pilot and stop rule:** On Fold L4 source $\to$ L3 pseudo-target (and one L2 check), compute the empirical class-conditional score means $E[\hat{p}_0(X) \mid Y=0]$ and $E[\hat{p}_0(X) \mid Y=1]$ in source vs target, and run MLLS/BCTS on unlabelled target scores. **Stop rule:** Abort #1 if $\vert{}\hat{\pi}_{\text{MLLS}} - \pi_{\text{true}}\vert{} > 0.05$ or if mean Brier gain vs identity across the 3 unique dev target lineages (L2, L3, L4) is $< 0.004$.



**Direction #2 (Label-Shift-Aware Conformal Selective Prediction)**

* **Why it will likely fail:** Point-mass collapse on genetically wild-type ($X = \mathbf{0}$) isolates. Because WHO catalogue / B0 sensitivity for EMB resistance is below 95% (roughly 8–15% of phenotypically EMB-resistant isolates carry no catalogued drug-locus variant), more than 5% of true resistant ($Y=1$) isolates receive the baseline wild-type score $\hat{p}_{\text{WT}}$. Consequently, the 95th percentile of resistant nonconformity scores ($1 - \hat{p}_0(X)$) equals $1 - \hat{p}_{\text{WT}}$. Any non-randomized split-conformal method targeting 95% resistant-class coverage ($\alpha_R = 0.05$) must include $R$ in the prediction set of **every wild-type isolate**, producing $\{R, S\}$ abstention on 70%–85% of the entire cohort and blowing past your 15% abstention cap.


* **Pre-registrable pilot and stop rule:** Using existing Study D source inner-fold predictions on Fold L4, inspect the empirical 95th percentile of $1 - \hat{p}_0(X)$ among $Y=1$ isolates. **Stop rule:** If $\ge 5\%$ of source $Y=1$ isolates have zero non-zero features ($X = \mathbf{0}$), stop immediately—95% VME coverage at $\le 15\%$ abstention is mathematically impossible on B0.



**Direction #3 (MIC-Primary Cross-Lineage Prediction)**

* **Why it will likely fail:** Step-function insensitivity of Essential Agreement (EA, within $\pm 1$ doubling dilution). Over 73%–86% of EMB target isolates are susceptible and cluster tightly around the wild-type modal dilution, where a trivial "mode MIC per genetic signature" baseline already achieves $>90\%$ EA (as seen in the >90–92% EA of The CRyPTIC Consortium, 2024, *PLOS Computational Biology*, doi:10.1371/journal.pcbi.1012260 [Verified]). Because EA is discretized to integer $\log_2\text{MIC}$ steps, shifting continuous predictions by the mean lineage effect of $0.41\text{ log}_2\text{MIC}$ (The CRyPTIC Consortium, 2024, *Nature Communications*, doi:10.1038/s41467-023-44325-5 [Verified]) will rarely jump across a bin boundary, yielding $< 3\text{ pp}$ EA change.


* **Pre-registrable pilot and stop rule:** Fit a cumulative-link ordinal model on Fold L4 source and compute the **oracle constant shift** in latent $\log_2\text{MIC}$ space on L3. **Stop rule:** If the oracle constant shift improves EA by $< 3.0\text{ pp}$ over unadapted ordinal predictions or the mode-per-signature baseline, drop EA as the primary metric.



**Direction #4 (ESM-2 + 3D Distance Priors on the Uncatalogued Stratum)**

* **Why it will likely fail:** Severe sample-size under-powering in the uncatalogued stratum combined with weak zero-shot PLM signal. Tasmin & Green (2025, *MLGenX @ ICLR*, OpenReview id:cwi0o5rrVG [Verified in source log]) already showed zero-shot ESM-2 LLR achieves only 0.603 AUC on TB resistance variants. Once you remove all isolates with a WHO Group 1/2 variant, a small target lineage like L3 ($N=785$, 162 resistant total) will have far fewer than 30 resistant isolates carrying a rare missense candidate-gene variant. At $n_R = 30$, the 95% confidence interval half-width on AUROC is $\approx \pm 0.08$, making a $+0.05$ AUROC gain statistically undetectable.


* **Pre-registrable pilot and stop rule:** Tabulate exact stratum counts ($n_R, n_S$ with $\ge 1$ rare missense candidate variant and no Group 1/2 variant) across L2, L3, and L4 for EMB, ETH, BDQ, and CFZ before extracting any ESM-2 features. **Stop rule:** Abort #4 if fewer than two drugs have $\ge 50$ resistant and $\ge 50$ susceptible uncatalogued-stratum isolates in each unique dev target lineage.



**Direction #5 (Minor-Allele Dosage Features for MXF and LEV)**

* **Why it will likely fail:** Population-level Brier dilution. Even if minor alleles ($0.10 \le \text{AF} < 0.75$) rescue 8.6% of MXF-resistant isolates (Brankin & Fowler, 2023, *JAC-Antimicrobial Resistance*, doi:10.1093/jacamr/dlad039 [Verified]), at a 10% target resistance prevalence those rescued isolates constitute only $0.86\%$ of the cohort. Their maximum possible contribution to overall Brier reduction is $\approx 0.006$, which is easily offset below $\delta = 0.005$ by false-positive minor-allele noise in the 90% susceptible majority—just as your Stage 8 minor-allele count arm failed on EMB.


* **Pre-registrable pilot and stop rule:** In source inner-CV on Fold L4, count MXF- and LEV-resistant isolates whose *only* QRDR (`gyrA`/`gyrB`) mutation has $0.10 \le \text{AF} < 0.75$ and compute the inner-CV Brier delta. **Stop rule:** Stop if source inner-CV Brier reduction is $< 0.005$ on either drug.



## 4. Defensibility of the "Label Shift, Not Mechanism Shift" Framing and Required Reviewer Evidence

Framing your Study D and Stage 8 nulls around **"intercept/calibration shift rather than relative variant-effect (mechanism) shift"** is scientifically honest and publishable as a diagnostic benchmark paper—**if and only if you correct your terminology**.

Calling your finding "pure label shift" ($P_T(X \mid Y) = P_S(X \mid Y)$ with $Y \to X$, per Lipton et al., 2018, *ICML*, arXiv:1802.03916 [Verified]; Schölkopf et al., 2012, *ICML*, arXiv:1206.6473 [Verified]) will be rejected by a statistical reviewer because AMR genomics is causally $X \to \text{MIC} \to Y$. Your results actually show **invariance of relative variant log-odds ($\beta_1, \dots, \beta_p$) accompanied by a shift in baseline log-odds ($\beta_0$, calibration-in-the-large)**. That baseline log-odds shift occurs because:

1. Uncatalogued resistance mechanisms and MDR co-selection change the base rate of resistance among genetically wild-type isolates ($P(Y=1 \mid X=\mathbf{0})$) across lineages and clinical sites.


2. For borderline drugs like EMB, a small shift in the continuous MIC distribution ($0.41\text{ log}_2\text{MIC}$ mean lineage effect; The CRyPTIC Consortium, 2024, *Nature Communications*, doi:10.1038/s41467-023-44325-5 [Verified]) pushes *embB* M306 carriers across the binary 4 mg/L ECOFF without changing the relative ranking of mutations.



To publish this diagnostic framing, a senior reviewer will demand four concrete pieces of evidence on your dev folds (and confirmed on outer folds):

1. **Murphy (1973) Brier Score Decomposition:** Decompose Brier into Calibration-in-the-Large, Calibration Slope, Resolution, and Uncertainty (Murphy, 1973, *Journal of Applied Meteorology*, 12(4):595–600, doi:10.1175/1520-0450(1973)012<0595:ANVPOT>2.0.CO;2 [Verified]) across all 12 studied drugs (RIF, INH, and the 10 Stage 6 drugs), proving quantitatively that $>80\%$ of the cross-lineage excess risk over the target-trained ceiling is Calibration-in-the-Large (intercept) while Resolution (AUROC) and Slope are invariant.


2. **Explicit Two-Sample Tests of $P(X \mid Y)$ vs $P(Y \mid X)$:** Test whether $P_T(\hat{p}_0(X) \mid Y=y) = P_S(\hat{p}_0(X) \mid Y=y)$ holds for $y \in \{0, 1\}$ using Kolmogorov-Smirnov and Maximum Mean Discrepancy tests (Rabanser, Günnemann & Lipton, 2019, *Advances in Neural Information Processing Systems (NeurIPS)*, 32, arXiv:1810.11953 [Verified]), and separately report $P(Y=1 \mid X=\mathbf{0})$ vs $P(Y=1 \mid X \neq \mathbf{0})$ across lineages.


3. **Site vs Lineage Variance Partitioning:** Run a within-lineage, leave-one-site-out control (e.g., holding out collection laboratories within L4 and within L2) to quantify how much of the `0.0096` EMB intercept shift is laboratory/MDR-sampling confounding rather than Mtb phylogeny.


4. **Deduplicated Target Inference:** Recompute all Study D and Stage 8 confidence intervals across the 3 unique dev pseudo-target lineages (merging or selecting one L2 comparison) so L2 is not double-counted.



## 5. Single Best Direction for an Honest Positive Result and Exact Pre-Registration

Among your five candidates, **Direction #3 (Cross-lineage cumulative-link ordinal MIC regression with few-label MIC-intercept / L2-SP adaptation)** is the most likely to yield a real, honest positive result that survives confirmation on the sealed outer folds—**provided you replace coarse $\pm 1$ dilution Essential Agreement (EA) as the primary metric with Interval-Censored Ordinal Ranked Probability Score (RPS) or Censored Negative Log-Likelihood (NLL)**.

Why #3 beats the others:

* Unlike binary Brier on EMB (where only `0.0018` headroom remains after an intercept refit) or #1 (where unlabelled $X$ cannot detect a shift in $P(Y \mid X)$), quantitative MIC preserves heritability (+26–37% for new/repurposed drugs; The CRyPTIC Consortium, 2022, *PLOS Biology*, doi:10.1371/journal.pbio.3001755 [Verified]) and exhibits a systematic $0.41\text{ log}_2\text{MIC}$ lineage shift across drugs (The CRyPTIC Consortium, 2024, *Nature Communications*, doi:10.1038/s41467-023-44325-5 [Verified]).


* Switching from your failed Stage 8 homoscedastic Gaussian interval model to a **proportional-odds cumulative-link ordinal regression** over the discrete UKMYC dilution wells eliminates the Gaussian distributional misspecification and handles left/right plate censoring exactly.


* A single scalar ordinal intercept shift $\delta_0$ (or L2-SP in ordinal logit space) fitted on $k=50$ target MICs shifts all cumulative log-odds thresholds $\text{logit } P(\text{MIC} \le c_j \mid X) = \alpha_j - (\delta_0 + X^\top \beta)$ simultaneously, directly absorbing the lineage/site baseline MIC shift across the entire dilution range.



**Exact Pre-Registration Specification for #3:**

* **Population & Quality Gate:** CRyPTIC v3.4.1 isolates with valid `LOG2MIC` passing `PHENOTYPE_QUALITY` (concurrence of $\ge 2$ reading methods per The CRyPTIC Consortium, 2022, *European Respiratory Journal*, doi:10.1183/13993003.00239-2022 [Verified]), evaluated across the 3 unique dev pseudo-target lineages (L2, L3, L4) on pre-specified drugs **EMB, MXF, and LEV** (with Holm-Bonferroni correction across the 3 drugs).


* **Model & Comparators:** Proportional-odds cumulative-link model on B0 features with (i) no adaptation, (ii) 1-parameter ordinal intercept refit on $k=50$ target MICs (20 random draws), and (iii) ordinal L2-SP on $k=50$ target MICs, plus a non-parametric "mode-MIC-per-genetic-signature" baseline.


* **Primary Metric & Margin:** Mean **Ordinal Ranked Probability Score (RPS)**—the discrete multi-threshold generalization of Brier score across the $M$ plate dilution cutoffs, $\text{RPS} = \frac{1}{M}\sum_{m=1}^{M} (F_{\text{pred}}(c_m) - \mathbb{I}(\text{MIC} \le c_m))^2$, properly masked for left/right censored wells—requiring a relative reduction of **$\ge 5.0\%$ in mean Ordinal RPS** (or absolute $\Delta \text{RPS} \ge 0.005$ per threshold) for (ii)/(iii) vs (i) with the 95% cluster-bootstrap CI lower bound exceeding the margin. Report within-1-dilution EA (both overall and stratified by non-wild-type isolates) and censored NLL as pre-registered secondary metrics.



## 6. Stronger Alternatives You Have Not Considered

**1. Three-Zone (Susceptible / Borderline-Abstain / Resistant) Ordinal Triage Instead of Binary ECOFF Classification**

The CRyPTIC Consortium (2022, *European Respiratory Journal*, doi:10.1183/13993003.00239-2022 [Verified]) explicitly concluded that binary ECOFF thresholding is biologically inappropriate for INH, EMB, and ETH because canonical mutations (such as *embB* M306V/I) produce MIC distributions straddling the ECOFF, necessitating a **Borderline MIC** category. Using the cumulative-link ordinal model from #3, map each isolate's predicted probability distribution across dilution wells into three probabilities: $P(\text{MIC} < \text{ECOFF})$, $P(\text{MIC} = \text{ECOFF}\text{ [Borderline]})$, and $P(\text{MIC} > \text{ECOFF})$. Pre-register a triage rule that abstains ("borderline — refer to phenotypic DST") whenever predicted probability mass in the borderline well exceeds a source-calibrated threshold, and evaluate whether three-zone triage eliminates cross-lineage calibration drift and cuts Very Major Errors on called isolates below 5% at a bounded referral rate. This fixes the wild-type point-mass failure mode of #2 while grounding abstention directly in plate dilution biology.

**2. Hierarchical Empirical-Bayes Prior Pooling by Biophysical Variant Class (Replacing #4)**

Instead of pooling all variants with $<5$ source carriers into a single undifferentiated bucket (your current B0) or relying on weak zero-shot ESM-2 scores (AUC 0.603; Tasmin & Green, 2025, OpenReview id:cwi0o5rrVG [Verified in source log]), partition rare/unlisted candidate-gene variants into three deterministic biological strata: (a) high-confidence Loss-of-Function (frameshift, stop-gain, start-loss in non-essential resistance genes such as *katG*, *ethA*, *Rv0678*), (b) missense variants within $8\,\text{\AA}$ of the drug-binding pocket / catalogued resistance residues, and (c) distal missense variants. Fit a hierarchical logistic/ordinal model on source folds where each rare variant $j$ in stratum $s$ shrinks toward a learned stratum mean $\mu_s$ ($\beta_j \sim \mathcal{N}(\mu_s, \tau_s^2)$) rather than toward zero. This avoids treating unlisted variants as neutral, requires zero LLM or PLM compute, and retains statistical power because only three stratum hyper-means $\mu_s$ are estimated across all rare variants.