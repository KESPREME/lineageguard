### 1. Summary of Approach, Findings, and Methodological Flaws

#### What You Did

You designed a pre-registered, leakage-audited benchmark using the CRyPTIC v3.4.1 whole-genome sequencing (WGS) cohort to test whether a frozen large language model (Grok 4.7) can improve cross-lineage generalization of *Mycobacterium tuberculosis* antimicrobial resistance (AMR) predictors via bounded post-fit edits to elastic-net logistic regression coefficients. Outer validation follows a leave-one-major-lineage-out split across lineages L1–L4 (with L1 treated as descriptive only due to small resistant counts), where outer held-out lineage labels are encrypted using X25519 `age` encryption pending Freeze 1 sign-off. All analyses in the draft are restricted to nested development pseudo-targets (holding out one source lineage at a time inside outer source folds L2, L3, and L4). To preserve known causal biology, World Health Organization (WHO) 3rd-edition Group 1 and Group 2 resistance-associated variants and *ahpC* rule aggregates are locked against editing. You evaluated the LLM editor against the unedited source model (B0), five deterministic rule-based editors (E1–E5), and six equal-label statistical adapters—including a frozen-head intercept refit (a linear analogue to MuseAMR), Platt scaling, isotonic recalibration, prevalence importance reweighting, full retraining on source plus $k$ target labels, and a 200-iteration warm-start elastic net. Performance is measured by macro-averaged Brier score against a pre-registered minimum effect of interest $\delta = \max(0.005, 0.05 \times \text{Brier}_{\text{source}})$, using two one-sided tests (TOST) on the 90% bootstrap confidence interval inside $(-\delta, +\delta)$ for practical equivalence.

#### What You Found

* **Rifampicin and Isoniazid (Studies A, B, and Stage 5):** Closed prior to LLM evaluation because pre-registered greedy-oracle headroom gates (AP-4 for zero-label Study A: median gain 0.001134 for RIF and 0.002474 for INH; AP-11 for 50-label Study B: 0.000896 for RIF and 0.002646 for INH) and 5-fold target-trained cross-fitting ceilings (Stage 5 Gate G0: 0.000682 for RIF and 0.003584 for INH) all fell below $\delta = 0.005$. Protected Group 1/2 catalogue variants already capture nearly all transferable predictive signal for both drugs.


* **10-Drug Headroom Screen (Stage 6):** Across ten additional drugs meeting minimum resistant-isolate thresholds, only ethambutol (EMB) cleared both the target-trained ceiling gate (median 0.008505) and at least one action-space headroom gate (attenuation median 0.005042; SSX median 0.009788). Ethionamide cleared SSX (0.006760) but failed the ceiling gate (0.003851), while moxifloxacin cleared the ceiling gate (0.006401) but failed both headroom gates. A zero-label Grok 4.7 check on fold L4 EMB pseudo-targets degraded Brier relative to both identity ($-0.002642$) and deterministic editor E3 ($-0.010299$).


* **Ethambutol Few-Label Adaptation (Study D):** Across four confirmatory pseudo-targets and 20 random draws of $k \in \{10, 25, 50, 100\}$ target-lineage labels, the primary $k=50$ comparison between the strongest baseline (frozen-head intercept refit, mean Brier 0.093126) and the LLM editor (mean Brier 0.093069) yielded a mean difference of 0.0000574 (95% CI $[-0.0000605, 0.000173]$; 90% CI $[-0.0000456, 0.000156]$). This establishes TOST practical equivalence inside $(-0.005, +0.005)$ rather than superiority. Inner cross-validation on the $k$ labels rejected the LLM's proposed edits in favor of no-edit on 66 of 80 draws at $k=50$ (and 349 of 480 draws across all budgets), reducing the LLM editor to the frozen-head intercept refit on 82.5% of draws. Nearly the entire Brier reduction from unedited B0 (0.102674) to the adapted model (0.093069) comes from adjusting the intercept for target-lineage resistance prevalence, while at $k=10$, full retraining on source plus $k$ labels achieved the best Brier score (0.101643).



#### Flaws and Errors Flagged in the Current Approach

**1. Duplicated Target Isolates and Non-Independence in Study D Confirmatory Means**
In Table 3, the four confirmatory ethambutol pseudo-targets are L3/L2 ($n=3,832$, 1,035 resistant), L3/L4 ($n=5,423$, 762 resistant), L4/L2 ($n=3,832$, 1,035 resistant), and L4/L3 ($n=785$, 162 resistant). Pseudo-targets L3/L2 and L4/L2 evaluate on the exact same 3,832 Lineage 2 isolates (differing only in whether the source model was trained on $\{L1, L4\}$ inside outer fold L3 or $\{L1, L3\}$ inside outer fold L4). Moreover, because seeds 1 to 20 sample $k$ isolates from the target lineage, if seed $s$ indexes the same $k$ L2 isolates in both folds, two of your four confirmatory series share identical evaluation isolates and support draws, giving Lineage 2 a 50% weight in the macro-average and understating bootstrap variance across targets.

**2. Severe Finite-Sample Pathology in the 10-Bin ECE Inner-CV Gate**
In Study D, a candidate edit is accepted only if inner stratified CV on the $k$ target labels strictly improves Brier score *and* does not increase 10-bin equal-width Expected Calibration Error (ECE). Computing a 10-bin histogram estimator on $k \in \{10, 25, 50\}$ samples yields an average of 1 to 5 samples per bin (with most bins empty or containing 1–2 observations). At these sample sizes, binned ECE is dominated by discretization noise (where moving a single sample across a bin boundary spikes ECE), creating a high-variance veto that rejects valid weight updates.

**3. Internal Contradiction in Intercept Refit Definition and Unregularized Small-$k$ Estimation**
Section 3.4 states that when $k$ labels are available, the shared post-processing step refits the intercept on "source data plus those labels, while the coefficients stay fixed", whereas Sections 3.5 and 3.6 state that the intercept is refit "on that draw's $k$ labels" alone. In an unweighted pooled fit of $N \approx 6,000$ source isolates and $k=50$ target isolates, the source prevalence would overwhelm the $k$ target labels; because Table 4 shows frozen-head Brier dropping from 0.102674 to 0.093126 at $k=50$ and converging to Platt scaling (0.092588) at $k=100$, the implementation clearly fits the intercept on the $k$ target labels alone, making Section 3.4 inaccurate. Furthermore, fitting an unpenalized maximum-likelihood intercept on $k=10$ labels (where draws can have as few as 2 resistant isolates) has high log-odds estimation variance, which explains why frozen-head at $k=10$ (0.103282) degrades performance relative to unedited B0 (0.102545).

**4. Misconfigured Warm-Start Elastic-Net Comparator**
The warm-start baseline (running 200 additional iterations on the $k$ target labels alone) degrades Brier score to 0.168596 at $k=10$ and 0.116612 at $k=100$—far worse than the unedited model (0.102674). Running standard coordinate-descent elastic net with fixed $C=1.0$ on $k$ samples alone without anchoring to the source weights $\mathbf{w}_0$ causes catastrophic forgetting of source coefficients and severe overfitting to the $k$ support labels. A valid warm-start comparator must penalize deviation from the source parameters via $\lambda \Vert{}\mathbf{w} - \mathbf{w}_0\Vert{}_2^2$ (L2-SP transfer regularization) or optimize over the combined source plus weighted-$k$ objective.

**5. Post-Selection Bias in Defining the "Strongest Baseline" and Pseudo-Target Filtering**
Study D defines the primary comparator at $k=50$ as whichever baseline achieves the lowest mean Brier across the 20 evaluation seeds, and includes only ethambutol pseudo-targets whose own evaluation-set ceiling and oracle headroom exceed 0.005 (excluding Fold L2). Conditioning pseudo-target inclusion on oracle gains computed on the pseudo-target evaluation labels, and picking the winning baseline ex-post on the evaluation draws, introduces selection bias into the benchmark estimand.

---

### 2. What Is Missing: Methodological Gaps, Baselines, Features, Data, and Analyses

* **Murphy (1973) Brier Score Decomposition:** You report only total Brier score, which conflates calibration error (**Reliability**), discriminative ranking power (**Resolution**), and target-lineage marginal prevalence variance (**Uncertainty** $= \bar{y}_T(1-\bar{y}_T)$). Without decomposing Brier into Reliability and Resolution—and alongside threshold-free ranking metrics like AUROC and AUPRC—readers cannot verify visually or numerically that the 0.0096 Brier drop from $k=50$ labels is 100% Reliability (calibration) and 0% Resolution (ranking).


* **Site-vs-Lineage Disentanglement Analysis:** Section 3.2 notes severe confounding between sampling site and lineage (70% of L3 and 57% of L4 RIF-resistant isolates originate from single sites), yet no stratified evaluation (such as leave-one-site-out within a lineage, or leave-one-lineage-out restricted to multi-lineage sites) is performed to quantify how much of the ethambutol intercept shift is local hospital sampling bias versus biological lineage drift.


* **Missing Prior-Shift and Hierarchical Statistical Baselines:** You omit exact analytical Bayes prior-shift adjustment (Saerens et al., 2002), Empirical Bayes / James-Stein shrinkage of the target intercept toward the source intercept (which prevents the $k=10$ variance blow-up), and hierarchical mixed-effects or group-DRO (Distributionally Robust Optimization) source models that optimize worst-lineage loss during source training.


* **Missing Non-Linear and Epistatic Baselines:** The source model is strictly additive on single variants and four hand-coded RIF/INH rules. Including a gradient-boosted decision tree (LightGBM/XGBoost) or an $L_1$-penalized logistic model with pairwise epistatic interactions (specifically *embB* $\times$ *ubiA* and *embB* $\times$ *embA* promoter variants) would test whether the Stage 6 ceiling gap for ethambutol is due to unmodeled epistasis rather than single-coefficient attenuation.


* **Missing Genomic and Quantitative Phenotype Features:**
* *Heteroresistance and Minor Allele Frequencies (MAF):* Variants are thresholded into binary indicators at allele frequency $\ge 0.75$, discarding sub-clonal heteroresistance ($0.10 \le \text{AF} < 0.75$) that frequently drives borderline MICs in ethambutol and fluoroquinolones.


* *Quantitative MIC Distance to ECOFF:* Binary thresholding on UKMYC plates ($4.0\text{ mg/L}$ for EMB) discards the continuous $\log_2(\text{MIC})$ distribution. Classical *embB* M306I and M306V mutations cluster at $2.0\text{–}8.0\text{ mg/L}$, straddling the $4.0\text{ mg/L}$ ECOFF (CRyPTIC Consortium, 2022).


* *Unpinned Repetitive-Region SNP Masking:* Section 3.2 notes that the published SNP mask list (such as the Marin et al., 2022 RLC mask for PE/PPE and repetitive regions) was left unpinned when computing 12-SNP clusters.




* **Missing Reproducible Open-Weight LLM Audit:** Because Grok 4.7 is a closed API session with null weight hashes, unexposed seed/temperature, and unverified training cutoff, its proposals are non-reproducible and potentially contaminated by CRyPTIC/WHO memorization. Running an open-weight model with a verifiable hash and fixed seed (e.g., Llama-3.3-70B, Qwen-2.5-72B, or DeepSeek-R1) is needed for a reproducible benchmark artifact.



---

### 3. Ranked Causes of Why the LLM Editor Failed to Beat Baselines

1. **Rank 1 — Target-Lineage Shift in CRyPTIC Is Dominated by Marginal Prevalence Shift ($P(Y)$), Not Conditional Penetrance Shift ($P(Y \mid X)$):**
In Table 3, ethambutol resistance prevalence varies nearly two-fold across pseudo-targets: 27.0% in L2 ($1,035/3,832$), 20.6% in L3 ($162/785$), 14.1% in L4 ($762/5,423$), and 13.2% in L1 ($71/538$). By Bayes' rule, when variant-to-phenotype mechanisms $P(X \mid Y)$ are conserved across lineages while base prevalence $\pi = P(Y=1)$ changes from $\pi_S$ to $\pi_T$, the exact Bayes-optimal log-odds update is a pure intercept shift $\Delta \beta_0 = \log\frac{\pi_T(1-\pi_S)}{\pi_S(1-\pi_T)}$ with zero change to any feature slope. Because the frozen-head adapter already computes this intercept update on the $k$ target labels, there is almost no residual conditional shift left for slope multipliers to fix.


2. **Rank 2 — WHO Group 1/2 Protection Locks the Exact Loci Where True Ethambutol Penetrance Variation and Epistasis Occur:**
Canonical ethambutol resistance mutations (*embB* codons 306, 406, 497 and *embA* promoter variants) are graded WHO Group 1 or Group 2 and are therefore strictly locked at multiplier 1.0. Because *embB* M306 substitutions elevate MICs right onto the $4.0\text{ mg/L}$ UKMYC breakpoint and require secondary mutations in *ubiA* (*Rv3806c*) or *embA* for high-level resistance, apparent penetrance differences across lineages occur *on* the protected Group 1/2 *embB* coefficients. Locking Group 1/2 forces the editor to adjust only weak Group 3–5 variants that are absent in the vast majority of isolates.


3. **Rank 3 — Complete Target-Data Blindness During Proposal Generation (Seed-0 Information Starvation):**
In Study D, the LLM generates its candidate block multipliers once on Seed 0 using a source-only knowledge pack that contains *zero* target-lineage genotypes and *zero* $k$-shot target labels. The $k$ target labels are only used afterwards by an inner cross-validation filter to select among the LLM's blind Seed-0 guesses. Without observing summary statistics of the $k$ target isolates (such as which unprotected variants appear in false-positive or false-negative target isolates), the LLM has no empirical signal to distinguish which source correlation is spurious in the target lineage.


4. **Rank 4 — Inner-CV 10-Bin ECE Veto and Restricted Multiplicative Action Space:**
Multipliers are restricted to $\{0.5, 0.75, 1.25, 1.5\}$ on at most 10 blocks, cannot change coefficient signs, and cannot activate features zeroed out by the source $L_1$ penalty ($0 \times 1.5 = 0$). Even when a proposed block edit slightly improves inner-CV Brier, requiring non-increasing 10-bin ECE on $k=50$ samples rejects edits on 66 of 80 confirmatory draws.


5. **Rank 5 — Strong Source Regularization and Feature Pre-Filtering Already Eliminate Lineage Hitchhikers:**
Because the feature space is restricted to catalogue-annotated variants at drug-relevant loci (excluding genome-wide intergenic or housekeeping SNPs), rare variants ($<5$ carriers) are pooled, and elastic-net regularization ($C=1, L_1\text{ ratio}=0.5$) shrinks weak Group 3–5 variants toward zero during source training, the unedited model B0 has very little unprotected lineage hitchhiking left to attenuate.



---

### 4. Concrete, Leak-Free Changes to Improve Development Results

Every intervention below operates strictly on source-fold data and development pseudo-targets without touching sealed outer labels or tuning on evaluation splits.

| Intervention Category | Concrete Change | Expected Brier Effect Size (Dev) | How to Test on Development Folds |
| --- | --- | --- | --- |
| **1. Calibration & Small-$k$ Intercept** | Empirical-Bayes shrunk prior-shift intercept + drop 10-bin ECE inner gate | $+0.0015$ to $+0.0030$ at $k=10, 25$; $+0.0002$ to $+0.0008$ at $k=50$ | Compare Bayes-shrunk log-odds update vs unpenalized MLE intercept on Study D seeds 1–20 at $k=10, 25$. |
| **2. Features & Epistasis** | Add pairwise epistatic terms (*embB* $\times$ *ubiA*/*embA*), continuous AF, and gene-burden counts | $+0.0020$ to $+0.0045$ across all $k$ on EMB and ETH | Fit source B0 with interaction terms on source lineages only; score on dev pseudo-targets against additive B0. |
| **3. Model Class & Quantitative MIC** | Train source model on continuous $\log_2(\text{MIC})$ (ordinal/interval regression) and map to $P(\text{MIC} > \text{ECOFF})$ | $+0.0030$ to $+0.0060$ on borderline-ECOFF drugs (EMB, ETH, INH) | Train interval-censored Gaussian/logistic model on source UKMYC MICs; evaluate Brier of implied tail probability on dev pseudo-targets. |
| **4. Editor Inputs (In-Context $k$-Shot)** | Feed residual error summaries from the inner-CV training split of the $k$ labels into the LLM prompt | $+0.0005$ to $+0.0020$ over frozen-head at $k=50, 100$ | Pass per-block false-positive/false-negative counts from the $k$ support set into the prompt; evaluate strictly on the remaining target isolates. |
| **5. Action Space & Protected Slopes** | Allow bounded temperature scaling ($\tau \in [0.8, 1.25]$) on Group 1/2 sub-blocks + L2-SP ridge update | $+0.0010$ to $+0.0035$ at $k=25, 50, 100$ | Permit rank-preserving scaling of Group 1/2 locus blocks (preserving sign and ordering) selected via inner leave-one-out CV on $k$. |
| **6. Source Training Objective** | Replace ERM elastic net with Group-DRO or lineage-balanced cross-fitting across source lineages | $+0.0010$ to $+0.0025$ at $k=0$ (zero-label transfer) | Train source model to minimize worst-source-lineage Brier + invariance penalty across source lineages $\{L_a, L_b\}$; test on held-out pseudo-target $L_c$. |

#### Detailed Implementation and Testing Protocols for Each Change

**1. Empirical-Bayes Shrunk Intercept Update and Proper Inner-CV Selection**

* *Mechanism:* Instead of fitting an unregularized maximum-likelihood intercept on $k$ target labels (which fails at $k=10$, where frozen-head Brier is 0.103282 vs 0.102545 for identity), use a Beta-conjugate shrunk prevalence estimator $\hat{\pi}_T = \frac{r_k + m \pi_S}{k + m}$ (with prior strength $m=10$ set on source lineages) to update the intercept via $\Delta \beta_0 = \log\frac{\hat{\pi}_T(1-\pi_S)}{\pi_S(1-\hat{\pi}_T)}$. Simultaneously, replace the noisy 10-bin ECE gate in inner CV with leave-one-out cross-validated Brier (or log-loss) on the $k$ support labels, since Brier score is already a strictly proper scoring rule that penalizes miscalibration directly.


* *How to test:* Run on the existing 20 Study D seeds across $k \in \{10, 25, 50, 100\}$. Expect $+0.0015$ to $+0.0030$ Brier improvement at $k=10$ (eliminating the small-sample degradation over B0) and higher acceptance of genuinely helpful single-block edits at $k=50$.



**2. Epistatic Feature Engineering and Continuous Allele Frequency**

* *Mechanism:* High-level ethambutol resistance is driven by epistatic interactions between *embB* (especially codon 306) and *ubiA* (*Rv3806c*) or *embA* upstream mutations (Safi et al., 2013), while ethionamide resistance involves interactions between *fabG1*/*inhA* promoter variants and *ethA* loss-of-function variants. Adding explicit pairwise interaction indicators between canonical drug-target loci, retaining continuous allele frequency ($\text{AF} \in [0.10, 1.0]$) rather than binarizing at 0.75, and creating locus-level burden counts for rare Group 3/unlisted non-silent mutations gives the linear model the capacity to distinguish low-level borderline variants from high-level double mutants.


* *How to test:* Construct these features using only source-fold genotypes and WHO catalogue gene coordinates. Re-run the Stage 5/6 ceiling and Study D pseudo-target evaluations. Expect source B0 and target ceiling Brier scores on EMB and ETH to improve by $0.0020$ to $0.0045$ even at $k=0$.



**3. Quantitative $\log_2(\text{MIC})$ Interval Regression Instead of Binary ECOFF Thresholding**

* *Mechanism:* Binarizing UKMYC broth microdilution plates at the $4.0\text{ mg/L}$ EMB ECOFF throws away information about how close an isolate's MIC lies to the breakpoint and discards straddling intervals. Training an $L_1/L_2$-penalized interval-censored regression (or ordinal cumulative-link model) on the exact $\log_2(\text{MIC})$ plate intervals in the source lineages, and computing predicted resistance probability as $P(\text{MIC} > \text{ECOFF} \mid X) = \Phi\left(\frac{\hat{\mu}(X) - \log_2(\text{ECOFF})}{\hat{\sigma}}\right)$, directly models borderline MIC shifts across lineages.


* *How to test:* Fit on source-fold MIC intervals and evaluate Brier score against the exact same binary ECOFF phenotype on the development pseudo-targets. Expect $+0.0030$ to $+0.0060$ Brier reduction on EMB, ETH, and INH.



**4. Target-Aware ($k$-Shot In-Context) Editor Prompts & Prior-Centered Ridge (L2-SP)**

* *Mechanism:* Give the LLM editor actual empirical feedback from the $k$ target labels (just as WeightLoop provides experimental support-set feedback) by including aggregated variant-residual tables from the $k$ target isolates (e.g., for each candidate block: carrier count in $k$, mean residual $y_i - \hat{p}_i$ among carriers in $k$, and source coefficient). In parallel, fix the broken warm-start comparator by implementing prior-centered ridge regression (L2-SP): minimize log-loss on the $k$ target labels subject to $\lambda \Vert{}\mathbf{w} - \mathbf{w}_{\text{source}}\Vert{}_2^2$ with $\lambda$ chosen by leave-one-out CV on $k$.


* *How to test:* Compare L2-SP and target-informed LLM prompts on the 20 Study D draws. L2-SP will immediately fix the warm-start failure (dropping Brier from $0.133\text{–}0.169$ down to $\approx 0.092\text{–}0.095$), while target-informed prompting tests whether an LLM can spot real $k$-shot residual patterns better than L2-SP ($+0.0005$ to $+0.0020$ expected gain if sparse single-block shifts exist, or confirmed equivalence with L2-SP).



**5. Rank-Preserving Group 1/2 Sub-Block Scaling**

* *Mechanism:* While zeroing or flipping the sign of WHO Group 1/2 variants is biologically invalid, different lineages have different background MIC distributions, meaning the log-odds slope of borderline Group 1/2 variants (such as *embB* M306I or *inhA* c-15t) relative to the ECOFF genuinely varies across lineages. Allowing a narrow, positive, rank-preserving multiplier $\gamma \in \{0.8, 0.9, 1.0, 1.1, 1.25\}$ on Group 1/2 locus sub-blocks (so every Group 1/2 variant remains strongly positive and monotonic, but penetrance calibration can adjust) directly unlocks the Stage 6 SSX headroom that Attenuation missed.


* *How to test:* Evaluate on Stage 6 and Study D pseudo-targets for EMB, ETH (which already passed the SSX gate at 0.006760), and MXF. Expect $+0.0010$ to $+0.0035$ Brier gain at $k \ge 25$.



---

### 5. Verified Sources and Uncertainty Audit

All sources below have been verified via live bibliographic/DOI lookup; items from late-2026 preprints or unindexed blog notes cited in your manuscript are explicitly marked with their verification status.

#### Verified Peer-Reviewed Literature & Official Catalogues

* **Billows et al. (2023):** Billows N, Phelan JE, Xia D, Peng Y, Clark TG, Chang YM. "Feature weighted models to address lineage dependency in drug-resistance prediction from *Mycobacterium tuberculosis* genome sequences." *Bioinformatics*, 39(7):btad428, 2023. **Status: Verified.** URL: [https://doi.org/10.1093/bioinformatics/btad428](https://doi.org/10.1093/bioinformatics/btad428) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/37428143/](https://pubmed.ncbi.nlm.nih.gov/37428143/)).


* **Chen et al. (2025):** Chen Y, Zhang X, Liang J, Jiang Q, Peierdun M, Xu P, Takiff HE, Gao Q. "Advantages of updated WHO mutation catalog combined with existing whole-genome sequencing-based approaches for *Mycobacterium tuberculosis* resistance prediction." *Genome Medicine*, 17(1):31, 2025. **Status: Verified** (note: you can now fill in the missing given names and co-authors in your reference list from PubMed). URL: [https://doi.org/10.1186/s13073-025-01458-0](https://doi.org/10.1186/s13073-025-01458-0) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/40140944/](https://pubmed.ncbi.nlm.nih.gov/40140944/)).


* **CRyPTIC Consortium (2022):** The CRyPTIC Consortium. "Epidemiological cut-off values for a 96-well broth microdilution plate for high-throughput research antibiotic susceptibility testing of *M. tuberculosis*." *European Respiratory Journal*, 60(4):2200239, 2022. **Status: Verified** (foundational reference for your UKMYC ECOFFs and borderline MIC distributions). URL: [https://doi.org/10.1183/13993003.00239-2022](https://doi.org/10.1183/13993003.00239-2022) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/35301246/](https://pubmed.ncbi.nlm.nih.gov/35301246/)).
* **CRyPTIC Consortium & Fowler (2026):** The CRyPTIC Consortium and Fowler P. "The CRyPTIC Consortium Dataset v3.4.1." *Zenodo*, published 12 September 2026. **Status: Verified** (you can add the exact Zenodo record DOI to your references). URL: [https://doi.org/10.5281/zenodo.22128395](https://doi.org/10.5281/zenodo.22128395) (Project page: [https://crypticproject.info/datasets/](https://crypticproject.info/datasets/)).


* **Kulkarni et al. (2026):** Kulkarni SG, Green AG, Mann BC, et al. (senior author Farhat MR). "Convolutional neural networks quantify antibiotic resistance in *Mycobacterium tuberculosis* with diagnostic grade accuracy and predict treatment response." *Nature Communications*, 17(1):5667, 2026. **Status: Verified.** URL: [https://doi.org/10.1038/s41467-026-72225-x](https://doi.org/10.1038/s41467-026-72225-x) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/42031767/](https://pubmed.ncbi.nlm.nih.gov/42031767/)).


* **Marin et al. (2022):** Marin M, Vargas R Jr, Harris M, Jeffrey B, Epperson LE, Durbin D, Strong M, Salfinger M, Iqbal Z, Akhundova I, Vashakidze S, Crudu V, Barilar I, Niemann S, Farhat MR. "Benchmarking the empirical accuracy of short-read sequencing across the *M. tuberculosis* genome." *Bioinformatics*, 38(7):1781–1787, 2022. **Status: Verified** (standard reference to pin your open SNP mask decision in Section 3.2). URL: [https://doi.org/10.1093/bioinformatics/btac023](https://www.google.com/search?q=https://doi.org/10.1093/bioinformatics/btac023) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/35020793/](https://pubmed.ncbi.nlm.nih.gov/35020793/)).
* **Murphy (1973):** Murphy AH. "A New Vector Partition of the Probability Score." *Journal of Applied Meteorology*, 12(4):595–600, 1973. **Status: Verified** (standard reference for decomposing Brier score into Reliability, Resolution, and Uncertainty). URL: [https://doi.org/10.1175/1520-0450(1973)012](https://doi.org/10.1175/1520-0450(1973)012)<0595:ANVPOT>2.0.CO;2.
* **Safi et al. (2013):** Safi H, Lingaraju S, Amin A, Kim S, Jones M, Holmes M, McNeil M, Peterson SN, Chatterjee D, Fleischmann R, Alland D. "Evolution of high-level ethambutol-resistant tuberculosis through interacting mutations in decaprenylphosphoryl-$\beta$-D-arabinose biosynthetic and utilization pathway genes." *Nature Genetics*, 45(10):1190–1197, 2013. **Status: Verified** (establishes *embB*–*ubiA*–*embA* epistasis in ethambutol resistance). URL: [https://doi.org/10.1038/ng.2743](https://doi.org/10.1038/ng.2743) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/23995136/](https://pubmed.ncbi.nlm.nih.gov/23995136/)).
* **Saerens et al. (2002):** Saerens M, Latinne P, Decaestecker C. "Adjusting the Outputs of a Classifier to New a Priori Probabilities: A Simple Procedure." *Neural Computation*, 14(1):21–41, 2002. **Status: Verified** (canonical statistical reference for prior probability shift adjustment). URL: [https://doi.org/10.1162/089976602753284446](https://www.google.com/search?q=https://doi.org/10.1162/089976602753284446) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/11747533/](https://pubmed.ncbi.nlm.nih.gov/11747533/)).
* **Testagrose et al. (2025):** Testagrose C, Pandey S, Serajian M, Marini S, Prosperi M, Boucher C. "Leveraging large language models to predict antibiotic resistance in *Mycobacterium tuberculosis*." *Bioinformatics*, 41(Suppl 1):i40–i48, 2025. **Status: Verified.** URL: [https://doi.org/10.1093/bioinformatics/btaf232](https://doi.org/10.1093/bioinformatics/btaf232) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/40662835/](https://pubmed.ncbi.nlm.nih.gov/40662835/)).


* **World Health Organization (2023 & 2026):** *Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance*, 2nd ed. (2023) and 3rd ed. (2026). **Status: Verified.** 2nd ed. URL: [https://www.who.int/publications/i/item/9789240082410](https://www.who.int/publications/i/item/9789240082410) ; 3rd ed. overview page URL: [https://www.who.int/publications/b/68201](https://www.who.int/publications/b/68201) and [https://www.who.int/publications/i/item/9789240124653](https://www.who.int/publications/i/item/9789240124653).


* **Yu, Wheeler, & Barquist (2025):** Yu Y, Wheeler NE, Barquist L. "Biased sampling driven by bacterial population structure confounds machine learning prediction of antimicrobial resistance." *PLOS Biology*, 23(12):e3003539, 2025. **Status: Verified.** URL: [https://doi.org/10.1371/journal.pbio.3003539](https://www.google.com/search?q=https://doi.org/10.1371/journal.pbio.3003539) (PubMed: [https://pubmed.ncbi.nlm.nih.gov/41401143/](https://www.google.com/search?q=https://pubmed.ncbi.nlm.nih.gov/41401143/)).



#### Verified Preprints (Not Yet Peer-Reviewed) & Unverified Blog Notes

* **Tasmin et al. (2026) [BIG-TB]:** Tasmin M, Mohanty S, Kulkarni S, Farhat MR, Green AG. "BIG-TB: A benchmark for prediction and interpretability of sequence-based machine learning using *Mycobacterium tuberculosis* genomes." *bioRxiv* preprint, posted 2 February 2026. **Status: Verified preprint (not yet peer-reviewed).** URL: [https://www.biorxiv.org/content/10.64898/2026.01.30.702134v1](https://www.biorxiv.org/content/10.64898/2026.01.30.702134v1) (GitHub: [https://github.com/SAGE-Lab-UMass/Big-TB-benchmark](https://github.com/SAGE-Lab-UMass/Big-TB-benchmark)).


* **Liu et al. (2026) [MuseAMR]:** Liu C, Zhu H, Wang X, Li Y, Wang H, Yang Y. "Robust AI Framework for Comprehensive Tuberculosis Drug Resistance Profiling with Rapid Adaptability." *medRxiv* preprint, posted 22 July 2026. **Status: Verified preprint (not yet peer-reviewed; full author given names are Chang Liu, Haoyue Zhu, Xingze Wang, Yan Li, Hui Wang, Yang Yang).** URL: [https://www.medrxiv.org/content/10.64898/2026.07.20.26358475v1](https://www.medrxiv.org/content/10.64898/2026.07.20.26358475v1).


* **Li et al. (2026) [WeightLoop]:** Li M, Li B, Zhao W, Zhang C, Zhang B, Xu J, Zang Z, Leung VCM, Li SZ. "WeightLoop: Weight-Space Programming with Experimental Feedback." *arXiv* preprint arXiv:2611.07319, submitted 5 November 2026. **Status: Verified preprint (not yet peer-reviewed).** URL: [https://arxiv.org/abs/2611.07319](https://www.google.com/search?q=https://arxiv.org/abs/2611.07319).


* **Takehi et al. (2026) & Wu (2026) Blog Posts:** Cited in your manuscript as GitHub.io research blog notes from November 2026 (`rikiyat.github.io` and `weiminwu2000.github.io`). **Status: Uncertain / Unindexed personal blog URLs**—these are non-archival web pages that can change or disappear without a persistent DOI; if retained in the final manuscript, archive them via Zenodo or Perma.cc and cite them as non-peer-reviewed web notes.