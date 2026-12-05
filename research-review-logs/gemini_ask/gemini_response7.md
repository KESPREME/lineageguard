**Q1. Diagnosis of the G1 Failure and Required Diagnostic Table**

Your diagnosis is right about the primary biological reservoir of false positives—the three L2 clade-marker alleles (S266R, A381P, P334A) account for 357 of the 558 rule-negative S *ethA* missense carriers in L2 (64.0%)—but your mechanistic explanation of how the model produced 366 false rescues and 92 true rescues in L2 is incomplete:

* **Tie-splitting mathematics prove that clade markers alone did not supply all 366 L2 false rescues:** In L2, Stage 2 selected rung B2 (position-weighted truncating LoF + naive rare missense count) and reported a massive tie fraction of 0.573. Under B2, every rule-negative isolate carrying exactly one uncatalogued *ethA* missense mutation and zero LoF or *inhA*/*fabG1* mutations receives the exact same discrete score. If the source threshold $\tau$ fell strictly below that single-missense score, all 558 L2 S missense carriers (plus all LoF and *inhA*/*fabG1* carriers) would have been rescued without tie-splitting, exceeding the 366 observed false rescues. Therefore, $\tau$ landed directly on the single-missense score tier, and the seeded random tie-breaker flagged only a fraction $p_{\text{tie}} < 1$ of single-missense carriers. Consequently, strictly fewer than 357 clade-marker S isolates were actually rescued, and the remaining false rescues came from the 201 non-marker L2 S missense carriers plus S isolates carrying Stage 2 truncating LoFs or uncatalogued *inhA*/*fabG1* non-synonymous variants.


* **Non-*ethA*-missense features fired heavily in L2:** Study G rescued 92 R isolates in L2, whereas only 77 rule-negative R isolates in L2 carry an uncatalogued *ethA* missense variant. Even if 100% of those 77 R carriers had been rescued (impossible if single-missense carriers were randomly tie-broken), at least $92 - 77 = 15$ rescued R isolates—and realistically 30 to 45 rescued R isolates once tie-splitting on single-missense carriers is accounted for (illustrative calculation from document counts)—must have been rescued via Stage 2 position-weighted *ethA* truncating LoFs (missed by Stage 1's expert LoF rule) or uncatalogued *inhA*/*fabG1* non-synonymous counts. Those exact terms also fire on rule-negative S isolates.


* **Outer-model score calibration shift from refitting on L3+L4:** In the source pool for L2 (pooled L3+L4), the rule-negative S *ethA* missense carrier rate is $(35 + 301) / (733 + 4,681) = 336 / 5,414 = 0.0621$. Because the source S carrier rate (0.0621) is four times the nominal spend ($s = 0.015$), the $1 - 0.015 = 0.985$ quantile $\tau$ on L3+L4 rule-negative S sits inside the discrete score mass of single-hit carriers. When transported to L2, any shift in multi-hit *ethA* missense carriage, non-Stage-1 truncating LoFs, or uncatalogued *inhA*/*fabG1* variants pushes more isolates strictly above $\tau$ (where 100% are rescued) while the 2.9-fold jump in single-missense carriage inflates the tied mass at $\tau$.


* **Denominator mismatch in your 7-fold spend comparison:** Your threshold $\tau$ spends $s = 0.015$ of **rule-negative** S isolates, whereas $\Delta\text{spec} = -0.105$ ($-366 / 3,481$) is divided by **all** L2 S isolates. On the actual Stage 2 denominator of L2 rule-negative S isolates ($3,110$), the realised false-positive rate was $366 / 3,110 = 0.1177$, which is **7.85 times** the nominal 0.015 source spend.



**Exact Per-Isolate Table to Request from the Coding Agent [Post-hoc diagnostic audit on CRyPTIC; zero refitting or tuning]:**
Instruct the coding agent to export one flat table of all 8,794 rule-negative isolates in L2–L4 (3,256 in L2, 755 in L3, 4,783 in L4) from the frozen Study G run with these exact columns:

1. `isolate_id`, `site_id`, `lineage`, `sublineage`, `y_true` (binary R/S).


2. `b1_trunc_lof_pos_wt` (Stage 2 truncating LoF score), `b2_ethA_missense_cnt` (uncatalogued *ethA* rare missense count), `inhA_fabG1_ns_cnt` (uncatalogued *inhA*/*fabG1* non-synonymous count), and `b3_blosum62_score` (for L3/L4).


3. `clade_marker_id` (`S266R`, `N345K`, `A381P`, `P334A`, or `NONE`) and `other_ethA_missense_cnt` ($b2 - \mathbb{I}(\text{clade marker})$).


4. `outer_score` (frozen outer-model linear predictor), `tau_fold` (source quantile threshold), `score_rel_tau` (`ABOVE`, `TIED`, `BELOW`), `tie_prob` (Bernoulli inclusion probability at $\tau$), `rng_u` (seeded uniform draw), and `rescued_call` (0/1).



Cross-tabulating `rescued_call` $\times$ `y_true` $\times$ `score_rel_tau` across five mutually exclusive feature strata—(i) LoF or *inhA*/*fabG1* $>0$, (ii) $\ge 2$ *ethA* missense, (iii) 1 *ethA* missense (clade marker only), (iv) 1 *ethA* missense (non-marker), and (v) all features zero—settles the exact attribution of all 366 S and 92 R rescues in L2 without fitting a single parameter.

---

**Q2. Attack on the Label-Free Specificity Cap (O2)**

**Validity:**
Algebraically, the bound is valid conditional on $\pi_{\text{rn,target}} \le \pi_{\max}$. Let $N_{\text{rn}}$ be target rule-negative isolates, $S_{\text{rn}} = (1 - \pi_{\text{rn,target}}) N_{\text{rn}}$ be target rule-negative S isolates, and $S_{\text{total}} \ge S_{\text{rn}}$ be total target S isolates. If total rescues (flags) are capped at $K \le \lfloor s(1 - \pi_{\max})N_{\text{rn}} \rfloor$, then since false rescues satisfy $FP_{\text{rn}} \le K$ and $\pi_{\text{rn,target}} \le \pi_{\max}$ implies $S_{\text{rn}} \ge (1 - \pi_{\max})N_{\text{rn}}$, we have:


$$-\Delta\text{spec} = \frac{FP_{\text{rn}}}{S_{\text{total}}} \le \frac{FP_{\text{rn}}}{S_{\text{rn}}} \le \frac{K}{(1 - \pi_{\max})N_{\text{rn}}} \le s$$

**Where It Breaks:**

1. **Catastrophic $\pi_{\max}$ violation under MDR/XDR enrichment (breaks O1):** In CRyPTIC, $\pi_{\text{rn}}$ is $0.062$ (L1), $0.045$ (L2), $0.029$ (L3), and $0.021$ (L4), so $\pi_{\max} = 0.10$ holds easily. In your proposed external validation cohort (Section 5), overall ETH resistance is $588 / 1,116 = 52.7\%$ (driven by FIND XDR at $290/506 = 57.3\%$ and Seq&Treat at $231/378 = 61.1\%$), nearly 4-fold higher than CRyPTIC's $1,451 / 10,692 = 13.6\%$. Assuming Stage 1 sensitivity is $0.80$ ($118$ rule-negative R remaining out of $588$ R) and Stage 1 specificity is $0.93$ ($491$ rule-negative S remaining out of $528$ S) (illustrative calculation from document assumptions), the external rule-negative resistance prevalence is $\pi_{\text{rn}} = 118 / (118 + 491) = 0.194$ ($19.4\%$). A pre-fixed $\pi_{\max} = 0.10$ from CRyPTIC is violated by nearly 2-fold.


2. **Worst-case pessimism ($FP_{\text{rn}} = K$) destroys sensitivity when $S_{\text{total}} \le R_{\text{total}}$:** The bound assumes 100% of rescued isolates are false positives ($0\%$ precision). On CRyPTIC, where $S_{\text{total}} / R_{\text{total}} = 9,241 / 1,451 = 6.37$, capping $K = 117$ still permits up to $117 / 1,451 = 8.1\%$ sensitivity gain if precision were 100%. On the external cohort, where $S_{\text{total}} / R_{\text{total}} = 528 / 588 = 0.90$, capping $K$ at $s = 0.015$ with a valid $\pi_{\max} = 0.20$ allows only $K = \lfloor 0.015 \times 0.80 \times 609 \rfloor = 7$ flags across the entire study, capping maximum possible $\Delta\text{sens}$ at $7 / 588 = +0.0119$ even at 100% precision (illustrative calculation from document counts)!


3. **Random rationing under discrete ties:** Applying $K = 43$ to L2 under B2 simply selects 43 isolates at random from the tied score tier. Without continuous score separation above the tie block, a hard count cap degrades sensitivity proportionally to the tie-block dilution.


4. **Stage 1 definition or sequencing-depth drift:** If external sequencing has lower coverage over *ethA* or different variant-calling filters, true Catalogue Group 1/2 R isolates fall into the rule-negative pool, pushing $\pi_{\text{rn}}$ above $\pi_{\max}$. Conversely, if Stage 1 generates many false positives (catalogue-positive S), $N_{\text{rn}}$ shrinks relative to $S_{\text{total}}$, making $\Delta\text{spec}$ over-conservative.



**How to Fix $\pi_{\max}$ Honestly in Advance [Pre-registrable for external cohort only; Post-hoc on CRyPTIC]:**
Never hard-code CRyPTIC's $\pi_{\max} = 0.10$ for an external clinical trial cohort. Instead, pre-register a **label-free upper bound on $\pi_{\text{rn}}$ derived from the observed Stage 1 rule-positive fraction** $p_{\text{rule}+} = N_{\text{rule}+} / N_{\text{total}}$ in the unlabelled target cohort. Letting $\text{Sens}_1^{\min}$ be a conservative lower bound on Stage 1 sensitivity (e.g., $\text{Sens}_1^{\min} = 0.70$, grounded in the WHO 2023 Catalogue v2 report vs. CRyPTIC's $0.802$; WHO, 2023, *Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance, 2nd ed.*, World Health Organization, ISBN 978-92-4-008241-0, confident this exists), total resistance prevalence satisfies $\pi_{\text{total}} \le p_{\text{rule}+} / \text{Sens}_1^{\min}$, so rule-negative resistance prevalence satisfies:


$$\pi_{\max}(p_{\text{rule}+}) = \min\left(0.50,\; \frac{(1 - \text{Sens}_1^{\min})\, p_{\text{rule}+}}{\text{Sens}_1^{\min}(1 - p_{\text{rule}+})}\right)$$


This uses zero target phenotype labels and automatically adapts to MDR/XDR enrichment **[Pre-registrable]**.

**Sharper Label-Free Bounds, Literature Relation, and Novelty:**

* **Novelty verdict:** The inequality $FP \le K \implies FPR \le K / S_{\min}$ is an elementary identity ($FP \le TP + FP$), not a publishable theorem. Claiming it as a novel statistical method will invite immediate rejection.


* **Relation to Blanchard, Lee & Scott (2010) and SACSIM (2026):** Blanchard, Lee & Scott (2010, *Journal of Machine Learning Research* 11:2973–3009, "Semi-supervised novelty detection", confident this exists; no Crossref DOI assigned by JMLR for 2010 volumes) decompose the unlabelled target mixture $P_{\text{target}}(X) = (1 - \pi) P_S(X) + \pi P_R(X)$ to bound false positives, but require $P_{S,\text{target}} = P_{S,\text{source}}$. Your bound is the degenerate worst-case corner of Blanchard et al. when $P_{S,\text{target}}$ is arbitrary and all tail mass is attributed to $S$ ($\text{TPR} = 0$). Qiu, Zhao & Zheng (2026, *Biometrics*, DOI: `10.1093/biomtc/ujag138`, "Shift-adjusted Neyman-Pearson classifiers via single index modeling (SACSIM)", cited by you; confident the Crossref record exists per your verification, unsure of internal theorems without reading the full text) adjusts thresholds under covariate shift via single-index modeling, which still requires overlapping support of the index distribution—an assumption violated when L2 clade alleles have zero source support in L3+L4.


* **Can a sharper bound be obtained from the unlabelled target score distribution without target labels?** Not without bounding the target $S$ density ratio $dP_{S,\text{target}} / dP_{S,\text{source}}$. Without target labels and without a support-overlap guarantee, nature can place 100% of any excess unlabelled tail mass into $S$ (precisely what S266R did in L2). The right solution is to restore support overlap by removing clade markers first, rather than relying on a worst-case count cap.



---

**Q3. Attack on Clade-Marker Routing (O3)**

**Is "$\ge 50\%$ of a sublineage with $\ge 20$ isolates" Defensible or Circular?**

* **On CRyPTIC, it is circular and strictly [Post-hoc]:** You inspected the L1–L4 carrier counts, observed four high-frequency sublineage alleles at 97.2% (S266R in `lineage2.2.3`), 100% (N345K in `lineage1.2.2`), 76.1% (A381P in `lineage2.2.1`), and 79.6% (P334A in `lineage2.2.2`) in sublineages of sizes $\ge 45$, and chose cutoffs ($\ge 50\%$, $\ge 20$ isolates) that neatly bracketed all four.


* **Even worse, Coll sublineage labels are arbitrary cuts of a continuous tree:** A neutral founder allele that arose at the root of a monophyletic subclade constituting 35% of `lineage2.2.1` (say, 300 isolates) has 100% frequency inside its true clade but only 35% inside `lineage2.2.1`, escaping your 50% sublineage filter.



**Does Routing to "Indeterminate" Violate the "No Treating Unlisted Variants as Neutral" Rule?**

* **In reporting semantics, no; in the G1 primary endpoint algebra, it is a mathematical Catch-22:**
1. If "indeterminate" isolates are **retained in the G1 denominators** ($1,451\text{ R}$ and $9,241\text{ S}$) and not counted as rescued, then in the binary calculation of $\Delta\text{sens}$ and $\Delta\text{spec}$, routing an isolate to "indeterminate" is **100% algebraically identical** to calling it non-rescued (i.e., leaving its Stage 1 S call untouched).


2. If "indeterminate" isolates are **excluded from the G1 denominators**, you induce post-hoc selection bias (changing the cohort denominator and altering Stage 1 baseline sensitivity/specificity).


* **How to resolve this honestly [Pre-registrable for external cohort]:** Do not route the *isolate* out of the G1 denominator, and do not discard the isolate if it also carries a second, genuinely rare functional mutation (e.g., an isolate carrying both S266R and a frameshift in *ethA*). Instead, apply a **label-free phylogenetic variant mask** at the *feature* level: mask clade-founder polymorphisms from the Stage 2 burden score while still scoring the isolate on any remaining rare functional variants it carries, keep all isolates in the primary G1 denominators, and report `Uncatalogued Clade Polymorphism Only (Indeterminate / Unrescued)` as a separate line item in diagnostic coverage tables **[Pre-registrable for external cohort]**.



**Label-Free Alternatives (with Citations and Confidence):**

1. **Phylogenetic parsimony / homoplasy counting on a label-free core-SNP tree [Pre-registrable for external cohort]:**
Reconstruct a core-SNP phylogeny (excluding drug-resistance loci) and compute for each uncatalogued variant $v$ its minimum parsimony origin count $m(v)$ (number of independent mutational events on the tree) and carrier count $c(v)$. True resistance mutations under positive selection exhibit high convergence ($m(v) \ge 2$ with high $m(v)/c(v)$) or are singletons ($c(v) = m(v) = 1$), whereas neutral clade markers have a single ancestral origin ($m(v) = 1$) propagated by clonal expansion ($c(v) \ge 10$, dispersion ratio $m(v)/c(v) \le 0.10$).
* *Why your Section 3.7 proxy failed:* Counting how many Coll sublineages carry an allele measures identity-by-descent across deep ancestral splits (or alignment artefacts), not independent tree origins $m(v)$, and your "1 sublineage" bin ($652\text{ S} / 75\text{ R}$) was swamped by the 450 S and 32 R carriers of the four clade markers themselves!


* *Citations:*
* Farhat et al., 2013, *Nature Genetics* 45:1183–1189, DOI: `10.1038/ng.2747` (phyC phylogenetic convergence test; **confident this exists**, DOI in prompt).


* Manson et al., 2017, *Nature Genetics* 49:395–402, DOI: `10.1038/ng.3767` (homoplasy vs. clonal transmission of AMR mutations in *M. tuberculosis*; **confident this exists**).
* Coll et al., 2014, *Nature Communications* 5:4812, DOI: `10.1038/ncomms5812` (SNP barcode for *M. tuberculosis* lineages/sublineages; **confident this exists**).




2. **Tree-free local kinship neighborhood frequency [Pre-registrable for external cohort]:**
Using the $10,337$ genome-wide non-indel variants (or Euclidean distance in genome-wide PC1–20 space from Section 3.6), define each isolate's $k = 20$ nearest genomic neighbors $\mathcal{N}_{20}(i)$. Mask any variant carried by $\ge 50\%$ of $\mathcal{N}_{20}(i)$ whenever its global carrier count is $\ge 10$. This detects any monophyletic clonal expansion of size $\ge 10$ without relying on Coll sublineage boundaries.



---

**Q4. Exact FC4 Specification (Genome-Wide PCs / Kinship) and Gate Status**

**Why Study G's Fixed-Effects Logit Failed to Converge:**
In Study G, fitting `lineage + sublineage + site + plate` as standard maximum-likelihood fixed effects failed because $98.6\%$ of PC1–10 variance lies between sublineages, sites and plates are heavily nested within sublineages, and multiple plates/sites contain zero rule-negative R isolates (quasi-complete separation, especially in L3 with only 22 rule-negative R isolates total).

**Exact FC4 Model Specification [Post-hoc completion of pre-registered FC4 on CRyPTIC; Pre-registrable on external cohort]:**

* **Cohort:** All $9,281$ rule-negative isolates across L1–L4 ($487\text{ L1} + 3,256\text{ L2} + 755\text{ L3} + 4,783\text{ L4}$). Run both (a) unfiltered and (b) after masking the label-free clade-marker alleles.


* **Primary Model (Kinship LMM via `pyseer`):**
Fit a linear mixed model in `pyseer --lmm` (Lees, Galardini, Bentley, Weiser & Corander, 2018, *Bioinformatics* 34(24):4310–4312, DOI: `10.1093/bioinformatics/bty539`, **confident this exists**; following Earle et al., 2016, *Nature Microbiology* 1:16041, DOI: `10.1038/nmicrobiol.2016.41`, **confident this exists**; and Lippert et al., 2011, *Nature Methods* 8:833–835, DOI: `10.1038/nmeth.1681`, FaST-LMM, **confident this exists**):



$$y_i = \mu + \beta_{\text{burden}} X_i + \mathbf{z}_i^\top \boldsymbol{\gamma}_{\text{site}} + u_i + \epsilon_i, \quad \mathbf{u} \sim \mathcal{N}(\mathbf{0}, \sigma_g^2 \mathbf{K})$$



where $\mathbf{K}$ is the centered genetic relatedness matrix computed from the $10,337$ genome-wide non-indel variants at $0.5\text{--}99.5\%$ frequency (strictly excluding known AMR loci *ethA, ethR, inhA, fabG1, mshA, ndh, katG, rpoB, rpsL, embB, pncA, gyrA, gyrB, rrs, eis*).


* **Co-Primary Model (Firth Penalized Logistic Regression with PC1–20):**
To prevent non-convergence under separation, fit a Firth bias-reduced logistic regression (Firth, 1993, *Biometrika* 80(1):27–38, DOI: `10.1093/biomet/80.1.27`, **confident this exists**) adjusting for the top **20 genome-wide PCs** (which explain $81.7\%$ of variance in Section 3.6; Price et al., 2006, *Nature Genetics* 38:904–909, DOI: `10.1038/ng1847`, **confident this exists**) and site indicators ( collapsing sites with $<10$ rule-negative isolates into a pooled reference stratum, Drop `plate` or model it as a random intercept):



$$\text{logit}\, P(Y_i = 1) = \alpha + \beta_{\text{burden}} X_i + \sum_{k=1}^{20} \theta_k \text{PC}_{ik} + \delta_{\text{site}(i)}$$


* **Burden Coding ($X_i$):** Pre-specify two codings: (1) binary carrier status of any non-clade-marker uncatalogued *ethA* LoF or rare missense variant ($X_i \in \{0,1\}$), and (2) the continuous B3 (BLOSUM62 + position-weighted LoF) burden score.


* **Pass Criterion:** Both the `pyseer` LMM and the Firth PC1–20 logit must yield $\hat{\beta}_{\text{burden}} > 0$ with one-sided $p < 0.025$ (lower 95% CI of $\text{OR}_{\text{adj}} > 1.0$), and lineage-stratified slopes within L2, L3, and L4 must remain positive.


* **Gate Status:** **Mandatory Gate before O1.** If FC4 fails on $9,281$ CRyPTIC rule-negative isolates, the rescue signal is residual lineage confounding, and external validation must be aborted.



---

**Q5. External Confirmation (O1): Suitability, Threats, Label-Blind Checks, and Power**

**Specific Threats and Label-Blind Verification Protocols [Pre-registrable before opening external labels]:**

1. Cross-BioProject duplicate patients and clonal outbreaks (`PRJNA1087582`, `PRJNA1160005`, Eldholm 2015, and CRyPTIC):


* *Threat:* FIND XDR (`PRJNA1087582`, $290\text{ R} / 216\text{ S}$) and Seq&Treat Phase II (`PRJNA1160005`, $231\text{ R} / 147\text{ S}$) were conducted across overlapping FIND clinical trial networks and reference laboratories; identical isolates or serial isolates from the same patient may be deposited under both BioProjects. Moreover, Eldholm 2015 ($138$ MIC records) is a single clonal MDR outbreak in Argentina (virtually $n = 1$ independent genotype).


* *Label-blind check:* Compute pairwise core-SNP distances among all external assemblies and against all $53,984$ CRyPTIC isolates in the `MUTATIONS` table before touching phenotype files. Drop any external isolate within $\le 5$ SNPs of a CRyPTIC isolate, collapse identical/near-identical external pairs ($\le 2$ SNPs) across `PRJNA1087582` and `PRJNA1160005`, and use clonal-cluster-level bootstrap (clustering at $\le 12$ SNPs) for confidence intervals.




2. WHO Catalogue v2 training set overlap:


* *Threat:* If external isolates were included in the WHO v2 training dataset, Stage 1 solo-mutation grading already used their phenotypes, violating strict external independence and depleting rule-negative R isolates.


* *Label-blind check:* Cross-match all external `BioSample` and `SRA Run` accessions against the published sample accession list of the WHO 2023 2nd Edition Catalogue before reading phenotypes; tag overlapping isolates and report primary results both on the strictly non-WHO-overlapping subset and the full non-CRyPTIC set.




3. MDR/XDR enrichment distorting the rule-negative pool and *inhA* co-selection:


* *Threat:* The external binary set is $588\text{ R} / 528\text{ S}$ ($52.7\%\text{ R}$ vs. CRyPTIC's $13.6\%\text{ R}$). First, this elevates rule-negative R prevalence $\pi_{\text{rn}}$ to $\sim 19\text{--}20\%$, invalidating $\pi_{\max} = 0.10$. Second, intense isoniazid co-selection in MDR/XDR trials enriches *inhA* promoter/coding mutations (which trigger Stage 1), changing both the Stage 1 false-positive rate and the composition of Stage 2 rule-negative R isolates.


* *Label-blind check:* Quantify the genotypic MDR rate (*rpoB* + *katG*/*inhA* catalogue mutations) and Stage 1 ETH rule-positive rate $p_{\text{rule}+}$ purely from genotypes before unblinding labels.




4. Phenotype medium and critical concentration (CC) heterogeneity ("test standard missing"):


* *Threat:* CRyPTIC used day-14 UKMYC broth microdilution, whereas FIND XDR and Seq&Treat primarily used MGIT 960 ($5.0\text{ mg/L}$) or LJ ($40.0\text{ mg/L}$), and Farhat 2019 used 7H10 agar dilution. Hypomorphic *ethA* missense mutations often have borderline MICs that flip between S and R across media (WHO, 2018, *Technical manual for drug susceptibility testing of medicines used in the treatment of tuberculosis*, ISBN 978-92-4-151484-2, confident this exists; Chen et al., 2025, *BMC Microbiology*, DOI: `10.1186/s12866-025-04388-4`, confident this exists).


* *Label-blind check:* Extract the study-level DST medium and CC from the published FIND XDR / Seq&Treat trial protocols and NCBI BioProject metadata before viewing individual antibiogram calls.





**Power Calculation (All Assumptions Explicitly Labelled):**

* Cohort baseline (from Section 5 counts): Assume $N_{\text{total}} = 1,116$ binary isolates with $R_{\text{total}} = 588$ and $S_{\text{total}} = 528$.


* **Assumption A1 (Stage 1 external sensitivity and specificity):** Assume Stage 1 sensitivity $= 0.80$ and specificity $= 0.93$ (matching CRyPTIC's $0.802$ and $0.927$). Then the rule-negative pool contains $R_{\text{rn}} = \lfloor 0.20 \times 588 \rfloor = 118$ R (matching your Section 5 estimate of $100\text{--}120$) and $S_{\text{rn}} = \lfloor 0.93 \times 528 \rfloor = 491$ S ($N_{\text{rn}} = 609$, $\pi_{\text{rn}} = 0.194$, assumption-derived).


* **Minimum rescues needed to pass the G1/E1 endpoints ($\Delta\text{sens LB} > +0.01$, $\Delta\text{spec LB} > -0.03$ at one-sided $\alpha = 0.05$):**
* For $\Delta\text{sens} = m_R / 588$ to have a one-sided 95% lower bound $> 0.010$ (using $\widehat{\Delta\text{sens}} - 1.645\sqrt{\widehat{\Delta\text{sens}}(1-\widehat{\Delta\text{sens}})/588} > 0.010$, or 1.25 inflation for site/clone clustering), you need at least $m_R \ge 12$ rescued R isolates (unclustered: $12/588 = 0.0204$, $\text{LB} = 0.0107$) or $m_R \ge 14$ rescued R isolates (with $1.25\times$ cluster SE inflation: $14/588 = 0.0238$, $\text{LB} = 0.0110$) (illustrative calculation).
* For $\Delta\text{spec} = -m_S / 528$ to have a one-sided 95% lower bound $> -0.030$, you need $m_S \le 9$ false rescues (unclustered: $-9/528 = -0.0170$, $\text{LB} = -0.0263$) or $m_S \le 8$ false rescues (with $1.25\times$ cluster SE inflation: $-8/528 = -0.0152$, $\text{LB} = -0.0261$) (illustrative calculation).


* **Scenario 1: Power WITH the Label-Free Cap O2 ($s = 0.015$, valid $\pi_{\max} = 0.20$):**
The cap restricts total flags to $K = \lfloor 0.015 \times (1 - 0.20) \times 609 \rfloor = 7$ isolates (even with invalid $\pi_{\max} = 0.10$, $K = 8$) (illustrative calculation). Because $K = 7 < 12$, **statistical power to pass $\Delta\text{sens LB} > +0.01$ is exactly 0%**. Even relaxing $s$ to $0.030$ gives $K = 14$ flags, which would require $\ge 12$ of $14$ flags to be true R ($\ge 85.7\%$ precision); at an optimistic external precision of $59.2\%$ (derived from L2 non-marker likelihood ratio $\text{LR}_+ = (57/146)/(201/3110) = 6.04$ applied to external prior odds $118/491 = 0.240$), binomial power $\Pr(\text{Bin}(14, 0.592) \ge 12) = \mathbf{3.0\%}$ (illustrative calculation). **Verdict: O2 is fatally underpowered on O1.**


* **Scenario 2: Power WITHOUT O2, using Clade-Marker Masking + Frozen High-Specificity B3/B6 Threshold:**
Assume that after clade-marker masking, a frozen B3/B6 + LoF threshold captures $p_R = 25\%$ of rule-negative R ($E[m_R] = 0.25 \times 118 = 29.5\text{ R}$, $\widehat{\Delta\text{sens}} = +0.0502$) at a rule-negative S false-positive rate of $p_S = 1.2\%$ ($E[m_S] = 0.012 \times 491 = 5.9\text{ S}$, $\widehat{\Delta\text{spec}} = -0.0112$) (illustrative assumption). Then with $1.25\times$ cluster SE inflation:
* Sensitivity power: $\text{SE}_{\text{clust}} = 1.25 \sqrt{0.0502(0.9498)/588} = 0.0113$, $Z = (0.0502 - 0.0100)/0.0113 = 3.56 \implies \Phi(3.56 - 1.645) = \mathbf{97.2\%}$ (illustrative calculation).
* Specificity power: $\Pr(\text{Poisson/Binomial } m_S \le 8 \mid \mu = 5.9) = \mathbf{85.8\%}$ (illustrative calculation).
* Joint IUT power $\approx 0.972 \times 0.858 = \mathbf{83.4\%}$ (illustrative calculation)—**if and only if** O2 is dropped and the non-clade-marker false-positive rate on rule-negative S stays $\le 1.2\text{--}1.5\%$.



---

**Q6. Missed Techniques (2019–2026) for Specificity Under Lineage Shift and Variant Rescue**

1. **Worst-Group / Sublineage-Distributionally-Robust Threshold Calibration (Group DRO / V-REx) [Pre-registrable for external cohort]:**
Instead of pooling L3+L4 S isolates into a single empirical CDF (which lets the larger L4 lineage dominate $\tau$), treat every source **sublineage** $e \in \mathcal{E}_{\text{source}}$ as a distinct environment and calibrate $\tau$ to control the upper confidence bound of the **maximum** false-positive rate across source sublineages: $\tau = \max_{e \in \mathcal{E}_{\text{source}}} \widehat{Q}_{1 - s}(S_{\text{rn}, e})$.
* *Citations:* Sagawa, Koh, Hashimoto & Liang, 2020, *ICLR 2020* ("Distributionally Robust Neural Networks for Group Shifts: On the Importance of Regularization for Worst-Case Generalization"; **confident this exists**, conference paper without Crossref DOI); Krueger et al., 2021, *ICML 2021*, PMLR 139:5815–5826 ("Out-of-Distribution Generalization via Risk Extrapolation (REx)"; **confident this exists**, no Crossref DOI).


2. **Hierarchical / Cluster-Exchangeable Conformal Risk Control [Pre-registrable for external cohort]:**
Standard NP/conformal calibration assumes i.i.d. test points, which fails in TB because a single neutral mutation on a clade founder propagates to hundreds of descendants (`lineage2.2.3`). Hierarchical conformal calibration treats *clades/sublineages* rather than isolates as the exchangeable sampling units.


* *Citations:* Angelopoulos, Bates, Fisch, Lei & Schuster, 2024, *ICLR 2024* ("Conformal Risk Control"; **confident this exists**, no Crossref DOI); Lee, Barber & Willett, 2023, *Advances in Neural Information Processing Systems (NeurIPS) 36* ("Distribution-free inference with hierarchical data"; **confident this paper by Lee, Barber & Willett exists, no Crossref DOI**).


3. **Label-Free Out-of-Support (Infinite Density-Ratio) Abstention before NP Thresholding [Pre-registrable for external cohort]:**
As you noted for Barber et al. (2023, *Annals of Statistics*, DOI: `10.1214/23-AOS2276`, **confident this exists**) and Tibshirani et al. (2019, *NeurIPS 32*, "Conformal Prediction Under Covariate Shift", **confident this exists**), importance weights $w(x) = dP_{\text{target}}(x)/dP_{\text{source}}(x)$ explode when a variant has zero source support. However, $w(x)$ depends only on **unlabelled covariates** $X$! Any variant $v$ whose unlabelled frequency in a target clade exceeds its source frequency by $>10\times$ lies in the observable support-violation region $\mathcal{X}_{\text{OOD}}$ and must be masked before applying NP thresholding on $\mathcal{X} \setminus \mathcal{X}_{\text{OOD}}$.


4. **Prokaryotic Epistatic and Zero-Shot Protein Fitness Models Beyond Raw ESM-2:**
While AlphaMissense (Cheng et al., 2023, *Science*, DOI: `10.1126/science.adg7492`, **confident this exists**) released human proteome tables only, two prokaryotic-validated tools outperform raw ESM-2 embeddings on bacterial enzymes without training on resistance labels:


* **GEMME (Global Epistatic Model for Predicting Mutational Effects):** Laine, Karami & Carbone, 2019, *Molecular Biology and Evolution* 36(11):2604–2619, DOI: `10.1093/molbev/msz179` (**confident this exists**). Uses evolutionary trace conservation and epistasis across multiple sequence alignments of Baeyer–Villiger monooxygenases (`Rv3854c` / EthA) and is top-ranked on prokaryotic DMS benchmarks.
* **ESM-1v Zero-Shot Masked Marginals:** Meier et al., 2021, *NeurIPS 34* ("Language models enable zero-shot prediction of the effects of mutations on protein function"; **confident this exists**, no Crossref DOI). Computes exact log-odds $\log P(x_{\text{mut}} \mid x_{-i}) - \log P(x_{\text{wt}} \mid x_{-i})$ at the mutated residue rather than pooling layer embeddings.



---

**Q7. The SINGLE Best Design for an Honest, Positive, Novel Result**

**Plain Honesty First:**

1. Nothing evaluated on CRyPTIC ETH can be confirmatory.


2. Using your O2 label-free cap on the external set (O1) has **0% to 3% power** and will fail (see Q5).
3. Your strongest, most honest, and most publishable strategy is a **two-stage paper**: **(Part 1 — Methodological Discovery on CRyPTIC [Post-hoc diagnosis of a pre-registered negative trial]):** Report Study G's pre-registered LOLO failure transparently and prove via Q1 + FC4 + O4 that while uncatalogued *ethA* functional burden carries genuine lineage-adjusted resistance risk, standard Neyman–Pearson thresholding collapses under LOLO due to sublineage founder alleles; **(Part 2 — Locked Confirmatory External Validation [Pre-registrable before viewing external labels]):** Freeze a **Phylogeny-Guarded Functional Rescue (PGFR)** rule on CRyPTIC L1–L4 (using label-free phylogenetic clade masking + continuous B3/B6 scoring, **without** the O2 total-flag cap) and test it **once** on the deduplicated non-CRyPTIC external cohort.



**Single Best Design Specification [Pre-registrable before any external label is viewed]:**

* **Frozen Elements (locked on pooled CRyPTIC L1–L4):**
1. *Stage 1:* Full WHO Catalogue v2 Group 1+2 ETH rules + expert *ethA* LoF rule.


2. *Label-Free Phylogenetic Variant Mask:* On the combined core-SNP phylogeny / $k=20$ nearest-neighbor graph of CRyPTIC + unlabelled external genotypes, mask from Stage 2 any uncatalogued missense allele that has a single parsimony cluster ($m = 1$) and local neighborhood frequency $\ge 50\%$ in a cluster of $\ge 20$ isolates. Masked variants receive weight $0$ in Stage 2 (if an isolate carries no other qualifying variant, it remains unrescued in the primary denominator and is tabulated under `Clade-Polymorphism-Indeterminate` for coverage reporting).


3. *Stage 2 Continuous Model:* Freeze **B6** (or **B3** if structure coordinates are missing for any edge case): logistic regression on non-masked variants combining B1 (position-weighted truncating LoF), B3 (BLOSUM62), B6 (AlphaFold RSA + distance to FAD/NADP active-site residues), and uncatalogued *inhA*/*fabG1* non-synonymous counts. **Do not use B2**—you need continuous scores to avoid the 57% tie block.


4. *Frozen Threshold $\tau_{\text{frozen}}$:* Set $\tau_{\text{frozen}} = \max_{\ell \in \{L1,L2,L3,L4\}} Q_{1 - s}(\text{Score}(S_{\text{rn},\ell}))$ across CRyPTIC lineages (after clade-marker masking) at $s = 0.012$ so that expected rule-negative S false-positive rate stays $\le 1.2\text{--}1.5\%$ without random tie-splitting. (Pre-register O2 with the label-free $p_{\text{rule}+}$-adjusted $\pi_{\max}$ from Q2 strictly as a secondary sensitivity analysis, not the primary gate).


* **Primary and Co-Primary External Endpoints (Hierarchical Fixed Sequence):**
* **Gate E1 (Co-Primary 1 — Continuous Discrimination under Lineage/Cohort Shift):** On external rule-negative isolates, test whether the frozen Stage 2 score achieves McClish partial AUROC over specificity $[0.90, 1.00]$ significantly above null ($0.50$) and above unmasked naive missense count B2 (clonal-cluster bootstrap, one-sided $p < 0.025$). *Justification:* Tests whether phylogeny-guarded functional scoring generalizes out-of-sample independent of prevalence shift.


* **Gate E2 (Co-Primary 2 — Binary Operating Point IUT):** On the full deduplicated external binary cohort, pass if one-sided 95% clonal-cluster bootstrap lower bounds satisfy $\Delta\text{sens LB} > +0.010$ AND $\Delta\text{spec LB} > -0.030$. *External justification of margins:* $+1\%$ absolute sensitivity rescues $\ge 5\%$ of the $\sim 20\%$ catalogue-negative resistance gap, while $-3\%$ max specificity spend keeps composite specificity compatible with WHO DST Target Product Profile thresholds ($\ge 90\text{--}95\%$ specificity for second-line agents).




* **Strict Order of Operations:**
1. Complete CRyPTIC housekeeping (Q1 table, FC4 `pyseer` LMM + Firth PC1–20 logit, O4 MIC regression). Confirm FC4 passes ($p < 0.025$).


2. Freeze Stage 1, phylogenetic clade mask algorithm, Stage 2 B6 weights, and $\tau_{\text{frozen}}$ on CRyPTIC L1–L4; register a timestamped Git/OSF tag with SHA256 hashes.
3. Download external reads (`PRJNA1087582`, `PRJNA1160005`, BV-BRC non-CRyPTIC) while keeping phenotype metadata quarantined. Run genotyping, remove isolates within $\le 5$ SNPs of CRyPTIC, collapse cross-project duplicates ($\le 2$ SNPs), flag WHO v2 training overlaps, apply the label-free clade mask, and lock the external prediction file.


4. Unblind external phenotypes once and run E1 $\to$ E2 + external FC1–FC4.




* **What You May Claim:**
* *If both E1 and E2 pass:* Confirmatory external validation of both phylogeny-guarded variant ranking and the locked binary rescue operating point.
* *If E1 and FC4 pass but E2 misses the binary margin:* A strong, honest methodological and quantitative-genetics positive result: functional uncatalogued *ethA* burden is a genuine, lineage-independent determinant of ETH resistance (FC4, O4, E1 pAUC), and label-free clade masking eliminates LOLO catastrophic failure, *but* fixed binary thresholds cannot be transported across extreme clinical trial prevalence shifts ($14\% \to 53\%\text{ R}$) without target-cohort prior calibration.





---

**Q8. Arithmetic Errors, Overstatements, and Flawed Claims in `prompt7.txt**`

1. Section 3.3 arithmetic/denominator error ("Without them the L2 S carrier rate is 0.065"):
Subtracting the 357 S clade-marker carriers from the 558 L2 S carriers leaves $558 - 357 = 201$ S carriers. You got $0.065$ by dividing $201$ by the **unchanged** L2 rule-negative S total of $3,110$ ($201 / 3,110 = 0.06463$). If those 357 isolates are routed to "indeterminate" ("neither rescued nor called neutral," per O3), the remaining L2 rule-negative S denominator is $3,110 - 357 = 2,753$, giving a carrier rate of $201 / 2,753 = \mathbf{0.0730}$ ($7.3\%$), not $0.065$! Dividing by $3,110$ implicitly treats all 357 clade-marker carriers as neutral S, violating your own rule. (Furthermore, any isolate carrying *both* a clade marker and a second rare missense mutation remains a carrier, making the numerator $\ge 201$).


2. Section 3.4 denominator mismatch ("The realised L2 spend was 0.105, seven times the 0.015 source spend"):
The source threshold spend $s = 0.015$ is a quantile of **rule-negative S** isolates, whereas $\Delta\text{spec} = -0.105$ ($-366 / 3,481$) is divided by **all L2 S** isolates (which includes $3,481 - 3,110 = 371$ Stage 1 false-positive S isolates). On the actual Stage 2 denominator of L2 rule-negative S isolates ($3,110$), the realised Stage 2 spend was $366 / 3,110 = \mathbf{0.1177}$ ($11.8\%$), which is **$7.85\times$** the $0.015$ source spend.


3. Section 3.7 carrier sum discrepancy and conceptual mischaracterization of homoplasy:


* *Arithmetic mismatch:* Summing your Section 3.7 sublineage-bin counts yields $652 + 231 + 69 + 53 = \mathbf{1,005\text{ S}}$ and $75 + 58 + 6 + 2 = \mathbf{141\text{ R}}$, whereas summing your Section 3.2 rule-negative *ethA* missense carriers across L1–L4 yields $104 + 558 + 35 + 301 = \mathbf{998\text{ S}}$ and $16 + 77 + 6 + 41 = \mathbf{140\text{ R}}$—an unexplained excess of 7 S and 1 R (likely double-counting isolates carrying two missense variants in different bins).


* *Conceptual error:* "Number of sublineages carrying an allele" is **not** homoplasy. First, the "1 sublineage" bin ($652\text{ S} / 75\text{ R}$) includes all four clade markers ($280 + 93 + 42 + 35 = 450\text{ S}$ and $12 + 12 + 7 + 1 = 32\text{ R}$); removing those four clade markers changes the "1 sublineage" bin to $202\text{ S} / 43\text{ R}$ ($17.6\%\text{ R}$), matching the "2 sublineages" bin ($231\text{ S} / 58\text{ R}$, $20.1\%\text{ R}$). Second, alleles in $3\text{--}5+$ sublineages ($69\text{ S}/6\text{ R}$ and $53\text{ S}/2\text{ R}$) are predominantly deep ancestral polymorphisms shared by descent across sister sublineages (or alignment artefacts), not independent convergent origins on a phylogenetic tree.




4. Section 5 external data addition errors:


* In BV-BRC, you write: `Not in CRyPTIC: 843 = 35 R / 93 S / 12 I binary with SRA, plus 697 MIC-only`. Check the sum: $35 + 93 + 12 + 697 = \mathbf{837 \neq 843}$ (6 records are missing from your breakdown, likely binary records lacking SRA links).


* In NCBI BioSample, $553\text{ R} + 435\text{ S} + 16\text{ I} = \mathbf{1,004}$, leaving 14 of the 1,018 BioSamples (and 12 of the 1,016 SRA-linked BioSamples) unaccounted for.


* Your "Rough clean external set: about 1,116 binary isolates (about 588 R)" simply sums $35 + 553 = 588\text{ R}$ and $93 + 435 = 528\text{ S}$ ($588 + 528 = 1,116$) without subtracting the 1 known CRyPTIC overlap in NCBI or checking whether the 2 non-SRA NCBI records sit inside the $553\text{ R} / 435\text{ S}$ counts.




5. Sections 4, 5, and 6 contradiction between O1 and O2:
Proposing to freeze $\pi_{\max}$ from CRyPTIC (e.g., $\pi_{\max} = 0.10$) and apply O2 to the external set O1 ignores that the external cohort is $52.7\%\text{ R}$ ($588 / 1,116$), making external rule-negative resistance $\sim 19.4\%$ (violating $\pi_{\max} = 0.10$) and shrinking the O2 flag quota to $7\text{--}8$ isolates total, which makes passing the $+0.01$ sensitivity lower-bound margin mathematically impossible.