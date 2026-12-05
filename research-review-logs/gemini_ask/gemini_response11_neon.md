### 1. Top 5 Fatal or Major Flaws (Ranked)

1. **Fatal — Unspecified target-adaptation update rule guarantees catastrophic dilution of acquired labels.**
Yu, Wheeler & Barquist (2025) report species datasets averaging ~2,700 genomes (80% in the 1,134–3,955 range). Your plan elaborates an intricate acquisition function (`LICA`) but never specifies how 10–100 acquired target-clade isolates update a LightGBM + L2-logit committee trained on 1,000–3,000 source-clade isolates. Under unweighted retraining on `source + acquired_target`, acquired target points represent 0.3–5% of the training set; tree splits and L2 weights remain locked onto source-clade correlations, flattening every active-learning curve onto random sampling. Conversely, naively upweighting 10–30 target isolates in a $p \gg n$ binary SNP/pangenome matrix induces catastrophic overfitting.
* **Fix (no test tuning):** Pre-specify and lock a target-adaptation update rule tuned solely on source-clade pseudo-target simulations and the disjoint development pair—specifically, either importance-weighted retraining with a fixed target-to-source weight ratio, or residual adaptation $\hat{f}_T(x) = \hat{f}_S(x) + \Delta_T(x)$ (fitting regularized $\Delta_T$ on target labels with the source log-odds as an offset). Apply the identical locked update rule to every comparator, and enforce a pre-freeze sanity gate verifying that random/oracle acquisition at $B=100$ clears meaningful headroom (at least 0.03 AUROC over $B=0$) on pseudo-target simulations before running confirmatory experiments.


2. **Fatal — Pseudoreplicated $N=11$ unit design across only 3 species–drug pairs (2 biological mechanisms), compounded by core-phylogeny vs. plasmid mismatch and ciprofloxacin ceiling effects.**
Your 11 "units" are leave-one-clade-out folds nested inside just three pairs (*E. coli*–ciprofloxacin, *S. enterica*–ciprofloxacin, *K. pneumoniae*–gentamicin), representing only two resistance architectures: Enterobacterales fluoroquinolone resistance (conserved chromosomal QRDR mutations in *gyrA*/*parC* plus PMQR plasmids) counted twice, and *K. pneumoniae* gentamicin resistance (predominantly plasmid-borne aminoglycoside-modifying enzymes). Three failures follow immediately:
* Units within the same species–drug pair share overlapping source clades in training and identical causal loci; treating them as 11 independent units in a sign-flip test is statistical pseudoreplication (effective sample size is closer to 3 pairs than 11).
* Conserved QRDR mutations (*gyrA* S83L/D87N, *parC* S80I) transfer well across clades, creating a severe $B=0$ AUROC ceiling on ciprofloxacin where a 0.01 MID is structurally unreachable.
* `FL` uses core-genome IQ-TREE patristic distance $\exp(-\text{patristic}/\sigma)$, which is biologically misspecified for plasmid-mediated gentamicin resistance in *K. pneumoniae*, where resistance genes move horizontally across core clades.
* **Fix (no test tuning):** Expand beyond 3 pairs using the remaining eligible combinations in Yu et al. (2025) (5 species, 27 antibiotics, including *S. aureus* and *S. pneumoniae* and distinct drug classes such as beta-lactams, macrolides, and tetracyclines) to reach at least 6–8 independent species–drug pairs. Replace the core-only similarity kernel for accessory/plasmid-driven drugs with a composite core-patristic + accessory-gene (Jaccard/Dice) distance selected strictly on source pseudo-target simulations, and analyze results with a cluster-aware hierarchical model rather than an i.i.d. unit-level sign-flip.


3. **Fatal — Mathematically broken LICA objective ($FL^*, D^*$ intractability, min-max instability, and multiplicative wipeout under source miscalibration).**
The objective $F(S) = FL(S)/FL^* + \beta D(S)/D^*$ contains four concrete mathematical errors:
* $FL^*$ and $D^*$ are exact optima of NP-hard cardinality-constrained submodular problems; they cannot be computed. Substituting single-objective greedy values $\widehat{FL}_g, \widehat{D}_g$ makes the relative weighting fluctuate arbitrarily every round—if $D$ carries near-zero signal in a clade, dividing by tiny $\widehat{D}_g$ amplifies pure noise to full weight $\beta=1$.
* Min-max scaling acquisition signals to $[0,1]$ inside or across rounds breaks fixed-scale comparability and violates monotone submodularity if applied dynamically to marginal gains.
* Under lineage shift, a source-trained committee is routinely *confidently wrong* on novel-mechanism resistant isolates ($p_{\text{mean}} \approx 0.01$ across all 5 bootstrap replicates $\implies \text{BALD}(x_j) \approx 0$). Because $a_j = \text{BALD}(x_j)(1 + \gamma \vert{}p_{\text{mean}} - \pi_K\vert{})$ is multiplicative, $\text{BALD} \approx 0$ **wipes out the disagreement signal completely** on the exact false negatives LICA claims to rescue. Furthermore, $\pi_K$ is mathematically undefined for the `U?` state.
* In $D$, $w_i = p_i(1-p_i)$ collapses toward zero on overconfident source false negatives ($p_i \approx 0.01$), suppressing experimental-design leverage precisely where novel target resistance alleles reside.
* **Fix (no test tuning):** Drop the false $FL^*, D^*$ notation; normalize each term by a fixed, floor-protected single-objective greedy baseline $\max(\widehat{FL}_g, \epsilon_{FL})$ and $\max(\widehat{D}_g, \epsilon_D)$ with $\epsilon$ locked on pseudo-target simulations (preserving $(1-1/e)$ on the fixed-constant sum). Replace multiplicative $a_j$ with an additive, explicitly defined form $a_j = \text{BALD}(x_j) + \gamma \, \mathbb{I}(K_j \neq \text{U?})\,\vert{}p_{\text{mean},j} - \pi_{K_j}\vert{}$ (leaving `U?` out of $\pi_K$ rather than inventing a magic number). Floor the logistic weight in $D$ at $w_i = \max(p_i(1-p_i), w_{\min})$ (e.g., $w_{\min} = 0.05$) or set $w_i = 1$ (selected on pseudo-target sims).


4. **Major — Pool exhaustion and tiny test sets at the $\ge 40$ R / $\ge 40$ S eligibility floor.**
A clade barely passing eligibility (40 R, 40 S; $N=80$) split 70/30 leaves **56 isolates in the pool and 24 in the test set** (~12 R, ~12 S). With a primary budget of $B=0\text{–}100$ and secondary budget of $B=0\text{–}200$, every comparator exhausts the entire pool well before $B=100$, forcing all learning curves to merge identically across the tail and crushing AULC differences toward zero. Even at $N_{\text{pool}}=150$, acquiring 100 isolates labels 67% of the pool, where active learning and random sampling trivially converge. Simultaneously, on a 24-isolate test set (or a clade at 0.043 prevalence where minority-class test counts are tiny), flipping one test isolate shifts AUROC by 0.03–0.08—multiple times your 0.01 MID.
* **Fix (no test tuning):** Require $N_{\text{pool}} \ge 2.5 \times B_{\max}$ for every included unit, or redefine the primary budget as a clade-proportional budget $B_{\max} = \min(100, \lfloor 0.35 N_{\text{pool}} \rfloor)$ with batch size scaled proportionally. Publish exact per-unit counts ($N_{\text{pool}}, N_{\text{test}}, N_{\text{clusters}}$ after grouped splitting) prior to the freeze tag.


5. **Major — Source-only catalogue $K$ bakes source confounding into the prior and leaves `U?` as nearly the entire target genome.**
Deriving a three-state catalogue (`R+`, `N`, `U?`) strictly from source labels—without specifying phylogenetic GWAS adjustment or equivalence bounds for neutrality—confuses a univariate source association filter with a mechanistic AMR catalogue. Any lineage marker confounded with resistance in the source clades is labeled `R+`, poisoning $\pi_K$. Worse, failing to reach significance in source does not prove neutrality (`N`), and in a new bacterial clade, **thousands** of clade-private core SNPs and accessory genes are absent or too rare in source and therefore fall into `U?`. Feeding thousands of mostly neutral clade-private variants into $z$ destroys $D$ (see Section 4).
* **Fix (no test tuning):** Either (a) replace the source-only statistical screen with a version-frozen external mechanistic database (e.g., NCBI AMRFinderPlus or CARD) using only genomic annotation—defining `R+` as curated resistance determinants, `U?` as uncharacterized non-synonymous variants in known AMR-associated loci or unannotated mobile/accessory genes passing a pool MAF floor (at least 0.05), and `N` as the remaining backbone—or (b) if strictly source-derived, run population-structure-corrected GWAS (e.g., linear mixed model) on source only, define `N` via formal equivalence bounds on source OR, and LD-prune + MAF-filter $z$ within the target pool.



---

### 2. Primary Metric (AUROC-AULC), Power of Sign-Flip on 11 Units, and Better Alternative

* **Is AUROC-AULC the right primary?** No.
* **Prevalence spread (0.043–0.653):** AUROC is blind to base rate and treats false-susceptible (Very Major Errors, lethal in clinical AST) and false-resistant errors identically. At 4.3% prevalence, a model can hold 0.90 AUROC while failing clinically on precision and false-susceptible rate.
* **Ceiling compression & heteroskedastic leverage:** AUROC is bounded at 1.0 and highly nonlinear near the ceiling. Averaging raw AUROC differences linearly across a ciprofloxacin clade starting at 0.94 and a gentamicin clade starting at 0.68 lets noisy low-baseline clades dominate the mean while compressing genuine error reductions near the ceiling.
* **Flat tail dilution:** Uniformly averaging over $B=0\text{–}100$ dilutes early-budget gains ($B=10\text{–}50$) with late-budget convergence where pool exhaustion or saturation forces all methods together.


* **Is the exact sign-flip test on $N=11$ units adequately powered for MID $= 0.01$?** No—it is both **severely underpowered** and **statistically invalid** (pseudoreplicated).
* With $N=11$, there are $2^{11} = 2{,}048$ sign configurations. Under Holm correction across H1–H4, the first hypothesis must clear $\alpha_1 = 0.05/4 = 0.0125$ (at most 25 extreme sign flips out of 2,048).
* If even **2 of 11 units** have equal-magnitude negative diffs, the one-sided p-value is at least $(1 + 11 + \binom{11}{2})/2048 = 67/2048 = 0.0327$, which **fails $\alpha_1 = 0.0125$**.
* Using a paired $t$-approximation at one-sided $\alpha = 0.0125$ ($t_{10,0.9875} = 2.63$), achieving 80% power ($t_{10,0.80} = 0.88$) requires Cohen's $d_z = \mu / \sigma_{\text{diff}} \ge (2.63 + 0.88)/\sqrt{11} \approx 1.06$. For a true gain equal to MID $= 0.01$, the **cross-unit standard deviation of paired differences would have to be at most 0.0094**. Across three species, two drug mechanisms, and a 15-fold prevalence spread, cross-unit SD of AL gains routinely reaches 0.02–0.05, yielding actual power of roughly **15–30%** at MID $= 0.01$.
* Because the 11 units are correlated folds from only 3 species–drug pairs, the sign-flip test violates exchangeability/independence and cannot support confirmatory Type I error control.


* **Better alternative:**
* **Primary metric:** Normalized AULC of **Prevalence-Normalized AUPRC**, $\text{nAUPRC} = (\text{AUPRC} - \pi)/(1 - \pi)$, or **Log-Loss Skill Score** (1 minus target log-loss divided by prevalence-only null log-loss), evaluated over an early/proportional budget window ($0$ to $\min(60, 0.35 N_{\text{pool}})$) or with log-budget weighting. Both remain comparable across a 0.043–0.653 prevalence range, avoid AUROC ceiling distortion, and directly penalize lineage-shift miscalibration.
* **Inference:** Expand to at least 6–8 independent species–drug pairs and replace the 11-unit sign-flip with a **hierarchical paired mixed-effects model** (random intercepts for species–drug pair and target clade) or **pair-level cluster bootstrap**, reporting per-pair point estimates and 95% CIs alongside the global test.



---

### 3. Leakage and Circularity Risks

* **Jointly constructed upstream genomics (Pool + Test transductive leakage):** Yu et al. (2025) constructed Roary pangenome clusters, core SNP alignments, and IQ-TREE phylogenies across all genomes jointly. Using those pre-built artifacts directly leaks held-out target test genotypes into tree branch lengths and pangenome clustering. Even accepting the released Roary/IQ-TREE matrices as fixed input, you must **strictly exclude the 30% target test split** when computing patristic kernel bandwidth $\sigma$, pool MAF/variance filters, `FL` coverage sums, `TypiClust`/`PARNAS`/`CDmean` objectives, and min-max scaling bounds—if any of those are computed on the full target clade rather than `target_pool`, test-set geometry leaks directly into acquisition.
* **PCoA leakage and scope ambiguity:** Computing the 10 PCoAs on the full target clade (including test) leaks test-set covariance into `D`. Computing them on `source + target` instead of `target_pool` makes the top 10 axes capture *between-clade* splits rather than *within-target-clade* substructure. PCoAs must be fitted on `target_pool` only (with any out-of-sample projection applied afterward if needed).
* **Catalogue $K$ circularity and development-pair contamination:**
* Because both `p_mean` (at $B=0$) and $\pi_K$ are learned from the **same source labels**, $\vert{}p_{\text{mean}} - \pi_K\vert{}$ does not measure biological mechanism vs. ML disagreement—it measures univariate vs. multivariate overfitting on source data.
* Setting $\pi_K$ for `U?` to target prevalence (even inadvertently via centering) would be direct label leakage.
* Your plan mentions tuning on a "development pair" without stating that it is **species- and drug-disjoint** from the 11 confirmatory units. Tuning on any pair sharing a species or drug class with the confirmatory set leaks domain hyperparameters ($\sigma$, regularization, catalogue cutoffs).


* **Threshold validity under prevalence shift:** Evaluating false-susceptible rate at a "source-fixed threshold" does not leak test labels if calibrated strictly on source out-of-fold predictions, *but* under a 0.043–0.653 prevalence swing it is severely confounded by base-rate shift (a threshold fixed at 0.50 source prevalence will misclassify systematically on a 0.043 prevalence clade regardless of acquisition quality). Pair it with a prior-shift-adjusted threshold or report sensitivity/specificity at a target-calibration check.
* **Benchmark-selection circularity (Ceiling / polymorphism bias):** Enforcing eligibility of $\ge 40$ R and $\ge 40$ S per target clade conditions your benchmark on **oracle target-clade phenotypes**. In real deployment on an emerging lineage, you do not know whether the lineage is polymorphic or 99% susceptible/resistant. Conditioning on polymorphic clades inflates expected AL benefit over realistic surveillance deployment and must be explicitly framed as a conditional evaluation, not end-to-end deployment triage.

---

### 4. Does $D$ Target Lineage–Allele Confounding, or Just Rare-Variant Carriers?

**It primarily selects rare-variant carriers, hypermutators, recombinant outliers, and large mobile-element/assembly artifacts—not clean within-lineage causal contrasts.**

For the first acquisition (or small $L$), the marginal gain of adding isolate $i$ to $D(S) = \log\det\!\left(I_V + \sum w_i z_i z_i^T\right)$ is $\log(1 + w_i \Vert{}z_i\Vert{}_2^2)$. After linear residualization on 10 PCoAs ($Z_\perp = (I_n - P_{10}) Z$):

* A common clade-segregating candidate allele has much of its variance projected out by the PCoAs; a singleton or ultra-rare SNP/accessory gene retains residual entry $z_{iv} \approx 1 - h_{ii} \approx 1$ exclusively on its carrier.
* An isolate harboring 300 private/recombinant SNPs, a sequencing/assembly artifact, or a 60-gene prophage/plasmid has $\Vert{}z_i\Vert{}_2^2 \approx 60\text{–}300$, swamping a clean carrier of a single novel AMR point mutation ($\Vert{}z_i\Vert{}_2^2 \approx 1$). If columns of $Z$ are standardized to unit variance, the pathology worsens: rare variants scale as $1/\sqrt{f_v(1-f_v)}$, making $\Vert{}z_i\Vert{}_2^2 \propto 1/f_v$ explode for rare-variant carriers. Because private variants are mutually orthogonal across isolates, $\log\det$ keeps picking outliers round after round without saturating.

Specific failure modes:

* **Clonal collinearity / LD blocks:** In clonal bacteria, a single plasmid or recombination tract generates dozens to hundreds of perfectly collinear columns ($r^2 = 1$) in $Z$. Even though it has rank 1, its norm scales with the *number of linked genes/SNPs* ($m$), giving a 50-gene passenger plasmid 50 times the initial leverage of a single resistance SNP in *gyrA* or *ompK36*. Without LD-clumping/deduplicating identical patterns before forming $Z$, $D$ is a plasmid-size detector.
* **$k=10$ PCoAs:** Bacterial clades exhibit fractal, multi-scale sub-clonal structure (outbreak clusters, micro-lineages) plus localized homologous recombination. Ten Euclidean PCoAs fail to capture fine clonal clusters (leaving sub-clade confounding unresidualized), yet on a small target pool ($n_{\text{pool}} = 60\text{–}100$) projecting out 10 axes eats 10–17% of the degrees of freedom and **projects out true resistance variants** whenever resistance has undergone clonal expansion within a sub-clade.
* **Tiny $V$ vs. huge $V$ collapse:**
* If $V$ is unrestricted (all unlisted SNPs + accessory genes, $V \sim 10^4$), $D$ degenerates into a weighted linear-kernel DPP dominated by private-variant count $\Vert{}z_i\Vert{}_2^2$ (and requires the $n \times n$ dual Sylvester determinant formulation to even compute).
* If $V$ is heavily restricted to a handful of candidate variants (tiny $V$, e.g., $V \le 5$), $\operatorname{rank}(Z_\perp) \le V$: after round 1 ($b=10$), $D$ saturates rapidly and subsequent marginal gains are tiny numerical artifacts that get blown up to full weight $\beta=1$ by dividing by $D^*$. If $V=0$ in a clade, $D/D^*$ divides by zero.


* **Self-defeating $w_i = p_i(1-p_i)$ weighting:** Resolving lineage–allele confounding requires pairing phylogenetically close carriers and non-carriers (like Maddison's pairwise contrasts). When a novel target resistance allele is missed by the source model, both the carrier and its susceptible sibling receive $p_i \approx 0.01 \implies w_i \approx 0.01$, reducing their $D$-gain by 25-fold compared to an uncertain isolate ($p_i = 0.5$) carrying unrelated variation. Using $p_i(1-p_i)$ assumes the logistic model is already well-calibrated on the target lineage, which contradicts the premise of lineage shift.

---

### 5. Novelty Verdicts Audit and Missed Prior Work

* **C1 (AL benchmark for AMR under lineage shift: PARTLY novel) — Slightly too generous.** The narrow bacterial-AMR WGS application is thinly populated, and your distinction from BASS-GWAS (Helekal, Blomqvist, Mukherjee, Bowcutt, Palace & Grad, 2026, *bioRxiv*, `doi:10.64898/2026.08.26.747358`) is narrow because causal locus mapping and cross-lineage AMR prediction are tightly coupled. Calling 3 species–drug pairs (11 correlated folds) a "benchmark" will be rejected by BIBM reviewers; it is a small multi-clade evaluation unless expanded.
* **C2 (uncertainty + mechanism + diversity combo: NOT novel) — Accurate.**
* **C3 (residualized D-optimal term: PARTLY novel) — Too generous; verdict should be NOT novel.** Projecting design features orthogonal to nuisance/structure covariates and maximizing $\log\det$ is standard $D_s$-optimal experimental design via the Schur complement, and logistic Fisher weighting $w_i = p_i(1-p_i)$ is standard GLM D-optimality / BAIT (Ash, Goel, Krishnamurthy & Kakade, 2021, *NeurIPS 2021*, `arXiv:2106.09675`). Applying it to genomic features under population structure is already well established in selective phenotyping and genomic-selection training-set design.
* **C4 (source-derived three-state catalogue prior as acquisition signal: PARTLY novel) — Too generous as currently specified.** Because $K$ is built from source labels rather than an external mechanistic knowledge base, it reduces to a heuristic auxiliary-classifier disagreement weight (a weak variant of query-by-committee). It only becomes defensibly "partly novel" if anchored to a genuine biological mechanism database (e.g., AMRFinderPlus/CARD) separating known determinants from VUS/unannotated loci.
* **C5 (predictor–catalogue disagreement selection: NOT novel) — Accurate.**

**Specific missed prior work (all verified unless noted):**

* **Active Domain Adaptation (ADA) — major omitted ML literature.** Your exact problem formulation (labeled source domain + unlabeled target pool + label budget $B$ under distribution shift) is Active Domain Adaptation. You cite CLUE (Prabhu et al., 2021, *IEEE/CVF ICCV 2021*, `doi:10.1109/ICCV48922.2021.00839`) under C2—yet bizarrely omit it from your baselines—and miss the core ADA literature:
* Su, Tsai, Sohn, Liu, Maji & Chandraker (2020), *Active Adversarial Domain Adaptation (AADA)*, *IEEE/CVF WACV 2020*, pp. 739–748, `arXiv:1904.07848` (**High confidence: verified**).
* Fu, Cao, Wang & Long (2021), *Transferable Query Selection for Active Domain Adaptation (TQS)*, *IEEE/CVF CVPR 2021*, pp. 7272–7281, `doi:10.1109/CVPR46437.2021.00719` (**High confidence: verified**).
* Xie, Yuan, Li, Liu, Cheng & Wang (2022), *Active Learning for Domain Adaptation: An Energy-based Approach (EADA)*, *AAAI 2022* (**High confidence: verified**).
* de Mathelin, Deheeger, Mougeot & Vayatis (2022), *Discrepancy-based Active Learning for Domain Adaptation*, *ICLR 2022* (**High confidence: verified**).


* **Submodular Active Learning under Distribution Shift & Rare Classes:**
* Wei, Iyer & Bilmes (2015), *Submodularity in Data Subset Selection and Active Learning*, *ICML 2015*, PMLR 37:1954–1963 (**High confidence: verified**) — foundational facility-location AL paper.
* Kothawade, Beck, Killamsetty & Iyer (2021), *SIMILAR: Submodular Information Measures Based Active Learning In Realistic Scenarios*, *NeurIPS 2021*, `doi:10.48550/arXiv.2107.00717` (**High confidence: verified**) — directly instantiates Facility Location and Log-Determinant submodular acquisition specifically for OOD shift and rare classes.


* **Selective Phenotyping & Genomic-Selection Training-Set Optimization (beyond Rincent 2012 and Isidro 2015):**
* Jin, Lan, Attie, Churchill, Bulutuglo & Yandell (2004), *Selective Phenotyping for Increased Efficiency in Genetic Mapping Studies*, *Genetics* 168(4):2285–2293, `doi:10.1534/genetics.104.027524` (**High confidence: verified**).
* Sen, Johannes & Broman (2009), *Selective Genotyping and Phenotyping Strategies in a Complex Trait Context*, *Genetics* 181(4):1613–1626, `doi:10.1534/genetics.108.094607` (**High confidence: verified**) — explicitly formulates selective phenotyping via D-optimality.
* Akdemir, Sanchez & Jannink (2015), *Optimization of genomic selection training populations with a genetic algorithm*, *Genetics Selection Evolution* 47:38, `doi:10.1186/s12711-015-0116-6` (**High confidence: verified**).
* Rincent, Charcosset & Moreau (2017), *Predicting genomic selection efficiency to optimize calibration set and to assess prediction accuracy in highly structured populations*, *Theoretical and Applied Genetics* 130(11):2231–2247, `doi:10.1007/s00122-017-2956-7` (**High confidence: verified**) — extends CDmean directly to inter-group/structured population prediction.
* Ou & Liao (2019), *Training set determination for genomic selection* (r-score), *Theoretical and Applied Genetics* 132(10):2781–2792, `doi:10.1007/s00122-019-03387-0` (**High confidence: verified**).
* Akdemir, Rio & Isidro y Sánchez (2021), *TrainSel: An R Package for Selection of Training Populations*, *Frontiers in Genetics* 12:655287, `doi:10.3389/fgene.2021.655287` (**High confidence: verified**) — explicitly includes multi-objective and D-/A-optimal training-set selection under mixed models.
* Fernández-González, Akdemir & Isidro y Sánchez (2023), *A comparison of methods for training population optimization in genomic selection*, *Theoretical and Applied Genetics* 136(3):30, `doi:10.1007/s00122-023-04265-6` (**High confidence: verified**) — benchmarks CDmean, D-opt, A-opt, stratified sampling, and clustering under strong population structure.
* Chen, Sung & Liao (2024), *Constructing training sets for genomic selection to identify superior genotypes in candidate populations*, *Theoretical and Applied Genetics* 137(12):270, `doi:10.1007/s00122-024-04766-y` (**High confidence: verified**) — specifically compares CDmean and a D-optimality-like genomic-variation criterion under strong subpopulation structure.


* **Search blind spot:** Submitting to **IEEE BIBM** without searching **IEEE Xplore** or Google Scholar is unacceptable; IEEE BIBM, IEEE TCBB, and IEEE JBHI publish applied clinical/genomic active-learning papers that are frequently absent from PubMed and bioRxiv. Run an IEEE Xplore query before locking novelty claims.

---

### 6. Feasibility (16 Weeks, 2 Students, ~400 Core-Hours) and Priority Cuts

**Completely unrealistic on both compute and engineering scope.**

* **Compute arithmetic:** You have ~16 primary/baseline methods (`LICA` + 15 baselines) plus up to ~12 ablations (`A1–A12` implied by `A4` and `A12`) $\approx$ 25–28 arms. Across 11 units $\times$ 20 seeds $\times$ 20 rounds (to hit your 0–200 secondary window), that is **110,000 full committee retrainings** (5 bootstrap LightGBM + L2-logit models on $n \approx 2{,}000\text{–}3{,}000$, $p \sim 10^4$ genomic features), *plus* per-round acquisition compute (`BAIT` Fisher matrix inversions, `EPIG` pairwise Monte Carlo, `CDmean` combinatorial exchange, `PARNAS` tree optimization, `LICA` greedy $\log\det$). Even at a wildly optimistic 15 core-seconds per committee fit + acquisition step, confirmatory runs alone consume **~460 core-hours**; at a realistic 45–90 core-seconds, confirmatory runs require **1,400–2,800 core-hours**. Adding source-clade pseudo-target tuning, development-pair runs, clade A $\to$ B transfer, and debugging puts total compute at **2,500–6,000 core-hours**—roughly **6× to 15× over budget**.
* **Engineering trap:** `BADGE` (gradient embeddings) and `BAIT` (last-layer Fisher matrices) are defined for neural networks; adapting them faithfully to a **LightGBM + L2-logit** committee is ill-defined (computing them only on the L2-logit head breaks parity with the LightGBM ensemble) and will burn weeks of student time for a broken baseline. Implementing and unit-testing 15 baselines + 12 ablations + pre-registration freeze + manuscript writing in 16 weeks with 2 students guarantees either bugs or missed deadlines.

**What to cut first (in strict priority order):**

1. **Cut the 0–200 secondary budget window** (immediately halves retraining compute and avoids pool-exhaustion artifacts).
2. **Slash baselines from 15 to 7 non-redundant comparators:** Keep `Random`, `Phylo-stratified random`, `Margin`, `EPIG` (drop `BALD` and `Power-BALD`, since Bickford Smith et al., 2023, *AISTATS 2023*, `arXiv:2304.08151` already establish EPIG as a drop-in replacement for BALD), one diversity+uncertainty method (`Cluster-Margin` or `CLUE`; cut `BADGE`, `BAIT`, `Coreset`, `TypiClust`, `VUS-carrier`), one static genomic/phylogenetic design (`CDmean` or `PARNAS` [Markin et al., 2023, *Syst Biol* 72(5):1052–1063, `doi:10.1093/sysbio/syad028`]), and `B14 D-only` (needed for kill gate K7).
3. **Slash ablations from ~12 to 4 load-bearing arms:** Keep only `LICA` full, `LICA minus D & catalogue` (H4), `A4 no residualization` (K6), and `LICA minus catalogue weighting` (plus `B14` already above for K7). Delete `A12` (genomic novelty) and all speculative variants.
4. **Cut seeds from 20 to 10** (paired across all methods on identical grouped 70/30 splits; paired variance is small relative to cross-clade variance, so 20 seeds wastes half your compute chasing third-decimal within-clade noise).
5. **Drop clade A $\to$ B transfer and prune redundant secondary metrics** (keep nAUPRC-AULC, AUROC-AULC, Log-Loss/Brier, and false-susceptible rate) until core H1–H4 pass internal validation.

---

### 7. Verdict

**Reject (major redesign required before execution or pre-registration freeze).** As written, LineageGuard-AL is fatally compromised on four independent axes: it omits the target-domain model update mechanism required to prevent 10–100 acquired isolates from being drowned out by thousands of source genomes; it tests an ill-posed, miscalibration-vulnerable `LICA` objective (with intractable $FL^*/D^*$ normalization, multiplicative BALD wipeout, and a $D$ term that mathematically favors rare-variant/plasmid outliers over within-lineage causal contrasts) on 11 pseudoreplicated clades drawn from only 3 species–drug pairs (2 resistance mechanisms) where an exact sign-flip test has ~15–30% power for a 0.01 MID and small clades risk pool exhaustion; it overlooks major directly relevant literature in Active Domain Adaptation, submodular OOD active learning, and genomic-selection training-set design while failing to search IEEE Xplore; and its ~28-arm, 20-seed, 200-budget experimental matrix exceeds its 400 core-hour, 16-week budget by roughly an order of magnitude. Fix the adaptation update rule, repair the mathematics of `FL`/`D` and the catalogue definition, expand to at least 6–8 diverse species–drug pairs with a prevalence-robust metric and hierarchical inference, and cut the baseline/ablation bloat by two-thirds before freezing code or spending a single compute hour.