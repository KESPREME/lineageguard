## 1. Fatal Flaws, Mathematical Bugs, and Leakage Audit

Your draft is substantially stronger in statistical hygiene than Study F, and the per-fold catalogue rebuild, leave-one-source-lineage-out threshold selection, and full-pipeline refitting inside each site-cluster bootstrap replicate (§5, §6.1) are free of target-fold label leakage. However, **three mathematical flaws in §§4–8 will cause Study G to fail by construction unless fixed before locking**:

1. **Fatal Flaw A — Discrete Tie Collapse of the $s = 0.015$ Threshold When `B1` or `B2` Is Selected (§5 and §6.1):**
* Look at the real counts in §4.1 (`L2+L3+L4`: $n = 10,716$, $R = 1,458$, $S = 9,258$; rule-negative $R = 277$, rule-negative $S = 8,541$). An overall specificity spend of $s = 0.015$ corresponds to $0.015 \times 9,258 \approx 139$ false-positive $S$ calls in Stage 2 (a within-rule-negative FPR of $139 / 8,541 = 1.63\%$).
* Now look at what happens if your 1-SE rule (§5) selects **`B1`** or **`B2`** (which is highly likely given the 1-SE rule favors the simplest rung `B1 < B2 < B3 < B5` and `B2` had the highest AUROC of `0.901` in Study F §1.1):
* First, in §6.1 Stage 1, the deterministic rule *already* calls R on "`ethA` truncating-LoF". Therefore, inside Stage 2 (`rule-negatives only`), the coding truncating-LoF component of `B1` is **identically zero (`0`)** on every isolate, leaving only the `125` upstream `ethA` indels (and `97` gene deletions if excluded from Stage 1).
* Second, in `B2` (`B1` + integer count of rare non-synonymous `ethA` variants), §4.1 shows that **895** rule-negative $S$ isolates (and **125** rule-negative $R$ isolates) carry $\ge 1$ uncatalogued `ethA` missense variant—which is **$895 / 9,258 = 9.67\%$ of all $S$ isolates** (more than $6\times$ your $s = 0.015$ spend and $>3\times$ your $-0.03$ NI budget!).
* Because nearly all of those 895 $S$ carriers have a count of **exactly `1**`, a single outer-fold logistic regression on `B2` assigns the **exact same predicted probability (a massive discrete point-mass)** to almost all 895 $S$ carriers.
* In §6.1 step 2, you pool OOF scores from 3 inner leave-one-source-lineage-out folds (which have 3 slightly different fitted coefficients for `count = 1`) and pick the score quantile where pooled source specificity loss is $s = 0.015$. That threshold necessarily lands *inside* the 3 inner-fold values for `count = 1`. When you then fit **one** outer Stage 2 model on the pooled source fold (§5) and apply that numerical threshold to the target fold, the single outer model produces **one single score** for all target `count = 1` isolates. Depending on whether that single score falls marginally above or below the threshold, Stage 2 will either:
1. Call **all** `count = 1` target isolates Resistant ($\Delta\text{spec} \approx -0.097$, catastrophically failing the $\text{LB}_{95}(\Delta\text{spec}) > -0.03$ leg), **or**
2. Call **only** `count >= 2` target isolates Resistant ($\Delta\text{sens} \approx 0$, failing the $\text{LB}_{95}(\Delta\text{sens}) > 0.01$ leg).




* **Consequence:** A discrete count model (`B1` or `B2`) **cannot** execute a smooth $s = 0.015$ threshold in G1 without continuous per-variant covariates to break ties among `count = 1` carriers.


2. **Fatal Flaw B — The 95.3% Zero-Carrier Point-Mass Trap (Why §4.3's Binormal Power Calculation Is Wrong and Why §8's `B3/B5 vs B2` Comparison Is Still Nearly Degenerate):**
* Look closely at your real counts in §4.1: among the `277` rule-negative $R$ and `8,541` rule-negative $S$ in L2–4, `125` $R$ ($125 / 277 = 45.1\%$) and `895` $S$ ($895 / 8,541 = 10.5\%$) carry $\ge 1$ uncatalogued `ethA` missense variant. By subtraction, the remaining **`152` rule-negative $R$ ($54.9\%$) and `7,646` rule-negative $S$ ($89.5\%$)** carry **zero** uncatalogued `ethA` missense variants.
* Because every feature in `B1–B5` (§5) is an `ethA` feature, those `7,798` non-carrier isolates ($152 R + 7,646 S$) have $X = \mathbf{0}$ and receive the exact same baseline wild-type score in **every** rung (`B1`, `B2`, `B3`, `B5`).
* Now compute the exact trapezoidal AUROC on all `8,818` rule-negatives of a simple 1-bit indicator of carrying $\ge 1$ uncatalogued `ethA` missense variant ($\text{TPR} = 0.451$, $\text{FPR} = 0.105$):

$$\text{AUROC}_{\text{carrier indicator}} = 0.5 + \frac{0.4513 - 0.1048}{2} = \mathbf{0.673}.$$


* **Look at that number (`0.673`):** In Study F (§1.1, §4.3), you observed an uncatalogued-stratum AUROC of `~0.68`. In §4.3, you assumed that `0.68` came from a **continuous equal-variance binormal distribution** across all `8,818` rule-negatives, which led you to compute $\text{TPR} \approx 0.07$ ($19$ rescued $R$, $\Delta\text{sens} \approx 0.013$) at $\text{FPR} = 1.6\%$.
* **That binormal calculation is wrong:** The rule-negative AUROC is `~0.68` simply because a binary `ethA` missense carrier indicator hits $(\text{FPR} = 0.105, \text{TPR} = 0.451)$, giving `0.673` while leaving `88.4%` of rule-negatives ($7,798 / 8,818$) tied at zero!
* Even more importantly, over all `8,818` rule-negatives, any continuous score (`B3`/`B5`) that only reorders the `1,020` `ethA` missense carriers ($125 R, 895 S$) operates **exclusively inside the small top-left rectangle $[0, 0.105] \times [0, 0.451]$**, whose total area is $0.1048 \times 0.4513 = \mathbf{0.0473}$ ($4.73\%$ of the unit ROC square).
* If `B2` orders the `1,020` carriers at random ($\text{within-carrier AUROC} = 0.50$), the all-rule-negative AUROC is `0.673`.
* Even if an **oracle** ordered all `125` $R$ carriers strictly above all `895` $S$ carriers ($\text{within-carrier AUROC} = 1.00$), the all-rule-negative AUROC could only rise by $0.5 \times 0.0473 = +0.0237$, to a **mathematical ceiling of `0.697**`!
* And a realistic strong biophysical score ($\text{within-carrier AUROC} = 0.65$, illustrative assumption) changes the all-rule-negative AUROC by only $(0.65 - 0.50) \times 0.0473 = \mathbf{+0.0071}$ (`0.673 -> 0.680`).


* **Consequence for §8 and §4.3:**
1. In §8, comparing `B3/B5 vs B2` across the entire uncatalogued stratum (`8,818` isolates) is **95.3%-degenerate** because both models assign a constant `0` to the `7,798` non-carriers. You must evaluate `B3/B5 vs B2` **inside the non-synonymous carrier stratum (`125 R`, `895 S`)**.
2. In §4.3, your true power for G1 depends on the **within-carrier ROC curve** among the `125 R` and `895 S` carriers: spending $139$ false-positive $S$ calls out of $895$ carrier $S$ is a **within-carrier FPR of $139 / 895 = 15.5\%$**. If a continuous Stage 2 score achieves a within-carrier TPR of $32\%\text{--}40\%$ at $15.5\%$ within-carrier FPR (illustrative assumption, corresponding to within-carrier AUROC $\approx 0.66\text{--}0.71$), it rescues **$40\text{--}50$ $R$ isolates** ($\Delta\text{sens} \approx 0.027\text{--}0.034$, more than double §4.3's binormal estimate of `19`).




3. **Fatal Flaw C — `G2a` Composite Score Tie on `Rule == 1` Zeroes Out Over Half the `[0.859, 1.000]` Window (§6.2):**
* In §6.2, you define the `G2` score as: "Rule-positives rank above all rule-negatives; rule-negatives are ordered by the stage-2 score."
* If all `Rule == 1` isolates are tied at a constant top score (e.g., `1.0`), then from $\text{Spec} = 1.000$ down to $\text{Spec}_{\text{rule}} = 0.923$ (or $0.931$ de-leaked), the composite score's ROC curve is the **exact same straight line segment from $(0,0)$ to $(\text{FPR}_{\text{rule}}, \text{TPR}_{\text{rule}})$** as the baseline rule!
* Because $[0.923, 1.000]$ is **$54.6\%$ of the entire $[0.859, 1.000]$ integration interval** ($(1 - 0.923) / (1 - 0.859) = 0.077 / 0.141 = 0.546$), tying all `Rule == 1` isolates forces $\Delta\text{ROC}(\text{FPR}) \equiv 0$ across more than half of the McClish pAUC window (McClish, 1989, *Medical Decision Making*, doi:10.1177/0272989X8900900307 [Confident this exists]).



---

## 2. Are G1 and G2 the Right Primaries? Legitimate Pre-Registered Ways to Raise Power/Effect Size

G1 (two-stage rescue) and G2 (McClish pAUC over $[0.859, 1.000]$) are the right structural primaries, provided you fix the three mathematical bugs in Section 1 and adopt the following legitimate, pre-registrable power improvements:

1. **Make the `inhA`/`fabG1`-Wild-Type Cohort (`n = 9,282`, `R = 483`, `rule-neg R = 264`, `rule-neg S = 8,466`) Co-Primary or the Denominator for G1:**
* **Why it triples your effect size without touching test labels:** Look at §4.1. Out of `1,458` total ETH-R isolates in L2–4, `1,458 - 483 = 975` ($66.9\%$) carry an `inhA`/`fabG1` variant, and `1,181 - 219 = 962` of those `975` ($98.7\%$) are **already called R by Stage 1**. Only `277 - 264 = 13` rule-negative $R$ isolates exist in the `inhA`/`fabG1`-mutant stratum, whereas **264 of the 277 rule-negative $R$ ($95.3\%$) sit in the `inhA`/`fabG1`-wild-type stratum** (where rule sensitivity collapses to `0.453`).
* Because Stage 2 only acts on rule-negatives, including the `975` `inhA`/`fabG1`-mutant $R$ isolates in the denominator of $\Delta\text{sens}$ dilutes your effect size by a factor of **$1,458 / 483 = 3.02\times$** while adding almost zero rescuable cases (`13`). Rescuing $40$ $R$ isolates (illustrative assumption) yields $\Delta\text{sens} = 40 / 1,458 = +0.0274$ on all-comers, but yields **$\Delta\text{sens} = 38 / 483 = +0.0787$ ($+7.9\text{ pp}$)** in `inhA`/`fabG1`-wild-type isolates (lifting sensitivity from `0.453` to `0.532`).
* **Post-hoc risk:** Low-to-moderate because Study F reported $\Delta\text{AUROC} = +0.129$ on `inhA`-wt (§1.1). To eliminate post-hoc criticism, report **both** the all-comer $\Delta\text{sens}$ ($\delta = 0.01$) and the `inhA`/`fabG1`-wild-type $\Delta\text{sens}$ ($\delta = 0.03$, which is the exact $3\times$ prevalence-scaled equivalent) and note that the two test statistics are mathematically proportional up to the `13` mutant-stratum discordant cases.


2. **Guarantee a Continuous Score in Stage 2 by Starting the Selection Ladder at `B2_cont` / `B3` (Never Allowing a Pure Integer-Count `B1` or `B2` to Be Selected for G1):**
* If you keep `B1` and `B2` as diagnostic rungs for `G2b`, do **not** allow the 1-SE selector for `G1` to pick a rung without continuous per-variant features (`B1` or `B2`), because of the 895-isolate tie at `count = 1`.
* Better yet, include **continuous structural/positional covariates** in your base missense/truncating features: relative codon position ($\text{codon} / 489$ for `ethA`), 3D Euclidean distance to the FAD/NADPH cofactor in the AlphaFold structure of EthA (`Rv3854c`), and relative solvent accessibility (RSA). This breaks the `count = 1` tie deterministically using biology rather than source-fold noise.
* **Post-hoc risk:** Zero, because none of these structural/positional features were tested in Study F.


3. **Include Rare Non-Synonymous / Promoter Variants in `ethR`, `mshA`, and `inhA`/`fabG1` inside Stage 2 (`B2–B5`):**
* Right now, `152` of your `277` rule-negative $R$ isolates ($54.9\%$) have no uncatalogued `ethA` missense variant (§4.1) and are completely invisible to an `ethA`-only Stage 2 model. Adding rare non-synonymous/promoter features for `ethR` (`Rv3855`), `mshA` (`Rv0486`), and uncatalogued `inhA`/`fabG1` variants gives Stage 2 leverage over those remaining `152` rule-negative $R$ isolates (Vilchèze & Jacobs, 2014, *Microbiology Spectrum*, doi:10.1128/microbiolspec.MGM2-0014-2013 [Confident this exists]).
* **Post-hoc risk:** Zero—this restores the multi-gene scope from your original Study F design.


4. **Fix the Threshold-Transfer Variance Across Lineages Using Source-Quantile / Conformal Ranking Instead of Raw Logit Transfer (§6.1 step 2):**
* Instead of applying a fixed raw logistic score threshold $\hat{\tau}_{\text{src}}$ to target rule-negatives (which shifts if target carrier frequency differs across L2, L3, and L4), pre-register setting the Stage 2 call rule to flag the **top $q_{\text{src}} = s \times (S_{\text{src}} / S_{\text{src,rule-neg}}) \approx 1.63\%$** of target rule-negative isolates (or calibrating $\hat{\tau}$ against the unlabelled target-fold negative-control distribution). Wait—if you want strictly zero unlabelled target distribution use, keep raw threshold transfer, *after* standardizing features on source only, and ensure continuous tie-breaking so $\Delta\text{spec}$ does not jump from $0\%$ to $-9.7\%$.



---

## 3. Is Gate 0 Adequate? What Is Missing?

Hashing `Gate0_tolerance_LOCK.md` prior to cross-tabulation (§3) is strong practice. However, **three specific gaps remain in Gate 0**:

1. **Unexplained `35 of 84` Matched WHO v2 Group 1+2 Rows (§1.2):**
* You note that after the A42 audit, only `35 of 84` WHO v2 Group 1+2 ETH catalogue entries matched in CRyPTIC, even though sensitivity (`0.811`) and specificity (`0.923`) matched `PREDICTIONS.parquet` (`0.810` / `0.923`).
* Add **`G0-e` (Zero-Match Audit of the Remaining 49 Catalogue Rows):** Before locking, verify programmatically that all 49 unmatched WHO v2 Group 1+2 ETH rows have **zero carriers** in `MUTATIONS.parquet` / `EFFECTS.parquet` (i.e., rare catalogue alleles genuinely absent in this CRyPTIC subset or covered by the wildcard LoF rule), and that none are failing due to gene-symbol aliases (e.g., `mabA` vs `fabG1`, `etaA` vs `ethA`, or `ethR`/`mshA` coordinate offsets).


2. **Stage 1 vs. Stage 2 Routing Ambiguity for `G0-c3` (`del_<fraction>`) and `G0-c4` (`125` Upstream Indels):**
* In `G0-c3`, `97` isolates with `del_<fraction>` (graded `U` or `S` by WHO) route to `B1`. In `G0-c4`, `125` upstream `ethA` indels route to a promoter feature in `B1`.
* You must state explicitly in §3 and §6.1 whether `del_<fraction>` and the `125` upstream indels are called Resistant in **Stage 1 (the deterministic rule)** or held for **Stage 2 (the learned regression model)**. Since `G0-c3` notes that WHO grades `del_<fraction>` as `U` or `S` (so `PREDICTIONS.parquet` calls them not-R), putting them in Stage 1 would violate `G0-a` ($\ge 99.0\%$ agreement with `PREDICTIONS.parquet`). Therefore, keep Stage 1 strictly aligned with the de-leaked WHO Group 1+2 + frameshift/stop/start-loss rule, and keep `del_<fraction>` and the `125` upstream indels as Stage 2 features.


3. **Multi-Variant Aggregation Rule (`G0-f`):**
* Specify how `B3` (BLOSUM62) and `B5` (allele frequency) aggregate when a single rule-negative isolate carries $\ge 2$ rare `ethA` variants (e.g., minimum/most-deleterious BLOSUM62 score vs. sum, and maximum AF among rare variants). Summing negative BLOSUM62 scores across multiple neutral clade SNPs can artificially inflate risk; taking the **most deleterious single variant score** (plus variant count) is safer.



---

## 4. Critique of Margins, Multiplicity Scheme, and Design-Effect Bracket (`DEFF 2.9 to 25.7`)

* **Multiplicity and IUT (§4.3, §6.3):**
Testing `G1` as an Intersection-Union Test (IUT; Berger, 1982, *Technometrics*, 24(4):295–300, doi:10.1080/00401706.1982.10487792 [Confident this exists]) where $p_{G1} = \max(p_{\text{sens}}, p_{\text{spec}})$ at one-sided $\alpha = 0.025$, paired with Holm step-down adjustment (Holm, 1979, *Scandinavian Journal of Statistics*, 6(2):65–70 [Confident this exists]) across `G1` and `G2a` and hierarchical gatekeeping of `G2b` after `G2a` (Dmitrienko & Tamhane, 2007, *Statistics in Medicine*, doi:10.1002/sim.2825 [Confident paper exists; exact DOI unsure]), is **statistically airtight** and properly controls family-wise Type I error at $\alpha = 0.025$.
* **Margins ($\Delta\text{spec}$ NI $-0.03$, spend $s = 0.015$, $\Delta\text{sens}$ $\delta = 0.01$, $G2$ $\text{LB} > 0$):**
* Your specificity NI margin ($-0.03$) and operating spend ($s = 0.015$, $139$ $S$ calls) are well-calibrated against `DEFF = 8.6` to `25.7`.
* Your sensitivity margin ($\delta = 0.01$, $15$ rescued $R$ out of $1,458$) is justified as $>3\times$ the random-rescue yield ($0.0031$) at $s = 0.015$, and your revision of my earlier $+5.0\text{ pp}$ full-cohort margin is fully warranted given the real counts show only `277` rule-negative $R$ in L2–4 (so $+5.0\text{ pp}$ would have required rescuing $73 / 277 = 26.4\%$ of all rule-negative $R$ at $1.6\%$ FPR!).


* **Is the Design-Effect Bracket (`2.9` to `25.7`) the Right Way to Handle 7–11 Sites?**
* Estimating `DEFF` empirically via lineage-stratified site-cluster bootstrap (`2.9` floor, `8.6` for rule miss rate, `25.7` for rule FPR) is the right diagnostic way to plan power, because site-level intraclass correlation $\rho$ inflates variance by $1 + (\bar{m} - 1)\rho$, and $\bar{m}_S \approx 9,258 / 11 = 842$ is $6.3\times$ larger than $\bar{m}_R \approx 1,458 / 11 = 133$, which directly explains why `DEFF` is much larger for $S$ (`25.7`) than for $R$ (`8.6`)!
* **One bootstrap implementation refinement for 7–11 clusters (§6.1 step 4):** With only 7 to 11 sites, standard pairs cluster bootstrap (resampling whole sites with replacement) can produce degenerate resamples where a single large site is drawn 3–4 times, causing the empirical $98.5\text{th}$ percentile threshold of Stage 2 scores to jump discontinuously. For your wild cluster bootstrap sensitivity analysis (Cameron, Gelbach & Miller, 2008, *Review of Economics and Statistics*, 90(3):414–427, doi:10.1162/rest.90.3.414 [Confident this exists]), use **Webb's 6-point distribution weights** (Webb, 2023, *Canadian Journal of Economics*, 56(3):839–858, doi:10.1111/caje.12661 [Confident this exists]) on the site-level score contributions, which has substantially better coverage than Rademacher 2-point weights when the number of clusters is $< 12$.



---

## 5. Critique of Falsification Checks (`FC1`–`FC4`) and Missing Checks

Your falsification table (§7) and pre-commitment table (§11) have **three dangerous pass-criterion traps** that could falsely invalidate a real result:

1. **Trap in `FC1` (`B2_syn` Negative Control):**
* Look at the real synonymous counts in §4.1: among rule-negatives in L2–4, `B2_syn` is present in **only `2` $R$ ($2 / 277 = 0.72\%$) and `135` $S$ ($135 / 8,541 = 1.58\%$)**.
* That means in your actual dataset, `ethA` synonymous variants are *depleted* in $R$ relative to $S$ ($\text{TPR} = 0.0072 < \text{FPR} = 0.0158$), yielding a raw rule-negative AUROC of **$0.5 + (0.0072 - 0.0158)/2 = 0.496$**!
* Thus, the second clause of `FC1` ("`B2_syn` within-rule-negative AUROC 95% CI includes 0.5 or point estimate $\le 0.55$") will trivially pass.
* **However**, look at the first clause of `FC1`: "Pass if $\Delta\text{pAUC}(B2 - B2_{\text{syn}})$ has $\text{LB} > 0$", combined with §11: **"If FC1 fails: the B2 gain is reported as consistent with a lineage or technical artefact, whatever G1 and G2 show."**
* Because `B2_syn` is `0` on $98.4\%$ of rule-negative $S$, $\Delta\text{pAUC}(B2 - B2_{\text{syn}})$ over $[0.859, 1.000]$ has the **exact same borderline power limitation (`MDE ~ 0.05`) as `G2a` (§4.4)**! If `G1` passes ($\text{LB}_{95}(\Delta\text{sens}) > 0.01$) while `G2a` and $\Delta\text{pAUC}(B2 - B2_{\text{syn}})$ narrowly miss $\text{LB} > 0$ due to `pAUC` cluster variance, §11 would force you to declare `G1` a "lineage or technical artefact" even though `B2_syn` had an AUROC of `0.496` and rescued only `2` $R$ isolates!
* **Fix:** Match the `FC1` comparison metric to the primary endpoint that passed: require `B2_syn` within-rule-negative AUROC point estimate $\le 0.55$ (with 95% CI including $0.5$) **and** require the active model (`B2`/`B3`/`B5`) to beat `B2_syn` on **either** $\text{LB}_{95}(\Delta\text{sens}_{\text{active} - \text{syn}}) > 0.01$ (at matched spend $s = 0.015$) **or** $\text{LB}_{95}(\Delta\text{AUROC}_{\text{active} - \text{syn}}) > 0$ within rule-negatives. Also pool synonymous variants across all candidate ETH genes (`ethA + ethR + mshA + inhA + fabG1`) as a secondary check so the control is not limited to 137 carriers.


2. **Trap in `FC2` (`RIF-R-only` Restriction):**
* Requiring `LB > 0.5` inside `RIF-R` rule-negatives (`209 R`, `2,197 S`) is completely sound. However, requiring the `RIF-R` AUROC point estimate to be **"within 0.05 of the all-isolate value"** is a flawed equivalence criterion: `RIF-R` has a $2.8\times$ higher resistance prevalence among rule-negatives ($8.7\%$ vs. $3.1\%$) and a different site/plate distribution, which naturally alters ROC geometry. Replace "within 0.05 of the all-isolate value" with requiring **both** $\text{LB}_{95}(\text{AUROC}_{\text{RIF-R}}) > 0.55$ **and** positive rescue lift ($\Delta\text{sens}_{\text{RIF-R}} > 0$ at matched specificity loss).


3. **Trap in `FC3` (`Singletons-only`):**
* If you zero out recurrent uncatalogued alleles ($>2$ target carriers) and compute AUROC across *all* `8,818` rule-negatives, every $R$ isolate carrying a recurrent uncatalogued `ethA` allele is assigned score `0` and scored as a false negative against the singleton predictor!
* **Fix:** Evaluate `FC3` by removing recurrent uncatalogued-allele carriers from the evaluation set (comparing singleton carriers against `X = 0` non-carriers).


4. **Missing Check in `FC4` (`pyseer` LMM):**
* In `FC4` (Lees et al., 2018, *Bioinformatics*, 34(24):4310–4312, doi:10.1093/bioinformatics/bty539 [Confident this exists]; fallback Earle et al., 2016, *Nature Microbiology*, 1:16041, doi:10.1038/nmicrobiol.2016.41 [Confident this exists]), include **collection site and UKMYC plate layout (`UKMYC5` vs `UKMYC6`) as fixed effects** in the regression so laboratory plate-reading batch effects around the `4 mg/L` ECOFF are controlled alongside phylogeny.



---

## 6. Audit of the External Confirmation Path (§10: GenTB, TB Portals, BV-BRC)

Your deduplication protocol (ENA/SRA sample/run accession matching against `WGS_SAMPLES` plus a $\le 5$ SNP whole-genome distance filter) is thorough. To make external confirmation realistic and prevent an avoidable pipeline failure, pre-specify three domain realities:

1. **Which Source Is Most Realistic:**
* **GenTB** (Gröschel et al., 2021, *Genome Medicine*, 13:138, doi:10.1186/s13073-021-00953-4 [Confident this exists]) and **BV-BRC** (Olson et al., 2023, *Nucleic Acids Research*, 51(D1):D678–D689, doi:10.1093/nar/gkac1003 [Confident this exists]) are immediately downloadable without a DUA, whereas **NIAID TB Portals** (Rosenthal et al., 2017, *Journal of Clinical Microbiology*, 55(11):3267–3282, doi:10.1128/JCM.01013-17 [Confident this exists]) has the lowest accession overlap with CRyPTIC but requires DUA approval. Pool deduplicated non-CRyPTIC isolates across **GenTB + BV-BRC** (and TB Portals if approved in time) with **study/repository as the cluster-bootstrap unit**, and set a pre-registered **minimum sample-size gate** (e.g., $\ge 100$ rule-negative external ETH-R isolates after deduplication) required before running the formal confirmatory test; if fewer than 100 rule-negative ETH-R exist externally, report the external run with 95% CIs as descriptive external validation.


2. **Critical Concentration (CC) vs. UKMYC ECOFF Shift:**
* CRyPTIC defines binary ETH resistance at the UKMYC broth microdilution ECOFF ($4\text{ mg/L}$; The CRyPTIC Consortium, 2022, *PLOS Biology*, 20(8):e3001721, doi:10.1371/journal.pbio.3001721 [Confident this exists]), whereas external cohorts in GenTB, BV-BRC, and TB Portals predominantly use **MGIT 960 ($5.0\text{ mg/L}$)** or **Lowenstein–Jensen ($40.0\text{ mg/L}$)** critical concentrations (WHO, 2018, *Technical Manual for Drug Susceptibility Testing of Medicines Used in the Treatment of Tuberculosis*, ISBN 9789241514842 [Confident this exists]).


* Pre-specify a **medium-stratified sensitivity analysis** (broth/MGIT vs. solid LJ/agar) so pDST medium differences are not conflated with model failure.


3. **Variant-Caller Compatibility (`B5` Allele Frequency vs. Consensus VCFs):**
* Pre-called variant matrices in GenTB and BV-BRC are mostly consensus calls ($\text{AF} \ge 0.75$ or $\ge 0.90$) and do not contain `gnomonicus` minor-allele fractions ($\text{AF} \in [0.10, 0.75)$) or `del_<fraction>` tags unless you re-run variant calling from raw FASTQs. Pre-specify that if external evaluation uses pre-called consensus genotypes rather than raw FASTQs, the frozen external model uses the consensus-compatible feature set (setting $\text{AF} = 1.0$ for called variants).



---

## 7. Missed Techniques from Recent Literature (2018–2026) That Would Materially Help

1. **Structural Burial (RSA) and Cofactor-Pocket Distance for Loss-of-Function Resistance Genes:**
* In enzymes where resistance arises from loss of prodrug activation (`ethA` for ETH, `pncA` for PZA, `ddn` for delamanid), resistance-conferring missense mutations cluster strongly in **buried hydrophobic core residues (low relative solvent accessibility, RSA)** and **active-site / cofactor-binding motifs** (for EthA, the FAD/NADPH-binding Rossmann fold motifs), whereas neutral lineage SNPs sit on the solvent-exposed surface. This has been demonstrated repeatedly in Mtb structural resistance studies, including **Carter et al. (2024, *JAC-Antimicrobial Resistance*, 6(2):dlae037, doi:10.1093/jacamr/dlae037 [Confident this exists])**, **SUSPECT-PZA (Karmakar et al., 2020, *Antimicrobial Agents and Chemotherapy*, 64(6):e00145-20, doi:10.1128/AAC.00145-20 [Confident paper exists; exact DOI unsure])**, and **FARM (Tasmin et al., 2026, *bioRxiv*, doi:10.64898/2026.07.23.740359 [Confident this exists])** using AlphaFold coordinates (**Jumper et al., 2021, *Nature*, 596:583–589, doi:10.1038/s41586-021-03819-2 [Confident this exists]**; **Varadi et al., 2022, *Nucleic Acids Research*, 50(D1):D439–D444, doi:10.1093/nar/gkab1061 [Confident this exists]**).


* Computing two zero-cost structural features from the static 3D AlphaFold structure of EthA (`AF-P9WNF9-F1` / `Rv3854c`)—(i) **residue relative solvent accessibility (RSA)** and (ii) **3D Euclidean distance ($C_\alpha\text{--}C_\alpha$) to the nearest catalogued Group 1/2 missense or catalytic motif residue** (as in **Tasmin & Green, 2025, *MLGenX @ ICLR*, OpenReview id:cwi0o5rrVG [Confident this exists in your source log]**)—takes $< 5$ seconds on CPU for all 489 codons of `ethA` and directly separates core-destabilizing missense variants from surface polymorphisms while breaking the 895-isolate `count = 1` tie in `B2`.




2. **Codon-Position Weighting for Truncating Indels/Nonsense Variants:**
* Recent Mtb resistance work (**Schön et al., 2025, *Antimicrobial Agents and Chemotherapy*, PMCID:PMC12486809 [Confident this exists]**) highlights that frameshifts and stop-gains near the extreme 3' C-terminus can preserve functional domains. Replacing a binary truncating indicator with relative protein truncation length ($1 - \text{codon}/489$) provides a parameter-free continuous rank.



---

## Single Recommended Change That Most Increases the Chance of an Honest, Pre-Registered Positive Result

**Replace the discrete integer count in `B2` and `B3` with a continuous 3-feature structural-positional burden (`B3_struct`: BLOSUM62 + AlphaFold `Rv3854c` relative solvent accessibility [RSA] + 3D distance to catalytic/Group-1 residues, plus rare non-synonymous counts in `ethR`/`mshA`/`inhA`), forbid the 1-SE selector from picking a discrete-tie rung (`B1` or `B2`) for `G1`, and rank `Rule == 1` isolates in `G2a` by their `B0` source log-odds rather than tying them.**

Why this single change is decisive:

1. It eliminates **Fatal Flaw A** (the 895-isolate `count = 1` tie in `B2` that causes a $-9.7\%$ specificity cliff and guarantees `G1` failure if `B2` is selected).
2. It eliminates **Fatal Flaw C** (recovering the lost $54.6\%$ of the $[0.859, 1.000]$ McClish pAUC window in `G2a`).
3. Inside the `1,020` rule-negative `ethA` missense carriers (`125 R`, `895 S`), a continuous biophysical/burial score only needs to place $35\text{--}45$ of the $125$ $R$ carriers into the top $139$ $S$ calls ($15.5\%$ within-carrier FPR) to clear both $\text{LB}_{95}(\Delta\text{sens}) > 0.01$ and $\text{LB}_{95}(\Delta\text{spec}) > -0.03$.