PLAN_v7.0 r2 fixes the $G=4$ error and the fixed-$0.5$ balanced-accuracy flaw, but introduces four blocking statistical flaws—most fatally, choosing AUROC as the primary metric makes the "breakpoint-invariant AFT" claim mathematically vacuous.

## Blocking Flaws

### 1. AUROC Primary Invalidates the Core Scientific Claim (Fatal Mathematical Blocker)

Homoscedastic AFT + AUROC ignores both the breakpoint $b$ and the scale $\sigma$. In XGBoost survival:aft ($\ln \text{MIC} = T(x) + \sigma Z$, with global scale $\sigma > 0$), the predicted probability at any breakpoint $b$ is

$$p(b \mid x) = 1 - F\!\left(\frac{\ln b - T(x)}{\sigma}\right).$$

Because $p(b \mid x)$ is a strictly monotonically increasing transformation of $T(x)$ for every $b$, and AUROC is invariant to strictly monotone score transformations, $\text{AUROC}(p(b \mid \cdot), y^{(b)}) \equiv \text{AUROC}(T(\cdot), y^{(b)})$.

Consequence: An M1 shifted by $+10$ dilutions (predicting $p \approx 0.999$ for every susceptible isolate) achieves the exact same AUROC as a perfectly calibrated model. Passing C2 NI on AUROC does not demonstrate zero-retraining breakpoint portability—it only shows that a continuous MIC ranker ranks isolates nearly as well as binary classifiers.

Consequence for M1 vs (b): Bound-substitution regression (b) primarily corrupts location/scale calibration near censored tails, not rank ordering. Testing M1 vs (b) on AUROC tests the weakest contrast and invites a false null.

### 2. C1 Rule (Amikacin not-S >= 8): Biased Evaluation Subset, Group Collapse, & Ambiguous Gate

MNAR evaluation bias favoring (a1): M1 trains on all rows (including ~33% straddled), while (a1) trains on decidable rows—yet AUROC can only be evaluated on decidable test rows. Because amikacin straddling is heavily confounded with ST ($V=0.60$) and platform ($V=0.56$), the decidable test subset is enriched for modern low-LLOQ panels and resistant isolates—matching (a1)'s training distribution, not the full target population. Single-point AUROC on decidable test rows can penalize M1 for fitting the full cohort while leaving the undecidable 33% unscored.

Clonal-group dropout: With $V=0.60$ between straddling and ST, multiple clonal groups tested on legacy <=16 panels will have <10 decidable S rows and get dropped by >=10 per class, collapsing $df$ far below 11 and gutting C1 power.

Gate ambiguity: "Run only if straddle share in training pool $\ge 15\%$" does not specify global vs. per-fold evaluation (per-fold breaks the paired design) and reads as a data-dependent hypothesis trigger unless anchored strictly to panel-LLOQ metadata before model fitting.

### 3. Group Definition (12 SLV-Linked MLST Clonal Groups): Missing 420 Genomes, df Collapse, & Unweighted Variance Blowup

420 excluded genomes (2259 - 1839) are unaccounted for: The plan does not state whether these 18.6% minor-ST genomes are dropped entirely (discarding rare/diverse lineages) or retained in every training fold (inflating training-fold overlap and leaking phylogenetically adjacent STs into training).

Run-time >=10 per class invalidates the $G=12$ power calculation: For a 20-genome clonal group, requiring $\ge 10$ per class demands an exact 10/10 class balance; even a 40-genome MDR group at 80% resistance fails (8 < 10). Because K. pneumoniae resistance is strongly clonal, several of the 12 groups will drop out per drug, reducing eligible from 12 to ~5–8 (at $G=6$, $df=5$, power at margin 0.03 / SD 0.03 falls from 0.88 to ~0.49) and selectively excluding pure-R/pure-S clones where calibration fails worst.

Unweighted $t$-interval over heteroscedastic, correlated groups: Treating a 20-genome group (AUROC SE $\approx 0.07\text{--}0.10$) identically to a 400-genome group (SE $\approx 0.01$) inflates cross-group SD toward the 0.05 underpowered regime. Moreover, homologous recombination across K. pneumoniae MLST loci, shared epidemic plasmids across STs within the same Yu clade, and $11/12$ LOCO training overlap violate i.i.d. group-error assumptions—meaning a naive $t$-interval (or unweighted jackknife/bootstrap) does not guarantee nominal coverage.

### 4. C2 Margin (0.03 AUROC), Assay-Sensitivity Gate (AUROC(a1) >= 0.70), & Missing Multiplicity Rule

Unspecified multiplicity / decision rule across 6 R vectors: r2 does not state whether C2 requires all eligible vectors to pass (IUT: preserves $\alpha$, but joint power across 6 vectors drops steeply), per-vector claims (requires Holm/Bonferroni across up to 6 vectors, shrinking one-sided $\alpha$ to $0.0042$ and crushing power at $G \le 12$), or a pooled average across vectors (reintroducing correlated repeated measures on the same genomes).

Dev-856 vector deduplication is fragile: Merging tobramycin CLSI-R ($\ge 8$) and EUCAST-R ($\ge 4$) because Dev-856 had only 2 isolates at MIC=4 (418 vs 420) is arbitrary; deduplication must follow exact breakpoint equivalence (or a pre-specified discordance rule defined on the main cohort's MIC counts before any modeling).

Post-selection bias in AUROC(a1) >= 0.70: Using the same test-fold $\widehat{\text{AUROC}}(a1)$ to decide entry into C2 and to compute $\widehat{\text{AUROC}}(M1) - \widehat{\text{AUROC}}(a1)$ induces regression-to-the-mean bias against M1 (conditioning on upward sampling error in a1 depresses M1 - a1). It is also artificial given that v6.0 already revealed pip-tazo AUROC = 0.548 on these genomes.

Unanchored flat 0.03 AUROC margin: On gentamicin (~0.97 AUROC), a 0.03 drop doubles pairwise ranking error ($1 - \text{AUROC}$: 0.03 $\to$ 0.06, +100% relative error), violating proportional effect preservation in NI design.

Misplaced fixed-sequence test (M1 vs (b) after C2): Gating M1 vs (b) behind a 6-vector C2 NI test forces you to forfeit a genuine AFT-vs-bound-substitution calibration win if a single binary vector misses NI.

VERDICT: REVISE

1. Replace AUROC-only primary with a co-primary or strictly proper threshold-aware metric (Brier score, or co-primary Brier + AUROC) using raw M1 probabilities $p(b \mid x)$ with zero test-side recalibration. Keep AUROC as discrimination-only; if M1 cannot achieve NI on Brier score (which directly tests $\hat{\mu}(x)$ and $\hat{\sigma}$ at shifted $b$), you have not validated breakpoint migration.

2. Fix C2 multiplicity, margin scaling, and assay-sensitivity gating:
   - Pre-specify the exact familywise rule (recommended: pooled per-clonal-group mean Brier/AUROC difference across pre-specified eligible breakpoints as a single primary test so $G$ stays the cluster unit with zero multiplicity penalty, plus descriptive per-vector CIs; OR explicit per-vector Holm-Bonferroni).
   - Freeze eligible drugs before running test folds—exclude pip-tazo a priori based on the already-observed v6.0 zero-shot AUROC (0.548) rather than gating on test-fold AUROC(a1) >= 0.70, and define the breakpoint list by exact MIC threshold identity (not Dev-856 empirical counts).
   - Anchor the NI margin proportionally (e.g., Brier Skill Score margin 0.03 or AUROC margin 0.015–0.02 / relative error ratio $\le 1.25$ on high-AUROC drugs) so gentamicin cannot double its error rate and still pass.

3. Fix the group definition, the 420 excluded genomes, and the estimator:
   - Replace SLV-linked MLST groups with balanced core-genome / Mash distance clusters (e.g., 10–12 phylogenetic clusters assigning 100% of the 2,259 genomes, with zero silent exclusion and verified alignment against Yu's 4 clades) so >=10 per class does not gut $G$ and every genome is evaluated out-of-cluster.
   - Use precision-weighted (or inverse-variance / genome-count weighted) cluster-level differences with a nested-CV or cluster-bootstrap variance check rather than an unweighted $t$-interval dominated by 20-genome noise—and evaluate Brier score across all clusters (Brier does not require both classes to exist inside every cluster, eliminating >=10 per class dropout completely!).

4. Repair C1 (amikacin not-S >= 8) or demote it to partial-identification audit: Never claim C1 superiority from single-point AUROC on the ST-confounded decidable subset alone. Either (a) require M1 to win on worst-case partial-identification Brier/AUROC bounds (or stratified low-LLOQ-panel subsets where censoring does not drop 33% of rows) with a cohort-wide, pre-modeling LLOQ feasibility check, or (b) make M1 > (b) (Brier score across shifted breakpoints) the primary superiority hypothesis—placed before or parallel (via $\alpha$-split) to C2 rather than buried behind a fragile 6-vector gate—and frame amikacin not-S >= 8 as a dedicated censored-target evaluation audit.
