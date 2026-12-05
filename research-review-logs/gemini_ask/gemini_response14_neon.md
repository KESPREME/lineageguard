PLAN_v4 is far more statistically disciplined than most undergraduate projects—and many published bioinformatics papers—because you already reject post-hoc pair dropping, label `U?` honestly, and refuse causal/clinical inflation. Yet as currently written, **PLAN_v4 is engineered to produce a noisy null result and expose your weakest component to peer-review attack**. Three structural defects stand out before any code is written:

1. **Target-label dilution kills every AL arm in rounds 1–5.** With $n_S \approx 3{,}000$, $|A_1| = 10$, raw target weight $W \le 10$, and LightGBM's default `min_child_samples = 20`, target labels contribute at most $3.2\%$ of training loss at $B=10$ and cannot form a single target-specific leaf until at least 20 unweighted target isolates fall in one split. If no arm moves the model at $B \le 50$, LICA vs. random is noise vs. noise.
2. **The residualized $D(S)$ contrast term is a high-risk drag on both performance and novelty.** Optimizing D-optimality over up to 200 mostly neutral `U?` variants with a batch of 10 chases high-leverage outliers, mismatches the tree classifier, and has low odds of beating its own ablation (`A4`). Hanging your novelty on it invites a fatal review.
3. **Hidden statistical-power trap in your Holm plan.** With $N = 6$ organism–drug pairs, the smallest possible one-sided nonparametric pair-level p-value (sign or Wilcoxon signed-rank, even winning 6/6 pairs) is $2^{-6} = 0.0156$, which **cannot beat** Holm's 4-hypothesis threshold of $0.05/4 = 0.0125$.

Below is the full methods audit, ranked literature synthesis, concrete **LICA v5 / Plan v5**, pilot design, and QRP guardrails.

---

## (a) Ranked Techniques from the Literature

Techniques are ranked by **expected gain in pre-registrable positive-result probability on your 8-core CPU box**, balanced against **defensible novelty**. Deep vision methods requiring neural backbones are excluded. All DOIs/arXiv IDs not verified from the brief or primary certainty are explicitly marked `UNVERIFIED`.

| Rank | Technique | Citation | Why It Helps Here | Effort (16-wk / 8-core CPU) | Main Risk |
| --- | --- | --- | --- | --- | --- |
| 1 | **Effective-mass target weighting ($W = n_S/m_0$) + residual/offset transfer (`init_score` / prior-centered L2-logit) + small-leaf LightGBM** | Kuzborskij & Orabona 2013 (`UNVERIFIED`) | Solves target-label dilution immediately at $B=10\text{–}50$; makes the learner actually respond to informative target queries across *all* arms. | Low (1–2 days; shared model wrapper). | Over-weighting noisy early target batches if $m_0$ is too small; must be locked on source LOCO. |
| 2 | **Three-state frozen AMR prior ($K \in \{R^+, N, U?\}$) + predictor–catalogue disagreement $d(x) = \|\bar{p} - \pi_K$** | Domain-specific QBC/disagreement framing; Settles 2009 (`UNVERIFIED`) | Detects **confident cross-lineage mistakes** (source-absent known genes, hitchhiking false positives) that uncertainty-only methods (BALD, Margin, EPIG) are blind to. | Low (already in AMRFinderPlus pipeline). | Weakens on drugs where resistance is mostly uncatalogued (`U?`) or where AMRFinderPlus misses point mutations (K1). |
| 3 | **EPIG (Expected Predictive Information Gain)** | Bickford Smith et al. 2023 (`UNVERIFIED`) | Replaces parameter-space BALD with direct target-pool predictive information gain $I(y; y_* \mid x, x_*, \mathcal{D})$; automatically downweights genetic outliers under shift. | Low (closed-form ensemble matrix ops; milliseconds/round). | Under-explores if the 5-tree ensemble is overconfident on an unseen clade (mitigated by $d(x)$ and FL). |
| 4 | **Submodular Phylogenetic Facility Location (FL) on pool-only genetic similarity** | Wei, Iyer & Bilmes 2015 (`UNVERIFIED`); Nemhauser, Wolsey & Fisher 1978 (`UNVERIFIED`) | Prevents batch redundancy across clonal outbreak clusters while retaining monotone submodularity and $(1 - 1/e)$ greedy guarantee. | Low–Medium (precompute $\|U\| \times \$ similarity matrix once; lazy greedy takes milliseconds). | Pairwise similarity sensitivity to bandwidth $\sigma$; poor genetic distance metric blurs accessory-gene resistance. |
| 5 | **TypiClust (Low-budget density/typicality clustering)** | Hacohen, Dekel & Weinshall 2022 (`UNVERIFIED`) | Strongest low-budget ($B=10\text{–}50$) cold-start strategy; exploits bacterial clonal clusters in Round 0 and serves as a tough non-neural coverage baseline. | Low (k-medoids / hierarchical clustering + kNN density in patristic/SNP space). | Purely unsupervised; cannot focus on rare discordant resistant sub-clones in later rounds. |
| 6 | **Sequential CDmean (Genomic-Selection Optimal Design)** | Rincent et al. 2012 (`UNVERIFIED`); Akdemir & Isidro-Sánchez 2019 (`UNVERIFIED`) | Principled kinship/GRM optimal-design baseline from breeding/genomics; sequential greedy version supports valid $0\text{–}50$ AULC comparison. | Medium (Cholesky/matrix updates on $\|U\| \times \$ GRM; feasible for $or $\|U\| \le 1$). | Assumes linear BLUP/ridge relationship on the GRM; ignores non-linear epistasis and catalogue priors. |
| 7 | **CLUE (Uncertainty-Weighted Clustering for Active Domain Adaptation)** | Prabhu et al. 2021 (`arXiv:2010.08666`) | Closest non-neural active domain adaptation baseline; combines target-space clustering with predictive entropy. | Low (weighted k-means in pool PCoA space). | Sensitive to PCoA dimension and entropy calibration under severe label shift. |
| 8 | **Margin Sampling (Uncertainty Baseline)** | Bahri et al. 2022 (`arXiv:2210.03822`) | Consistently hard to beat in tabular/non-neural AL; essential bar for any positive claim. | Trivial (1 line). | Picks redundant clonal isolates in batches of 10; blind to confident cross-lineage errors. |
| 9 | **BAIT / BADGE (Linear-Member Fisher / Gradient-Embedding Batching)** | Ash et al. 2021 (`arXiv:2106.09675`); Ash et al. 2020 (`arXiv:1906.03671`) | Principled prediction-space alternative to $D(S)$ on the L2-logit member without GPU. | Medium (requires PCA/low-rank $d \le 100$ for Fisher inverse on CPU). | Operates only on the linear member, mismatched to LightGBM splits; duplicates CLUE/EPIG role. |
| 10 | **BBSE / Regularized Target-Prior Recalibration** | Lipton, Wang & Smola 2018 (`arXiv:1802.03916`); Saerens et al. 2002 (`UNVERIFIED`) | Corrects severe prevalence shift ($P_T(Y) \neq P_S(Y)$) to stabilize thresholds and margins. | Low (closed-form confusion-matrix inversion or EM). | Violates $P_T(X \mid Y) = P_S(X \mid Y)$ under lineage shift; can worsen calibration if applied blindly at Round 0. |
| 11 | **Core-Set / k-Center-Greedy** | Sener & Savarese 2018 (`arXiv:1708.00489`) | Pure geometric coverage baseline. | Low. | Notoriously chases lone outlier branches on microbial phylogenies; strictly dominated by TypiClust/FL here. |
| 12 | **Conformal Risk Control (CRC) / Feedback-Shift Conformal** | Angelopoulos et al. (`arXiv:2208.02814`); Fannjiang et al. 2022 (`UNVERIFIED`) | Finite-sample risk control under exchangeability or known shift weights. | High (calibration split + importance weights). | **Cut from core:** invalid under adaptive refitting and starves $B \le 50$ budgets. |

---

## (b) Concrete LICA v5 / Plan v5

### 1. Objective (Clean, Two-Mechanism, Single Monotone-Submodular Function)

**Cut $D(S)$ from the core LICA objective** (answering **Q8**; demote it to one post-core exploratory check). Replace min-max BALD with **rank-normalized EPIG** plus **rank-normalized three-state catalogue disagreement**, unified inside a **single phylogenetic Facility Location objective**:

$$F_{\text{LICA-v5}}(S) = \sum_{j \in U} a_j \max_{i \in S \cup A_r} s_{ij} - \sum_{j \in U} a_j \max_{i \in A_r} s_{ij}$$

where the per-isolate node importance weight $a_j \ge 0$ is frozen at the start of round $r$:

$$a_j = (1 - \gamma)\, \tilde{u}_j + \gamma\, \tilde{d}_j + \varepsilon_0$$

* **$\tilde{u}_j \in [0, 1]$ (Rank-normalized EPIG):** Compute ensemble EPIG on the 5 LightGBM members over unlabeled pool targets $x_* \in U$ (using the mean pairwise predictive mutual information across $U$), then apply empirical percentile rank normalization $\text{rank}(u_j) / |U|$. Percentile ranks eliminate min-max outlier collapse and put $\tilde{u}_j$ and $\tilde{d}_j$ on identical $[0, 1]$ scales.
* **$\tilde{d}_j \in [0, 1]$ (Three-state catalogue disagreement):**
* For graded isolates ($K_j \in \{R^+, N\}$ after candidate-locus screening): compute raw $d_j = |\bar{p}_j - \pi_{K_j}|$, where $\pi_K$ is source-only $P(R \mid K)$ pooled by tier, and percentile-rank $d_j$ among graded pool isolates (with $\tilde{d}_j = 0$ if fewer than 10 graded isolates exist).
* For ungraded/unlisted isolates ($K_j = U?$): **never treat as $N$**. Set $\tilde{d}_j = \tilde{u}_j$ (i.e., weight falls back cleanly to pure model predictive uncertainty without penalizing `U?` isolates relative to graded isolates—a subtle bug in PLAN_v4 where setting $d(x)=0$ for `U?` actually *penalized* `U?` isolates inside FL whenever $D$ was small or off!).


* **$\varepsilon_0 = 0.05$:** Small positive coverage floor ensuring pure phylogenetic representation never collapses to zero even if all weights tie.
* **Only ONE tunable scalar hyperparameter:** $\gamma \in \{0.25, 0.50, 0.75\}$ (default $0.50$), tuned strictly on source LOCO + dev pair and frozen before confirmatory runs.
* **Properties:** Every $a_j > 0$ is frozen within a round and $s_{ij} = \exp(-d_{ij}/\sigma) \ge 0$ ($\sigma = \text{median pairwise pool distance}$), so $F_{\text{LICA-v5}}(S)$ is **strictly monotone submodular**, solved by lazy greedy with a $(1 - 1/e)$ single-round guarantee, and takes **under 0.2 s per round** on CPU.

### 2. Distance Matrix & Tree-Leakage Resolution (Answering Q1)

Instead of relying blindly on a transductive IQ-TREE built jointly on $L_0 \cup U \cup T$, compute **pool-only genetic distances directly on $U$**:

* Primary distance $d_{ij}$: **pool-only Mash/Jaccard distance on public assemblies of $U$** (or **pool-only pairwise core-SNP Hamming distance** on $U$'s rows, excluding $T$ completely). Mash sketches on $U$'s assemblies take seconds and have **zero transductive exposure to $T$**—not even unsupervised sequence exposure!
* Feasible Q1 check on the dev pair: compute Spearman $\rho$ between pruned Yu IQ-TREE patristic distances on $U$ and pool-only SNP/Mash distances on $U$, and verify whether replacing pruned IQ-TREE with pool-only distances changes dev-pair AULC. Using **pool-only Mash/SNP distance as the default** eliminates tree-leakage critiques cleanly at zero cost. (Still disclose that Yu's Roary/core-SNP alignment was constructed jointly across genomes.)

### 3. Locked Feature Set $x$ (Answering Q6 & Q3 RAM Safety)

Lock a **three-block sparse concatenated feature matrix** (no external sign-ups required):

1. **Protected AMRFinderPlus block (never filtered out):** All frozen AMRFinderPlus 4.2.7 / DB `2026-10-29.1` binary gene and point-mutation calls for the species (~50–300 columns). Protecting these columns guarantees *gyrA*/*parC* point mutations (absent from Yu's *E. coli* core alignment) and rare target-only known genes are never dropped by global $\chi^2$ filtering.
2. **Pangenome P/A block:** Top-2,500 Roary clusters selected by weighted variance + weighted $\chi^2$ on $L_0 \cup A_r$ only. Captures accessory/plasmid-borne and uncatalogued resistance loci.
3. **Core-SNP block:** Top-2,500 core-SNP sites selected by weighted variance + weighted $\chi^2$ on $L_0 \cup A_r$ only. Captures chromosomal loci and lineage background.

* **Memory/RAM engineering (15.6 GiB box):** Store SNP and pangenome matrices as `scipy.sparse.csc_matrix` (`uint8` minor-allele encoding) rather than dense `float64` (dense `320,302 × 4,576` float64 is ~11.7 GiB and will OOM across 8 workers). Benchmark peak RSS in Week 1–2 and cap concurrency at 4–6 workers if per-worker RSS exceeds 2 GiB.

### 4. Committee & Shared Small-Sample / Upweighting Settings (Answering Q7)

Applied **identically to every arm**:

* **Committee:** 5 stratified-bootstrap LightGBM models + 1 L2-regularized logistic regression (5/6 LightGBM, 1/6 L2-logit for $\bar{p}$; EPIG computed on the 5 LightGBM members only, never calling the mixed 6-member ensemble Bayesian).
* **Scale-invariant effective-source-mass weighting:** Replace raw $W \in \{1, 5, 10\}$ with **effective source sample size** $m_0 \in \{25, 50, 100\}$:

$$W = \frac{n_S}{m_0}$$



Algebraically, this yields a smooth target-loss mass fraction $\alpha_r = \frac{|A_r|}{|A_r| + m_0}$ at every round (e.g., at $m_0 = 50$: $16.7\%$ target mass at $B=10$, $50\%$ at $B=50$, $66.7\%$ at $B=100$), completely invariant to whether $n_S$ is 400 or 4,000, without the $B=10$ variance blowup of equal-total-mass $W = n_S/|A_r|$.
* **Shared small-sample LightGBM hyperparameters:** `min_child_samples = 5` (never library default 20), `min_sum_hessian_in_leaf = 0.5`, `max_depth = 5`, `num_leaves = 15`, `colsample_bytree = 0.5`, `reg_lambda = 5.0`, `learning_rate = 0.05`, `n_estimators = 200` (with source-only early stopping or fixed 200 trees for determinism).
* **Residual/offset adapter comparison (locked on source LOCO):** Test two shared update families on source LOCO pseudo-targets before freeze: (i) joint retrain with $W = n_S / m_0$, vs. (ii) **frozen source log-odds offset (`init_score = f_S(x)`)** plus regularized target LightGBM residual (`max_depth = 3`, `min_child_samples = 5`, `reg_lambda = 10.0`, `n_estimators = 50`) and prior-centered L2-logit $\min_w \ell_T(w) + \frac{\lambda}{2}\|w - w_S\|^2$. Lock whichever family achieves higher source-LOCO random gain at $B=50$ (subject to K2) and apply it identically to all arms.

### 5. Round-0 Behavior

At Round 0 ($|A_0| = 0$, cold target / warm source), source predictive uncertainty is often badly miscalibrated, whereas **phylogenetic coverage** and **catalogue disagreement** are already valid.

* **LICA v5 Round 0:** Run the same Facility Location objective with **$\tilde{u}_j = 0$** (cold-start coverage + catalogue disagreement only: $a_j^{(0)} = \gamma \tilde{d}_j + (1 - \gamma)\cdot 0.5$, or pure coverage `A_r0` if dev-pair source LOCO prefers it—lock once on dev pair!).
* **Ablation `A_r0`:** Pure phylogenetic coverage ($a_j^{(0)} = 1$) at Round 0, then LICA v5 from Round 1 onward.

### 6. Confirmatory Arm Matrix (Strictly 9 Arms — Answering Q5)

| # | Arm | Role / What It Tests | Change vs. PLAN_v4 |
| --- | --- | --- | --- |
| 1 | **`B0` Source-only** | Zero-shot reference ($B=0$, costs 0 AL rounds). | Kept. |
| 2 | **`B1` Random** | Uniform pool sampling (Primary H1 comparator). | Kept. |
| 3 | **`B2` Phylo-Stratified Random** | Static clonal-cluster stratification without feedback. | Kept. |
| 4 | **`B3` Margin** (`arXiv:2210.03822`) | Pure uncertainty baseline (Primary H2 comparator). | Kept. |
| 5 | **`B4` EPIG** (`UNVERIFIED`) | Target-predictive information gain without FL or catalogue prior. | Kept (was `B6`). |
| 6 | **`B5` CLUE** (`arXiv:2010.08666`) | Active domain adaptation (entropy-weighted clustering in PCoA space). | Kept (`B_CLUE`). |
| 7 | **`B6` TypiClust-Phylo** (`UNVERIFIED`) | Low-budget density/typicality clustering in genetic space. | **Replaces `B14` (D-only).** |
| 8 | **`B7` Sequential CDmean** (`UNVERIFIED`) | Greedy batch genomic-selection optimal design on GRM. | **Replaces one-shot `B_CD**` so $0\text{–}50$ AULC is valid. |
| 9 | **`LICA v5`** | Phylogenetic FL + rank-normalized EPIG + three-state catalogue disagreement. | **Simplified from LICA v4** ($D$ removed). |

**Core Ablations (3, run in Week 12):**

* `A1` (`FL + EPIG`, $\gamma = 0$): isolates value of the three-state catalogue disagreement term $d(x)$.
* `A2` (`EPIG + d(x)` top-$b$ greedy, no FL): isolates value of phylogenetic submodular batch diversity.
* `A_r0` (pure coverage $a_j=1$ at Round 0): isolates value of Round-0 catalogue guidance.
* *(Optional post-core exploratory arm, explicitly labeled non-confirmatory: `LICA v5 + D` and `A4` no-residualization only if time remains in Week 12.)*

### 7. Fixing the Statistical Power & Metadata Gaps (Answering Q2 & Holm Trap)

* **Confirmatory hypothesis family (Holm-corrected, one-sided $\alpha = 0.05$):** Shrink from 4 to **2 primary hypotheses**:
* **H1:** LICA v5 beats Random (`B1`) on primary early-budget nAUPRC-AULC ($0\text{–}50$).
* **H2:** LICA v5 beats Margin (`B3`) on primary early-budget nAUPRC-AULC ($0\text{–}50$).
* Holm thresholds become $0.025$ and $0.05$ (now statistically reachable at $N=6$ pairs, and strongly powered at $N=8$!). Move CLUE, EPIG, TypiClust-Phylo, Sequential CDmean, and `A1` to **pre-specified key secondary comparisons** reported with full paired point estimates and 95% CIs (no hiding).


* **Primary inferential model:** Hierarchical linear mixed-effects model on seed-averaged clade-unit differences $\Delta_{p,c} = \text{LICA}_{p,c} - \text{Comp}_{p,c}$ (24–32 clade-units nested in pair $p$, with random intercepts for species and pair, Kenward–Roger/Satterthwaite $df$), paired with **pair-level descriptive consistency** (all 6–8 pair means, paired sign count, and Hartung–Knapp 95% CI noting shared-species dependence).
* **Q2 BioProject blocking rule (lock in Week 1–2):** Audit BioProject completeness per pair. Block the 70/30 $U/T$ split on connected components of `(within-clade single-linkage genetic cluster) OR (same BioProject)` whenever BioProject is $\ge 80\%$ populated and no single BioProject exceeds $60\%$ of the clade; otherwise split strictly by genetic clusters and report exact BioProject overlap between $U$ and $T$.

---

## (c) PLAN_v4 Components to Cut or Demote

* **Cut Conformal Risk Control (CRC) from the 16-week core (Q4):** Invalid under adaptive refitting without complex feedback-shift reweighting, and splitting $B \le 50$ for calibration starves training; keep empirical FSR and Brier score as clean secondary metrics.
* **Demote residualized log-det $D(S)$ and `B14`/`A4` out of the confirmatory grid (Q8):** High-dimensional D-optimality over 200 mostly neutral `U?` variants chases outliers, mismatches LightGBM, and jeopardizes your primary claim.
* **Cut one-shot `B_CD` of size $B_{\max}$:** Cannot be fairly evaluated on the $0\text{–}50$ AULC trajectory; replace with Sequential CDmean.
* **Cut raw min-max scaling of $I(x)$ and BALD on LightGBM:** Min-max collapses under a single outlier, and parameter-space BALD chases target-shift outliers; replace with rank-normalized EPIG.
* **Cut raw fixed target weights $W \in \{1, 5, 10\}$:** Unscaled by $n_S$, causing severe dilution on large pairs ($n_S \approx 3{,}000$); replace with effective source mass $W = n_S / m_0$.
* **Cut 4-hypothesis Holm testing at $N=6$ pairs:** Mathematically impossible for nonparametric pair tests to reject ($0.0156 > 0.0125$); tighten primary Holm family to H1 (Random) and H2 (Margin) and expand to 8 pairs if the faster LICA v5 loop fits.
* **Demote CRyPTIC ETH post-hoc arm to "strictly stretch / Week 15–16 only if core finishes early":** Risk of derailing writing and polishing for a non-confirmatory post-hoc add-on.
* **Cut default transductive IQ-TREE patristic distances as the primary acquisition metric (Q1):** Replace with leak-free pool-only Mash/SNP distances (keeping pruned IQ-TREE as a Week 1–2 agreement check).

---

## (d) Pair and Budget Rules Decided on Source Data Only

All rules below touch **source clades only** (source-clade leave-one-clade-out, **source LOCO**). Confirmatory target clades ($U$ and $T$) are never inspected for eligibility beyond assembly availability and minimum sample counts.

### 1. Source-LOCO Headroom & Eligibility Rules (Answering Q9)

Run fast source-LOCO (zero-shot transfer + within-clade 5-fold oracle CV, no AL loop yet—under 1 hour on 8 cores) across all pairs passing assembly/AMRFinderPlus K1 and count checks ($\ge 3$ target clades with $N_{\text{pool}} \ge 150$, $\ge 40$ R and $\ge 40$ S):

* **Transfer window (nAUPRC-aligned, plus AUROC cross-check):** Median source-LOCO zero-shot transfer **AUROC $\in [0.58, 0.88]$** AND **nAUPRC $\in [0.15, 0.85]$**.
* **Learnable headroom gate (crucial addition to Neon's rule):** Median source-LOCO **oracle gap** $(\text{nAUPRC}_{\text{within-clade CV}} - \text{nAUPRC}_{\text{zero-shot}}) \ge 0.10$. Screening on zero-shot AUROC alone can admit noisy, unlearnable pairs (e.g., zero-shot 0.65, within-clade ceiling 0.68); requiring an oracle gap of at least $0.10$ ensures real learnable shift exists.
* **Update-rule responsiveness gate (K2 refined):** On source-LOCO pseudo-targets, random sampling at $B=50$ with the locked shared update rule raises nAUPRC by $\ge 0.03$ over $B=0$.
* **Selection:** Rank eligible pairs by **species/drug-class diversity first** (at least 4 species, at most 2 pairs per species), then by descending source-LOCO oracle gap. Target **8 pairs** if Week 2 per-species AMRFinderPlus runtime benchmarks (Q3) confirm total wall time under 35 h; otherwise lock **6 pairs**.

### 2. Does *E. coli*–Ciprofloxacin Stay Rank 1 and the Pilot Pair?

* **Do NOT hard-code *E. coli*–ciprofloxacin as Rank 1.** Once you include AMRFinderPlus *gyrA*/*parC* point mutations in $x$, fluoroquinolone resistance in *E. coli* is heavily oligogenic and will likely sit near a zero-shot ceiling (AUROC $> 0.92$), failing the headroom gate! Let the locked source-LOCO screen decide its fate objectively.
* **Pilot pair:** Do **not** use a ceiling-saturated pair as your AL pilot. In Days 1–3 of Week 1, run the 30-minute source-LOCO headroom screen on 3 candidate pairs (*E. coli*–ciprofloxacin, *K. pneumoniae*–gentamicin, *S. aureus*–erythromycin) and pick the **highest-headroom non-confirmatory development pair** (e.g., *E. coli*–ampicillin or *K. pneumoniae*–gentamicin if held out as dev, or *E. coli*–ciprofloxacin *only* if its source-LOCO AUROC falls inside $[0.58, 0.88]$ with oracle gap $\ge 0.10$).

### 3. Primary vs. Secondary Budget Windows (Answering Q10)

* **Primary endpoint:** Early-budget **nAUPRC-AULC over $B \in \{0, 10, 20, 30, 40, 50\}$** (trapezoidal area divided by 50), unclipped, paired $\text{LICA v5} - \text{comparator}$. Every eligible clade satisfies $B_{\max} = \min(100, \lfloor 0.35|U| \rfloor) \ge 50$ (requiring $N_{\text{pool}} \ge 143$, rounded cleanly to **$N_{\text{pool}} \ge 150$**), so all clades share an **identical primary horizon**.
* **Key secondary endpoints:** Full-budget **nAUPRC-AULC ($0\text{–}B_{\max}$)**, **AUROC-AULC ($0\text{–}50$)**, **Brier-AULC ($0\text{–}50$)**, and **empirical FSR** at pre-frozen source thresholds (checkpoints $B = 20, 50, B_{\max}$).
* **Why lock $0\text{–}50$ now:** Reference labs phenotyping an emerging clade care about the first 10–50 isolates; past $B=60$, active learners converge toward random as $|A_r|/|U|$ nears 35%, diluting genuine early gains.

### 4. Shared $W$ and Small-Sample Settings

* Tune $m_0 \in \{25, 50, 100\}$ (giving $W = n_S/m_0$) and `min_child_samples` $\in \{3, 5, 10\}$ plus update family (joint weighted retrain vs. `init_score` residual adapter) **strictly on source LOCO + dev pair** for Random (`B1`) and Margin (`B3`) jointly (never optimizing specifically for LICA!), lock a single global setting across all confirmatory pairs and all 9 arms, and freeze under `lgal-freeze1`.

---

## (e) Post-Revision Probability Estimates (Judgements Only)

*All figures below are expert methodological **judgements**, not empirical measurements.*

| Outcome | Plan v4 (Prior Baseline) | Plan v5 (After Changes) | Brutally Honest Reasoning |
| --- | --- | --- | --- |
| **Novelty holds in peer review — Narrow claim** *(WGS AMR phenotype AL under held-out lineage shift with frozen three-state biological prior)* | 70–80% | **75–85%** | Cutting the brittle $D(S)$ claim removes the biggest reviewer target while tightening focus on what *is* genuinely distinct: phylogenetic coverage + three-state biological prior (`U?` $\neq$ `N`) under WGS lineage shift. |
| **Novelty holds in peer review — Broad claim** *(New general AL algorithm)* | 45–55% | **20–30%** | Even lower—and that is *good*. Facility Location + EPIG + prior disagreement is a domain-grounded synthesis, not a new theoretical AL paradigm. Do not sell it as one. |
| **LICA v5 beats Random (`B1`) by $\ge 0.01$ nAUPRC-AULC ($0\text{–}50$) on most pairs ($\ge 50\%$)** | 30–40% | **60–75%** | Fixing target-label dilution ($W=n_S/m_0$, `min_child_samples=5`), screening out zero-headroom pairs on source LOCO, focusing on $B=0\text{–}50$, and preventing clonal batch redundancy via FL + EPIG + $d(x)$ give AL real room to work. Main residual risk: on some pairs, simple label-shift recalibration or random coverage already captures most of the learnable gap. |
| **LICA v5 beats BOTH Random (`B1`) and Margin (`B3`) on primary endpoint** | 15–25% | **35–50%** | Margin is brutally strong on tabular data once batch size is modest and dilution is fixed. LICA v5's edge over Margin depends on two real microbial phenomena: (i) clonal redundancy hurting top-10 Margin batches, and (ii) confident cross-lineage errors where $d(x)$ rescues Margin. Honest odds are a coin flip or slightly below—prepare the paper so a clean win over Random + tie/small win over Margin + informative ablations is still publishable. |
| **Contrast term $D(S)$ helps on its own (`LICA+D` $>$ `LICA v5` and beats `A4`) if kept** | 10–20% | **10–15%** | Unchanged/slightly lower once `LICA v5` is already clean. 200-column linear log-det on noisy `U?` variants has almost no plausible path to beating a lean FL+EPIG+$d(x)$ learner at $B=50$. |

---

## (f) Strongest Defensible Novelty Framing, Title, Closest Work & Wording Rules

### Title

**LineageGuard-AL: Phylogeny- and Catalogue-Guided Active Learning for Whole-Genome AMR Phenotype Prediction Under Lineage Shift**

*(Alternative, even sharper if you want benchmark framing in case H2 is close:)*
**Active Phenotyping Across Unseen Bacterial Lineages: Evaluating Phylogeny- and Catalogue-Guided Query Strategies for Whole-Genome AMR Prediction**

### Strongest Defensible Novelty Framing

Frame the contribution as a **pre-registered domain-adapted active learning framework and rigorous cross-lineage benchmark** for WGS-based AMR prediction—not a new general-purpose ML theorem. Specifically, your defensible contribution rests on three interlocking domain realities ignored by off-the-shelf AL:

1. **Clonal non-i.i.d. target pools** (requiring phylogenetic submodular coverage to avoid redundant outbreak-cluster queries at low budgets $B \le 50$).
2. **Asymmetric biological prior knowledge with explicit epistemic abstention** (a frozen three-state AMRFinderPlus prior where unlisted variants remain `U?`, never `N`, surfacing confident cross-lineage model–catalogue disagreements invisible to pure uncertainty sampling).
3. **Strict leakage-resistant, pre-registered evaluation** across multiple species and drug classes with shared transfer-adapted learners and negative-result transparency.

### Draft "Closest Work" Paragraph

> Prior active learning and optimal design studies address adjacent problems but do not evaluate sequential isolate-level phenotyping for whole-genome AMR prediction under held-out lineage shift. In microbial genomics, BASS-GWAS (Helekal et al. 2026, doi:10.64898/2026.08.26.747358) uses adaptive sampling to map causal resistance loci rather than to accelerate predictive adaptation of a genotype-to-phenotype classifier on an unseen lineage. In active domain adaptation, CLUE (Prabhu et al. 2021, arXiv:2010.08666) combines uncertainty weighting with target-space clustering, primarily in deep vision benchmarks lacking clonal phylogenetic structure or curated mechanistic priors. In quantitative genetics and genomic selection, CDmean (Rincent et al. 2012 [`UNVERIFIED`]; Akdemir & Isidro-Sánchez 2019 [`UNVERIFIED`]) optimizes training-set design from a genomic relationship matrix under linear mixed-model assumptions, without sequential predictive feedback or mechanistic catalogue priors. Closest in application, Kutlu, Colak, and Colak (2026, doi:10.3390/antibiotics15111068) apply active label acquisition to AMR prediction under cross-site shift using MALDI-TOF mass spectra rather than whole-genome sequences, phylogenetic structure, or genetic resistance catalogues; conformal AMR studies similarly focus on non-WGS data (Corvelo Benz et al. 2025, doi:10.1177/15578666251396558; Inda-Díaz et al. 2026, doi:10.1128/mbio.03431-25). Our study complements these lines by benchmarking phylogeny- and catalogue-guided sequential acquisition on public WGS cohorts (Yu, Wheeler, and Barquist 2025, doi:10.1371/journal.pbio.3003539) under strict cross-clade transfer.

### Wording Rules

* **You MAY use:** *"To our knowledge in the indexed sources searched (PubMed, Europe PMC, arXiv, Crossref, OpenAlex, IEEE Xplore as of November 2026), no prior pre-registered study benchmarks..."*; *"domain-specific synthesis"*; *"under held-out lineage shift"*; *"associated with"*; *"improves cross-lineage predictive ranking"*; *"three-state frozen catalogue prior treating unlisted variants as uncertain (`U?`) rather than neutral"*.
* **You MUST NOT use:** *"first"*, *"first benchmark"*, *"novel optimal-design criterion"*, *"proves"*, *"causes"*, *"causal resistance discovery"*, *"clinically validated"*, *"ready for clinical deployment"*, *"guarantees FSR control"*, *"Bayesian ensemble"* (when including the L2-logit), *"zero-leakage"* (given Yu's jointly built Roary/core alignment—say *"target-label-free and pool-only distance computation, with disclosed upstream alignment transductivity"*).

---

## (g) Minimal 1–2 Week One-Pair Go/No-Go Pilot (8-Core / 15.6 GiB Box)

**Zero confirmatory target labels touched.** The entire pilot runs on **source-LOCO pseudo-targets** (holding out one *source* clade at a time inside the development pair), plus a 25-genome multi-species AMRFinderPlus timing benchmark.

* **Days 1–2 (Plumbing, RAM & Headroom Audit — Q2, Q3, Q9):**
1. Benchmark AMRFinderPlus 4.2.7 on 5 assemblies per candidate species (25 genomes total, ~5 min wall) to get measured per-species runtimes for Q3.
2. Audit BioProject completeness (Q2) on candidate pairs.
3. On the BV-BRC *E. coli*–ciprofloxacin subset **and** one non-fluoroquinolone candidate (e.g., *K. pneumoniae*–gentamicin or *S. aureus*–erythromycin), run AMRFinderPlus on the smaller candidate (~1,500–2,900 genomes, ~3–6 h on 8 cores) and compute **source-LOCO zero-shot vs. within-clade CV** using the sparse 3-block feature set $x$.
4. **Pilot pair selection:** Choose the pair whose source-LOCO zero-shot AUROC lies in $[0.58, 0.88]$ and oracle gap $\ge 0.10$. (If *E. coli*–ciprofloxacin is at ceiling $>0.90$ AUROC once *gyrA* is added, you immediately confirm Neon's warning on Day 2 and pivot the pilot—and Rank 1—to the headroom-passing pair!)


* **Days 3–10 (Mini-AL Pilot on Source-LOCO Pseudo-Targets Only):**
* **Units:** 3 source clades held out one-by-one as pseudo-targets (each split 70/30 into pseudo-pool $U'$ and pseudo-test $T'$ by single-linkage clusters).
* **Arms (5):** `B0` Source-only, `B1` Random, `B3` Margin, `B6` TypiClust-Phylo, `LICA v5` (plus quick grid over $m_0 \in \{25, 50, 100\}$ and `init_score` residual adapter on `B1`/`B3` only to lock the shared update rule).
* **Seeds & Budget:** 5 seeds, batch $b=10$, rounds $0\text{–}5$ ($B \in \{0, 10, 20, 30, 40, 50\}$). Total: $3 \times 4 \times 5 \times 5 = 300$ rounds ($\approx 20\text{–}40$ min wall time on 8 cores!).
* **Endpoints logged:** Primary `nAUPRC-AULC (0–50)`, `AUROC-AULC (0–50)`, `Brier-AULC (0–50)`, peak worker RSS (GiB), wall time/round, and Spearman $\rho$ between pruned IQ-TREE and pool-only Mash/SNP distance (Q1).


* **Pre-Declared Go / Pivot / Stop Rules:**
1. **Engineering Go:** Peak worker RSS $\le 2.5$ GiB (safe for 4–6 parallel jobs), round runtime $\le 10$ s/core, and projected full 6-to-8-pair annotation + AL wall time $\le 40$ h. *If fail:* optimize sparse storage/workers before Week 3.
2. **Learning-Curve Go (K2 check):** Locked shared update rule gives `B1` (Random) $\ge +0.03$ nAUPRC gain at $B=50$ over `B0` on at least 2 of 3 pseudo-target clades. *If fail:* switch from weighted retrain to `init_score` residual adapter (or vice versa); if both fail, that pair fails K2 and is dropped before freeze.
3. **AL Signal Go (K4 check):** `LICA v5` beats `B1` (Random) on mean pseudo-target `nAUPRC-AULC (0–50)` by $\ge +0.005$ (or beats `B1` on $\ge 2/3$ pseudo-target clades) **and** at least matches `B6` (TypiClust-Phylo). *If fail:* inspect whether the failure is from $\gamma$, EPIG calibration, or feature dilution; permit **one** logged design iteration on the same pseudo-target dev pair before Week 9 freeze—never on confirmatory targets.



---

## (h) Questionable Research Practices (QRPs) to Avoid Under Supervisor Pressure

When a supervisor wants "positive numbers in the paper," the pressure is rarely to fabricate data outright—it is to commit subtle **garden-of-forking-paths** distortions that ruin scientific validity. Lock hard guardrails against these eight specific QRPs:

1. **Post-hoc pair pruning ("outlier exclusion"):** Dropping a confirmatory pair *after* seeing negative LICA results by retroactively claiming "that species had noisy labels" or "was near a ceiling." *Guardrail:* All pair exclusions (K1, K2, headroom) happen strictly on source-LOCO before touching $T$; every frozen confirmatory pair stays in the main table.
2. **Metric and budget-window shopping:** Switching primary endpoint between $0\text{–}50$ and $0\text{–}100$, or switching from nAUPRC to AUROC/Brier/F1 after viewing confirmatory learning curves. *Guardrail:* Commit `lgal-freeze1` (timestamped Git tag + OSF/Zenodo or institutional PDF hash) with $0\text{–}50$ nAUPRC-AULC locked before running confirmatory scripts.
3. **Asymmetric model tuning (giving LICA better defaults than baselines):** Tuning `min_child_samples`, $m_0$, or `init_score` so LICA wins while leaving Margin/Random on diluted LightGBM defaults. *Guardrail:* Lock the shared model update rule exclusively on `B1`/`B3` source-LOCO curves before running LICA, and enforce identical code paths for refitting across all 9 arms.
4. **Seed cherry-picking or post-hoc seed expansion:** Running 10 seeds, seeing $p = 0.06$, and running 20 more seeds (or reporting "best seed"). *Guardrail:* Fix 10 deterministic seeds in the config file before freeze; always average across all 10 seeds first.
5. **Silent HARKing (Hypothesizing After Results are Known):** If LICA beats Random but ties Margin, rewriting the paper to pretend Margin was never a primary comparator, or promoting a lucky secondary checkpoint ($B=20$) to "primary." *Guardrail:* Report H1 and H2 prominently with exact pre-registered status; distinguish *confirmatory* from *exploratory* findings in headings and captions.
6. **Ablation hiding:** Omitting `A1` ($\gamma=0$) if catalogue disagreement does not help, or hiding `TypiClust-Phylo` if pure phylogenetic coverage matches LICA. *Guardrail:* Pre-commit the exact table schema containing all 9 arms and all 3 core ablations; a null ablation is an honest, publishable mechanistic finding ("phylogenetic coverage drives 80% of the gain; catalogue disagreement adds value specifically on pairs with source-absent known genes").
7. **Using `T` indirectly in preprocessing or tree/feature filtering:** Running PCA/PCoA, median distance $\sigma$, Mash normalization, or variance filtering on $U \cup T$ instead of $U$ alone. *Guardrail:* Write an automated unit test in Week 1 asserting `set(T_ids).isdisjoint(feature_selector_ids)` and `set(T_ids).isdisjoint(pool_distance_ids)`.
8. **Managing the supervisor proactively (the human guardrail):** Show your supervisor **before Week 9** that a pre-registered, leakage-free benchmark with honest mixed/positive results publishes *far* better in *Bioinformatics* / *TCBB* than a suspiciously perfect 6/6 paper that collapses under reviewer ablation requests—and explain that your source-LOCO headroom screen + dilution fix is the *legitimate* way to maximize real positive signal.

---

## Plan v5 Delta (Add / Cut / Change)

### Add

* **Add `min_child_samples = 5` + regularized small-leaf LightGBM defaults (shared across all arms):** Prevents LightGBM from ignoring 10–30 newly acquired target isolates.
* **Add scale-invariant target weighting $W = n_S / m_0$ ($m_0 \in \{25, 50, 100\}$) + `init_score` residual-adapter comparison on source LOCO:** Eliminates $n_S$-dependent target dilution in rounds 1–5.
* **Add protected AMRFinderPlus feature block concatenated with top-2,500 pangenome P/A + top-2,500 core SNPs (sparse `uint8`):** Fixes *gyrA* omission in Yu's core alignment, prevents global $\chi^2$ from dropping rare target resistance genes, and avoids 15.6 GiB RAM OOM.
* **Add source-LOCO headroom gate (AUROC $\in [0.58, 0.88]$, nAUPRC $\in [0.15, 0.85]$, oracle gap $\ge 0.10$):** Eliminates ceiling-saturated and unlearnable pairs using source data only.
* **Add `B6` TypiClust-Phylo to the 9-arm matrix:** Provides the essential low-budget ($B=10\text{–}50$) genetic-coverage baseline.
* **Add Week 1–2 source-LOCO one-pair pilot + 25-genome multi-species runtime/RAM benchmark:** Validates headroom, dilution fix, memory footprint, and AL signal without consuming confirmatory labels.
* **Add deterministic BioProject-blocking completeness rule ($\ge 80\%$ populated, max single project $\le 60\%$):** Resolves Q2 cleanly before freeze.

### Cut

* **Cut Conformal Risk Control (CRC) from the 16-week core:** Statistically invalid under adaptive refitting and starves low budgets ($B \le 50$).
* **Cut $D(S)$ (residualized 200-D log-det) and `B14` from the core LICA objective and confirmatory matrix:** Low probability of helping (10–15%), mismatches LightGBM, slows rounds, and weakens novelty.
* **Cut one-shot `B_CD` of size $B_{\max}$:** Incompatible with the $0\text{–}50$ AULC trajectory.
* **Cut raw min-max scaling and LightGBM BALD:** Outlier-sensitive scaling and parameter-space outlier chasing under shift.
* **Cut raw fixed target weights $W \in \{1, 5, 10\}$:** Fails to scale with $n_S$, diluting target mass to $\sim 3\%$ on large pairs.

### Change

* **Change primary endpoint to early-budget `nAUPRC-AULC (0–50)` (with `0–B_max` as key secondary) and standardize $N_{\text{pool}} \ge 150$:** Matches realistic lab budgets, peaks AL signal before saturation, and unifies primary horizon across all clades.
* **Change LICA objective to single monotone-submodular Facility Location with rank-normalized EPIG + rank-normalized three-state catalogue disagreement (`U?` falls back to $\tilde{u}_j$, never penalized as 0):** Reduces four arbitrary terms to one tunable scalar $\gamma$.
* **Change `B_CD` to Sequential CDmean:** Enables valid $0\text{–}50$ AULC comparison for the genomic-selection baseline.
* **Change default acquisition distance from pruned transductive IQ-TREE to pool-only Mash/SNP distance (with IQ-TREE agreement check on dev pair):** Eliminates unsupervised tree-leakage critiques.
* **Change confirmatory Holm family from 4 hypotheses to 2 (H1 vs. Random, H2 vs. Margin), paired with a clade-nested mixed model + pair-level reporting (and target 8 pairs if runtime allows):** Fixes the mathematical impossibility of $2^{-6} = 0.0156 > 0.0125$ at $N=6$ pairs.
* **Change *E. coli*–ciprofloxacin from hard-coded Rank 1 to source-LOCO-screened candidate:** Prevents anchoring the project on a likely fluoroquinolone ceiling pair once AMRFinderPlus *gyrA* calls are included.