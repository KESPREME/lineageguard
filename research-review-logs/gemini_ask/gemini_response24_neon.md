`LineageGuard-BP r3` is close to a lockable internal development protocol, but **not yet lockable**. The Holm/IUT algebra is sound in principle, yet four concrete specification and inference blockers remain—most critically, Claim B (`M1 vs b` on Brier) is currently undefined because `(b)` has no probability model, and a 0.5–1.0 dilution offset bug will silently sabotage `M1`'s Brier score.

## 1. Is the Holm/IUT Scheme Valid?

- **FWER math: Yes, conditionally.** Defining Claim A's $p$-value as $p_A = \max(p_{\text{AUC}}, p_{\text{BSS}})$ is a valid Intersection-Union Test under arbitrary dependence between AUROC and BSS (Berger 1982, Technometrics 24:295–300). Applying Holm's step-down procedure across $\{p_A, p_B\}$ at one-sided $\alpha = 0.025$ (test $\min(p_A, p_B) \le 0.0125$; if rejected, test $\max(p_A, p_B) \le 0.025$) preserves FWER $\le 0.025$ (Holm 1979, Scand J Stat 6:65–70).

- **Blocking gap 1 (Broken validity of the underlying $t$-test):** Holm/IUT only preserves FWER if the marginal $p$-values $p_{\text{AUC}}, p_{\text{BSS}}, p_B$ are valid. In 9-fold leave-one-cluster-out CV, every fold pair shares **7/9 (78%)** of training clusters, and the 9 `fastbaps` clusters sit inside only 4 major clades (shared genetic backgrounds and epidemic plasmids). Training-fold overlap induces positive correlation across cluster scores, biasing the naive cluster-variance estimator downward and making $df=8$ $t$-intervals—and unweighted jackknife/bootstrap over the 9 fold scores—anticonservative (Bengio & Grandvalet 2004, JMLR 5:1089–1105; Bates, Hastie & Tibshirani 2024, JASA 119:1434–1445).

- **Blocking gap 2 (Mismatched power):** Your power figures (`0.75 / 0.42 / 0.18` at SD `0.02 / 0.03 / 0.05`) are for a **single unadjusted** test at $\alpha = 0.025$ ($t_{0.975,8} = 2.306$). If Claim B fails (or Claim A must pass Holm step 1 at $\alpha/2 = 0.0125$, $t_{0.9875,8} = 2.752$), single-endpoint power drops to **`0.61 / 0.29 / 0.11`**—and Claim A is an **IUT**, so its true power is strictly $\le \min(\text{Power}_{\text{AUC}}, \text{Power}_{\text{BSS}})$.

## 2. Is Equal Weighting with 9 Clusters Defensible?

- **As a target estimand: Yes.** Your 3 largest `fastbaps` clusters (`610 + 576 + 425 = 1,611`) comprise **71.3%** of the cohort; genome-weighting collapses effective cluster count to $G_{\text{eff}} = (\sum n_g)^2 / \sum n_g^2 = 5.26$. Equal weighting properly targets lineage-level generalization rather than outbreak-sampling frequency.

- **Blocking flaw (Monomorphic / sparse-class clusters break AUROC):** Even with $\min n_g = 69$, clonal K. pneumoniae clusters routinely have **0 positives** (or 1–3 positives) for amikacin $R \ge 16$ or a specific aminoglycoside cutoff.

- If any cluster-vector cell is monomorphic, AUROC is `NaN`—violating "all 2,259 genomes scored once," dropping `df` below 8, or forcing clusters to average different drug subsets (breaking exchangeability and misaligning Claim A's AUROC and BSS cluster sets).

- If a 69-genome cluster has 1–3 resistant isolates, its AUROC SE exceeds `0.15`, injecting heavy-tailed variance under equal weights that corrupts $t$-interval normality and blows up cross-cluster SD.

- (Audit check before freezing: count positives/negatives per fastbaps cluster for every candidate threshold—you can check label counts on metadata without touching models, or pre-specify the exact fallback rule.)

## 3. Does Any Selection or Leakage Flaw Remain?

- **Outcome-informed drug selection (disclosed, non-blocking for internal dev):** Freezing pip-tazo out after seeing v6.0 AUROC `0.548` (while retaining the three aminoglycosides whose v6.0 AUROCs `0.847–0.972` were already observed) precludes confirmatory Type I error claims. Labeling the study a **pre-registered internal development study** and disclosing the v6.0 exposure is the right mitigation.

- **Blocking leakage 1 (Fixed per-vector BSS reference):** If the "fixed per-vector reference" $\text{BS}_{\text{ref}, v} = \bar{y}_v(1-\bar{y}_v)$ is computed across all 2,259 genomes, it uses held-out cluster labels. Define $\text{BS}_{\text{ref}, v}$ strictly from training folds (e.g., $\hat{\pi}_{\text{train},-g,v}(1-\hat{\pi}_{\text{train},-g,v})$), which never divides by zero on monomorphic test clusters and has zero test leakage.

- **Blocking leakage 2 (Unspecified hyperparameter / early-stopping loop):** r3 does not state where `M1`, `a1`, and `b` tune tree depth, iteration count, and `aft_loss_distribution_scale`. Any tuning or early stopping on the held-out `fastbaps` cluster is fatal leakage; tuning on Dev-856 uses pan features rather than AMRFinderPlus. Lock default hyperparameters or mandate **inner group-CV strictly inside the 8 training clusters**.

## 4. Is Brier-Skill NI at `0.03` Sensible?

- **Margin tightness: Yes, defensible against biocreep.** At global prevalence $\pi \in [0.15, 0.50]$, $\text{BS}_{\text{ref}} \in [0.13, 0.25]$, so `0.03` BSS equals a raw Brier difference of `0.004–0.0075`. On gentamicin ($\text{BSS} \approx 0.80\text{--}0.90$) and amikacin ($\text{BSS} \approx 0.40\text{--}0.55$), that preserves `>93%` of comparator skill—strict and credible.

- **Blocking risk (Unmodeled BSS variance & power):** Unlike AUROC, Brier score is sensitive to clade-level calibration/intercept shifts across held-out lineages; cross-cluster SD of $\Delta \text{BSS}$ is often 2–3$\times$ larger than AUROC SD. You checked power only for AUROC (`0.02`), not for BSS (`0.03`). If $\text{SD}(\Delta\text{BSS}) \ge 0.05$, Claim A's BSS leg has power `<0.35` at $\alpha = 0.025$ (`<0.22` at $\alpha = 0.0125$), turning the IUT into a built-in null.

## 5. Fatal Omissions Not Yet Addressed

- **Claim B (`M1 vs b` Brier superiority) is undefined:** Bound-substitution regression `(b)` outputs a point MIC $\hat{y}_b(x)$, not a probability $p_b(b \mid x)$. Without a pre-specified, training-fold-only probability conversion for `(b)` (e.g., Gaussian/logistic CDF matching `M1`'s family with training-fold OOF residual scale $\hat{\sigma}_b$, or empirical OOF residual CDF), Claim B cannot be computed—and any ad-hoc wrapper turns it into a strawman.

- **Discrete-MIC interval encoding vs. latent breakpoint offset ($\delta$) will silently break `M1`'s Brier score:** Under two-fold microbroth dilution, an observed `MIC = c` means true continuous $\text{MIC} \in (c/2, c]$. Therefore, the event `observed MIC >= b` corresponds to `true MIC > b/2` ($\log_2 \text{MIC}_{\text{true}} > \log_2 b - 1$), **not** $\log_2 \text{MIC}_{\text{true}} \ge \log_2 b$. This constant shift leaves AUROC invariant ("grid offset is a constant"), **but shifts `M1`'s raw probabilities $p(b \mid x)$ by 0.5–1.0 dilution**, destroying Brier NI unless the interval encoding $[L_i, U_i]$ and threshold cutoff $b_{\text{latent}}$ are mathematically aligned and pre-specified.

- **Ambiguous `M1` / `M1-E` ensemble specification & exact vector list:**

- Averaging seeds on location $T$ (`mean(T_s)`) versus averaging predicted probabilities (`mean(p_s)`) produces different Brier scores by Jensen's inequality, and you do not specify how $\hat{\sigma}$ is aggregated across seeds or what `M1-E` is (if `M1-E` is a distinct model variant, it must not be chosen post-hoc).

- Freeze the exact threshold vector list (e.g., the 5 deduplicated current CLSI + EUCAST R vectors: gent $\ge 4, \ge 8$; tobra $\ge 4, \ge 8$; amik $\ge 16$; plus whether old CLSI R vectors are included) and the 3 control drugs (meropenem, imipenem, cefepime—verify their breakpoints before locking).

- Minor formula fix on the C1 audit: the sharp width for mean Brier difference $\text{BS}(M1) - \text{BS}(a1)$ over $N$ rows with undecidable set $U$ is $\frac{2}{N}\sum_{i \in U} \vert{}p_{1i} - p_{2i}\vert{}$ (make sure the $1/N$ normalization is in code).

**VERDICT: REVISE**

- **Specify `(b)`'s probability mapping and lock `M1`'s interval-to-cutoff alignment ($\delta$):** Define how `(b)` converts $\hat{y}_b(x)$ to $p_b(b \mid x)$ strictly via training-fold OOF residuals (same distributional family as `M1`, or empirical OOF residual CDF). Mathematically align `M1`'s interval encoding `(c/2, c]` with $b_{\text{latent}} = \log_2(b) - 1$ (or explicitly verify exact equivalence on a synthetic two-fold dilution simulation before running real data), and freeze `M1` seed aggregation (recommend averaging predicted probabilities $\bar{p}(b \mid x) = \frac{1}{S}\sum_s p_s(b \mid x)$, which is a strictly proper linear pool, and drop or separate `M1-E`).

- **Pre-specify the exact handling of monomorphic / sparse-class `fastbaps` clusters for AUROC:** Audit class counts per cluster across your frozen threshold list before running any model. Pre-register a deterministic rule (e.g., if any cluster has `<1` positive or negative on a vector, either compute **pooled out-of-fold AUROC with cluster-bootstrap CIs** alongside cluster-averaged BSS, or restrict the cluster-mean AUROC cell list identically across all models and explicitly verify how many clusters remain eligible per drug).

- **Remove BSS reference leakage and lock inner-CV tuning:** Compute $\text{BS}_{\text{ref}}$ strictly from training-fold prevalence $\hat{\pi}_{\text{train},-g,v}(1-\hat{\pi}_{\text{train},-g,v})$, and specify that all hyperparameters, early stopping, and AFT scale parameters are either fixed a priori or tuned strictly via inner group-CV inside the 8 training clusters.

- **Correct the power statement and disclose LOCO correlation:** Replace the single-test $\alpha = 0.025$ power claim with honest Holm step-1 ($\alpha = 0.0125$: `0.61 / 0.29 / 0.11` for AUROC) and joint IUT caveats, and explicitly state in the protocol that $df=8$ LOCO $t$-intervals are **approximate** due to 7/9 training-fold overlap and within-clade cluster correlation (matching your "internal development study" framing rather than overclaiming exact Type I error control).

- **Freeze the exact deduplicated threshold list and verified control breakpoints** (gentamicin, tobramycin, amikacin; meropenem, imipenem, cefepime) and normalize the C1 sharp Brier difference bound width by $1/N$ before locking `r3`.
