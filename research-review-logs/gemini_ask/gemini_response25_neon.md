`PLAN r4` is **not yet lockable** as an internal development protocol, though it is one surgical edit pass away. (Two fair corrections accepted upfront: your `0.24` BSS power at $\alpha = 0.0125, df = 8, \text{SD} = 0.05$ is exact, and my prior BSS levels and nested 4-clade claim were unsourced.)

Three blocking flaws remain; two can directly alter a claim's $p$-value, and the third alters claim wording.

## Blocking Flaws

### 1. Run-Time `>=10 pos / >=10 neg` Collides with Two-Stage Pooling `[Changes p-value of A & B]`

- Under `>=10 pos` and `>=10 neg` applied per cluster-vector at run-time, a high-prevalence drug like tobramycin (77% R) can disqualify small clusters (`69, 77, 77`) on tobramycin while keeping them on gentamicin or amikacin.
- `r4` does not specify whether a partially eligible cluster:
  - **Averages only its surviving drugs** (breaks the estimand: large clusters average 3 drugs while small clusters average 1–2 drugs, silently upweighting gentamicin/amikacin and creating heteroscedastic, non-exchangeable cluster scores), OR
  - **Drops entirely** from the pooled $t$-test (collapses $G$ and $df$ across all drugs because of one drug's prevalence).
- There is also no pre-specified **minimum-$G$ floor** (e.g., if dropout leaves $G \le 4$, running a $df \le 3$ $t$-test is meaningless) and no rule if one drug loses nearly all clusters. Because options (1) and (2) yield different cluster means, different $G$, and different $df$, this directly changes the $p$-values of Claims A and B.

### 2. Incomplete `(b)` Specification & Claim B Scale Ambiguity `[Changes p-value & wording of B]`

- **Unspecified bound-substitution mapping:** `r4` gives $P_b(\text{rep} \ge r) = 1 - \Phi((\log_2 r - 0.5 - \hat{y}_b)/\hat{\sigma}_b)$ without freezing the exact numeric substitution for censored rows (`<= c` mapped to $\log_2 c$ vs. $\log_2(c/2)$; `> c` mapped to $\log_2 c$ vs. $\log_2(2c)$). Changing `> c` from $c$ to $2c$ shifts $\hat{y}_b$ by a full dilution and directly alters Claim B's $p$-value.
- **Unverified uncensored parity & distribution confounding:** You unit-tested `M1` against oracle Brier on synthetic two-fold dilution data, but did not state the same unit test for `(b)` on uncensored synthetic data—without it, `(b)` may carry an unintended cutoff/scale handicap. In addition, if `M1` tunes `aft_loss_distribution` over `{normal, logistic, extreme}` while `(b)` is fixed to Gaussian $\Phi$, Claim B confounds interval censoring with parametric tail family, invalidating a pure censoring-benefit wording.
- **Claim B metric scale:** Claim A specifies **BSS** (normalized by training-fold $\text{BS}_{\text{ref}}$), whereas Claim B says **Brier superiority**. Averaging raw Brier vs. BSS across vectors with different prevalences weights vectors differently and can flip a borderline $p$-value.

### 3. Broken Sensitivity-Check Math & Undefined `"Robust / Not Robust"` Rule `[Changes sensitivity p-value & claim wording]`

- **Delete-1 jackknife on unweighted cluster means is mathematically redundant:** For any unweighted sample mean $\bar{d} = \frac{1}{G}\sum_{g=1}^G d_g$, the delete-1 jackknife variance $\frac{G-1}{G}\sum_{g=1}^G (\bar{d}_{(-g)} - \bar{d})^2$ is **algebraically identical** to the naive sample variance $s_d^2 / G$ (Efron & Tibshirani 1993, An Introduction to the Bootstrap, Ch. 11). Reporting it as a separate sensitivity check creates false corroboration.
- **Unweighted cluster bootstrap at $G=9$ is anticonservative:** Naive percentile bootstrap over 9 cluster scores divides variance by $G$ rather than $G-1$ and omits $t_8$ tail inflation, yielding narrower intervals than your already-optimistic approximate $t_8$.
- **Hardcoded `2.125` breaks under cluster dropout or unequal folds:** The Nadeau & Bengio (2003, Machine Learning 52:239–281) variance multiplier $1 + G/(G-1) = 2.125$ assumes $G=9$ equal-sized folds; if $G$ drops at run-time, `2.125` is wrong (and even at $G=9$ on your unequal cluster sizes `610..69`, replacing $1/(G-1)$ with the actual mean test-to-train ratio $\frac{1}{G}\sum_g \frac{n_g}{N-n_g}$ gives $1 + \sum_g \frac{n_g}{N-n_g} = 2.25$).
- **No formal wording rule:** Without a pre-registered rule specifying which sensitivity checks must agree to call a passing claim `"robust"` vs. `"not robust"` (especially given `corrected-t` inflates SE by $\sqrt{2.125} \approx 1.46\times$), claim wording remains open to post-hoc framing.

(Note: Your open concerns—low power at $\text{SD} = 0.05$, fragile Brier leg, and shrinking Claim B under light censoring—are **not** protocol blockers. An underpowered null is a valid outcome for a pre-registered internal development study so long as the estimator, $p$-value, and wording rules are airtight.)

**VERDICT: REVISE**

1. **Freeze the partial-eligibility pooling rule and minimum-$G$ floor:** Pre-specify one deterministic rule for cluster-vector dropout—recommended: compute the primary pooled cluster score only over clusters that pass `>=10 pos` and `>=10 neg` on **every** drug in the primary set (preserving an identical 3-drug estimand across clusters), with a pre-registered fallback to **per-drug descriptive reporting (no pooled Claim A/B formal test)** if complete-drug eligible clusters fall below a locked floor (e.g., $G \lt 6$). (Alternatively, if you allow partial-drug cluster averages, drop the equal-estimand claim and pre-register a drug-stratified linear model or fixed missing-drug imputation—never silently average mismatched drug sets.)
2. **Lock `(b)`'s exact formula, Claim B's metric scale, and uncensored unit test:** Freeze exact substitution values for `<= c` and `> c` (standard convention: `<= c` $\to \log_2 c$, `> c` $\to \log_2(2c)$, or justify another explicitly), match `M1` and `(b)`'s error distribution family (both Gaussian, or match `(b)`'s CDF to `M1`'s selected family), run the synthetic uncensored two-fold dilution unit test on `(b)` to confirm parity with oracle Brier when censoring is zero, and explicitly lock Claim B to **BSS** (matching Claim A) or **raw Brier**.
3. **Repair the sensitivity suite and codify `"robust / not robust"` wording:**
   - Drop the redundant delete-1 jackknife on unweighted cluster means (or apply cluster jackknife strictly to the nonlinear **pooled OOF** and **genome-weighted** estimators).
   - Replace naive percentile bootstrap at $G \le 9$ with a **studentized ($t$-calibrated) cluster bootstrap** or drop bootstrap in favor of **exact sign-flip / randomization check** + **Nadeau-Bengio corrected-$t$** using the dynamic fold-ratio formula $1 + \sum_{g=1}^{G_{\text{elig}}} \frac{n_g}{N_{\text{elig}} - n_g}$ (not hardcoded `2.125`).
   - Pre-specify the exact wording rule: e.g., a Holm-passing primary claim is labelled **`"robust"`** only if **both** `corrected-t` (one-sided $\alpha = 0.025$ or the Holm threshold) **and** `genome-weighted` preserve the same decision; otherwise labelled **`"sensitive to CV correlation / cluster weighting"`**.
4. **Lock two minor loose ends before sign-off:** Fix the deterministic pairing of the 8 training clusters into `4 folds x 2 clusters` (e.g., sorted by cluster ID or size) and confirm in the vector table that the 3 control drugs (meropenem, imipenem, cefepime) have verified breakpoints and sit strictly outside the `{A, B}` Holm family.
