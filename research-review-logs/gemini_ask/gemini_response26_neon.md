(a) Blocking vs. Editorial Flaws

BLOCKING (Changes a Claim's $p$-Value, Validity, or Wording)

1. (b)'s CDF parameterization under non-normal tail families [Changes Claim B p-value & validity]
In XGBoost survival:aft, the three built-in error distributions $Z$ do not all have mean $0$ and unit SD (Barnwal, Cho & Hocking 2022, JCGS 31(4):1292–1302):
- normal: $E[Z] = 0$, $\text{SD}(Z) = 1$.
- logistic ($F_Z(z) = e^z/(1+e^z)$): $E[Z] = 0$, $\text{SD}(Z) = \pi/\sqrt{3} \approx 1.814$.
- extreme (Gumbel minimum, $F_Z(z) = 1 - e^{-e^z}$): $E[Z] = -\gamma \approx -0.5772$, $\text{SD}(Z) = \pi/\sqrt{6} \approx 1.283$.
If M1's inner-CV grid includes logistic or extreme and (b) plugs raw inner-OOF residual SD $\hat{\sigma}_b$ directly into $F_Z((\log_2 r - 0.5 - \hat{y}_b)/\hat{\sigma}_b)$, (b)'s variance is inflated by $3.29\times$ (logistic) or $1.64\times$ (extreme)—and for extreme, squared-error $\hat{y}_b$ estimates the conditional mean rather than the location parameter (missing the $+\gamma s_b$ shift). That silently sabotages (b)'s Brier score and fabricates a false Claim B win.
(If M1's grid is normal-only, or if r5 already applies moment-matching—$s_b = \hat{\sigma}_b\sqrt{3}/\pi$ for logistic; $s_b = \hat{\sigma}_b\sqrt{6}/\pi$ and location $\hat{y}_b - 0.5 + \gamma s_b$ for extreme—AND passed the zero-censoring unit test for every family in the grid, this item clears immediately.)

2. Ambiguous Holm interaction in the "robust" wording rule [Changes claim wording]
"robust" = corrected-t AND genome-weighted jackknife-t both pass at the Holm threshold has two non-equivalent readings:
(i) Re-run Holm inside each sensitivity method: each sensitivity method must independently clear step 1 ($\alpha/2 = 0.0125$) on at least one claim before unlocking $\alpha = 0.025$ for the other.
(ii) Inherit the primary test's realized threshold: if primary passes Claim B at $0.0125$ and tests Claim A at $0.025$, corrected-t tests Claim A directly at $0.025$ even if corrected-t failed Claim B at $0.0125$.
On a borderline result (e.g., $p_B^{\text{corr}} = 0.019$, $p_A^{\text{corr}} = 0.021$), readings (i) and (ii) assign opposite "robust" labels. Freeze one rule before locking (reading (i) is cleaner and FWER-consistent).

EDITORIAL (Does Not Invalidate Primary Inference; Clarify Before or At Lock)

- Exact sign-flip mechanics and $G'=6$ granularity floor: For Claim A (NI), verify that sign-flip flips margin-shifted cluster differences $z_g = d_g + \Delta$ (not raw $d_g$). Also note that at your floor $G'=6$, the minimum possible exact one-sided sign-flip $p$-value is $2^{-6} = 0.015625$ (exceeding Holm step 1 at $0.0125$), and at $G'=7$ only a single all-positive pattern ($1/128 = 0.0078$) clears $0.0125$. Since sign-flip sits outside the "robust" gate, document this granularity limit so a non-significant sign-flip at $G'=6$ is not misread as a failure.
- Genome-weighted jackknife-$t$ weight and effective $df$ note: Confirm in text whether weights are total cluster size $n_g$ or vector-specific decidable counts $n_{g,v}$ (they differ if any cluster has missing MICs on one drug). Note that with top-3 clusters holding $71.3\%$ of genomes (Kish $G_{\text{eff}} = 5.26$ at $G'=9$; $4.35$ on the top 6), textbook delete-1 jackknife with $df = G' - 1$ tends to be slightly liberal under skewed cluster leverage (Bell & McCaffrey 2002, Survey Methodology 28(2):169–181)—acceptable as a secondary guard paired with corrected-t, just disclose it as approximate.
- Non-2-fold MIC values: Your (b) alignment (<=c -> c, <c -> c/2, >=c -> c, >c -> 2c) is exact on a pure 2-fold dilution grid; verify in data hygiene whether BV-BRC aminoglycosides contain any intermediate Etest values (e.g., 1.5, 3, 6, 12 mg/L) and state how they map.
- Seed aggregation for (b): Confirm (b) averages $\hat{y}_b$ across seeds identically to M1's $T$-averaging before applying the CDF.

(b) Lockability

If only the editorial items above remained: Yes—r5 is lockable as a pre-registered internal development protocol. The estimand, complete-case cluster rule ($G' \ge 6$), leakage barriers, training-only $\text{BS}_{\text{ref}}$, inner grouped CV, and Holm/IUT algebra are sound.
Right now: Lock after resolving the two blocking items above (if blocking item 1 is already verified across all tail families in your grid, only the 1-sentence Holm rule in item 2 stands between you and locking).

(c) Audit of Your Claims

- Your corrected-t pushback (c = 1 + sum n_g / (N - n_g), 2.147 vs. 2.313): You are right, and my Round 5 formula was wrong. Every surviving fold still trains on all $N - n_g$ other genomes (including ineligible clusters), so the fold test-to-train ratio is $n_g / (N - n_g)$ with $N = 2259$, giving $2.249$ for all 9 clusters and $2.147$ for the 6 largest.
- Unweighted delete-1 jackknife identity (1e-16) & 2-fold grid alignment for (b): Correct.
- R4 already specified pooling, floor S2, bound-as-stated, and dBSS: Fair correction—those lines were omitted from your Round 5 summary, so I flagged them as absent.
- Only potentially wrong/incomplete claim: "(b) now uses M1's selected tail family; (b) zero-censoring unit test added (gap to oracle Brier 0.0001-0.0003)"—this holds only if logistic and extreme are either absent from M1's grid or properly moment-matched (scale + location) and individually verified by the zero-censoring unit test.

VERDICT: REVISE

1. Verify and lock (b)'s parameterization for every tail family in M1's inner-CV grid: If logistic or extreme is allowed, convert inner-OOF residual SD $\hat{\sigma}_b$ to the distribution's scale parameter ($s_b = \hat{\sigma}_b\sqrt{3}/\pi$ for logistic; $s_b = \hat{\sigma}_b\sqrt{6}/\pi$ with location shift $+\gamma s_b$ for extreme, or fit scale/location via MLE on inner-OOF residuals) and run the zero-censoring oracle-Brier unit test for each candidate tail family (not normal alone).
2. Freeze the Holm rule inside "robust": Explicitly state that "robust" requires re-running the Holm step-down procedure independently within corrected-t and within genome-weighted jackknife-t (or explicitly lock the alternative inherited-threshold rule—do not leave "at the Holm threshold" ambiguous).

Once fixes 1–2 are committed, lock r5 and run—no Round 7 needed.
