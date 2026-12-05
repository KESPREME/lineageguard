(a) Confirmation of Fixes 1–2

Fix 1 ((b) tail family): Committed correctly (subject to the "OLS" wording check in (d)). Restricting M1's grid to {normal, logistic}, matching (b)'s CDF to M1's fold/drug selection, and applying $s_b = \hat{\sigma}_b\sqrt{3}/\pi$ for logistic resolves the Round 6 blocker. Your synthetic zero-censoring test confirms the catch mattered: skipping moment matching injected +0.0076 to +0.0106 spurious Brier error, whereas the matched version hits +0.00003 to +0.00010 of oracle across both families.
Fix 2 (Holm inside "robust"): Committed correctly. Requiring corrected-t and genome-weighted jackknife-t to each pass their own independently re-run Holm step-down eliminates the threshold-inheritance ambiguity without altering the primary Holm decision.

(b) Blocking vs. Editorial Flaws

BLOCKING

None—provided (b) is squared-error (L2) boosted regression matching M1's tree architecture, not literal linear OLS (see (d) below). If (b) actually were linear OLS, that would be a blocking architectural confound invalidating Claim B.

EDITORIAL (Pre-Lock Hygiene Only—No Re-Review Needed)

1. Clean the stale r5 text before freezing/hashing: Update the title line from "DRAFT r5" to "LOCKED r6" (or "v7 r6"), and remove the contradictory "at the Holm threshold the claim passed" text from the r4-to-r5 changelog—or explicitly label that table historical so nothing in the locked file conflicts with the body.
2. State the genome-weighted formula in one sentence: Because genome-weighted jackknife-t gates the "robust" label, write out explicitly that primary weights are total cluster genome counts $w_g = n_g$ (matching your Kish $5.26$) over the $G'$ complete-case eligible clusters, and note that any cluster missing MICs for a primary drug is already excluded from $G'$ by the >=10 pos / >=10 neg rule (for exploratory per-drug analyses, weights renormalize over clusters eligible for that drug).
3. Replace "OLS" with "squared-error (L2) boosted regression" if that is what (b) fits (see (d)).

(c) Is r6 Lockable?

Yes. Once you execute the three 2-minute editorial edits above (and confirm (b) is L2-boosted, not linear OLS), PLAN v7 r6 is lockable as a pre-registered internal development protocol. Do not run a Round 8—freeze the hash and run the experiment.

(d) Audit of Your Claims

"(b) is fit by OLS on the reported dilution": Wrong term if (b) is a boosted tree (likely, given 5-seed averaging). Call it squared-error (L2) boosted regression—OLS means linear regression. (If (b) actually is linear OLS, stop and switch it to L2-boosted trees before locking so Claim B isn't confounded by model family.)
"reported dilution, whose mean is latent + ~0.5; that is why the 0.5 offset aligns": Algebraically right on the mean, with one minor variance nuance. Because reported $R = \lceil Y \rceil$ has $E[R \mid x] \approx \mu(x) + 0.5$ and $\{R \ge \log_2 r\} = \{Y > \log_2 r - 1\}$, substituting $\mu(x) \approx \hat{y}_b(x) - 0.5$ gives $\log_2 r - 1 - \mu(x) \approx \log_2 r - 0.5 - \hat{y}_b(x)$ exactly. Strictly speaking, discretization also adds $\approx 1/12$ (0.0833) to $\text{Var}(R \mid x)$ (Sheppard's correction; Sheppard 1898, Proc. London Math. Soc. s1-29:353–380), so $\hat{\sigma}_b$ is slightly wider than true latent $\sigma$—your unit test (<= +0.00010 Brier gap) proves that residual effect is negligible.
"the text does not say ... what happens if a cluster has no MIC for one drug": Partially already solved by your own rule. In the primary complete-case analysis, any cluster with no MIC on a primary drug fails >=10 pos / >=10 neg across all 5 vectors and is automatically dropped from $G'$. You only need to state total-size weighting $w_g = n_g$ for partially missing eligible clusters and per-drug weight renormalization for exploratory sets.
Kish $5.26$, $2^{-6} = 0.015625$, and Etest round-up convention: All correct.

VERDICT: OK
