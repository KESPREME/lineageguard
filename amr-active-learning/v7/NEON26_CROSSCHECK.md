# Neon round 6 cross-check (3 Dec 2026, IST)

Neon round 6: VERDICT: REVISE, 2 blocking fixes; "Once fixes 1-2 are committed, lock r5 and run, no Round 7 needed." Source: /workspace/gemini_ask/gemini_response26_neon.md.

1. (b) tail-family parameterisation. **Already in r5** (§4, line 64): (b) uses the family M1 selected (normal or logistic), logistic s_b = sigma_b x sqrt(3)/pi. Extreme-value is not in M1's grid (§4 line 69: "normal or logistic"). New synthetic zero-censoring test with logistic truth (`v7/sim_r6/unit_logistic.py`): matched gap to oracle Brier +0.00003 to +0.00006 at 4 cut-offs; without moment matching +0.0076 to +0.0106. Logistic is symmetric, so the L2 fit estimates the location. Recorded in r6 §7 (v-b).
2. Holm inside "robust". r5 used the inherited threshold (reading ii). r6 freezes reading (i): each sensitivity method re-runs its own Holm step-down. Label only; the primary Holm decision is unchanged.

Editorial items: sign-flip margin shift and G'=6 granularity already stated in r5 line 56 (iv). Off-grid Etest values already rounded up and flagged (§2). (b) seed averaging: mean of yhat over 5 seeds (§4). Genome-weighted jackknife weights: check before lock which count is used (total cluster size vs decidable rows).

Status: r6 = draft, NOT LOCKED. No model fitted on real data. No held-out labels read.
