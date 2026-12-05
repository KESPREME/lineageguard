# Neon round 7 cross-check (3 Dec 2026, IST)

Neon round 7: VERDICT: OK. No blocking flaws, provided (b) is squared-error (L2) boosted regression. r6 lockable after 3 editorial edits; no Round 8. Source: /workspace/gemini_ask/gemini_response27_neon.md.

1. "(b) fit by OLS" was our prompt wording only (/workspace/gemini_ask/gemini_prompt27_neon.md) and a comment in sim_r6/unit_logistic.py line 2. Plan r6 line 64: "(b) Point regression (primary for claim B): LightGBM L2 on the reported value". Line 69: (b) selection loss = squared error. So the plan's (b) is L2-boosted. Neon's condition is met.
2. The synthetic zero-censoring tests (sim_r5, sim_r6) fit linear least squares (np.linalg.lstsq) on a linear latent mean. They check the CDF scale and 0.5 offset, not the tree learner. Fine for that purpose; not evidence about boosted (b).
3. Sheppard nuance (reported value adds ~1/12 variance): Neon itself says gaps <= +0.00010 make it negligible. No edit needed.
4. Editorial edits pending (not applied; need nothing from user except lock decision):
   - title line "# ... (DRAFT r5, NOT LOCKED)" -> r6 (stay DRAFT until user approves lock)
   - r4-to-r5 changelog row for "robust" (line 155): label historical
   - add one sentence: genome-weighted weights w_g = n_g, total cluster genome counts (Kish 5.26)

Status: r6 draft, NOT LOCKED. No model fitted on real data. No held-out labels read.
