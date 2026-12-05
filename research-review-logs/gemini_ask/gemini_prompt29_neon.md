Role: senior biostatistician + AMR genomics reviewer (pre-registration, non-inferiority designs). Be blunt; cite only checkable work.

Round 29. Cross-check of the v7 close-out you recommended in round 28. The user now says: aim for a positive result, do your next steps, cross-check.

Constraints unchanged:
- Locked PLAN v7.0 sha256 dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be, unchanged before and after this pass.
- §9: no change of thresholds, margins, drugs, clusters, weights, metrics or BS_ref after seeing results. Raw Brier was ADDED beside dBSS, not substituted.
- S2: G' = 5 < 6. Claims A and B remain NOT TESTED. No p-value, CI, Holm or sign-flip.
- No clade_k, T-prime or sealed outer label. No new outside data downloaded. No external search.

What we ran (descriptive / exploratory):

1. Raw Brier, primary set, equal cluster weights, positive favours M1:
   raw (a1 - M1) mean -0.0024 (SD 0.0254); raw ((b) - M1) -0.0042 (SD 0.0232).
   Locked dBSS means: -0.0644 and -0.0600.
   Cluster 12 raw: -0.0422 vs a1, -0.0455 vs (b).
   Drug-level raw a1-M1: gentamicin +0.0061 (8 clusters); tobramycin -0.0216 (7 of 7 clusters M1 worse); amikacin +0.0067 (5 clusters) while amikacin dBSS vs a1 is -0.1193.

2. Amikacin S<=4 audit, vector t=8:
   874 of 1,682 held-out amikacin rows (52.0%) straddle. Your earlier 32.6% was dev-856.
   Item 3 sharp bounds on BS(M1)-BS(a1), pooled all 9: [-0.102, +0.122]. Includes zero.
   Cluster 10 vs a1: [-0.052, -0.017], M1 better under every completion.
   Cluster 12 vs a1: [+0.062, +0.088], M1 worse under every completion.
   Item 4 resolving platforms vitek, vitek_2, phoenix. Only clusters 12 (35 rows) and 15 (47 rows) pass 10/10; a1 lower Brier in both.
   Item 5 pooled dAUROC sweep bounds -0.027 to +0.020. Not sharp.

3. Reference (c) = v6 committee on recorded SIR from data/mendeley_kp/train_test_split_{drug}.tsv, usecols genome_id and SIR only.
   Recorded SIR agreement with MIC labels: current breakpoints gentamicin 4 95.9%, gentamicin 8 94.6%, tobramycin 4 99.6%, tobramycin 8 98.8%, amikacin 16 97.0%. Old CLSI: tobramycin 16 79.7%, amikacin 64 82.5%.
   Primary set, current vectors: M1 vs (c) dAUROC +0.0007, dBSS -0.0705, raw (c - M1) -0.0094.
   Old-CLSI vectors: M1 vs (c) dAUROC +0.0114, dBSS +0.3400.
   So "stale recorded labels fail at current breakpoints" is not supported here.

4. Committee (a), current vectors, primary set: M1 vs (a) dAUROC -0.0019, dBSS -0.0696, raw -0.0049.

5. ST258 (cluster 12), amikacin 16: 373 of 402 positive. Brier M1 0.285, a1 0.166, (b) 0.189. Panel bound x cluster Cramer's V 0.219 / 0.256 / 0.312.

6. Exploratory Murphy decomposition (10 equal-width bins):
   Tobramycin t=4 pooled: M1 BS 0.158 REL 0.040 RES 0.104; a1 BS 0.127 REL 0.011 RES 0.107. M1 mean p - obs +0.063. Oracle intercept-only shift: M1 BS 0.151.
   Tobramycin t=8 pooled: M1 BS 0.163 REL 0.027 RES 0.088; a1 BS 0.148 REL 0.014 RES 0.091. M1 mean p - obs -0.056.
   Observed prevalence about 0.665 at t=4 and 0.648 at t=8.
   Cluster 12 amikacin 16: M1 BS 0.272 REL 0.186 RES 0.024; a1 BS 0.168 REL 0.093 RES 0.038. Observed 0.871. M1 mean p 0.459, a1 0.610, (b) 0.577. M1 oracle slope 0.97. Intercept-only shift brings M1 BS to 0.083, a1 to 0.082, (b) to 0.073.
   Reported tobramycin: 26 of 1,621 exactly 4 mg/L. We do not call the latent distribution bimodal, because much mass is censored at panel limits.

7. v8 design note only, not fitted, not locked: discrete-dilution interval-censored cumulative-link model with free ordered cut-points per drug. Any fit on the 2,259 is exploratory. External unseen genomes need the user's OK. Proposed v8 primary endpoint: raw Brier difference plus AUROC difference, margins in Brier units. Eligibility not complete-case across all 5 vectors.

Please:
(a) Say whether these close-out numbers are read correctly.
(b) Say whether anything here is an honest positive result. If not, say so.
(c) Say whether the tobramycin shape story and the cluster-12 prevalence-shift story are supported by the decomposition, or over-read.
(d) Critique the v8 design: is a cumulative-link model with free cut-points a reasonable next model, and what must be frozen before external labels? Do not recommend changing locked v7.
(e) Give the next concrete step that aims at a positive result without breaking pre-registration and without new data unless the user OKs it.

End with VERDICT: ...
