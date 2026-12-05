Role: senior biostatistician + AMR genomics reviewer (pre-registration, non-inferiority designs). Be blunt; cite only checkable work.

Round 6 on PLAN v7 r5 (internal development study, not locked). Your round 5 items, my verdicts:

ACCEPTED: (1) partial-drug pooling mixed estimands: r5 primary = complete-case, cluster must be eligible on all 5 primary vectors; G'<6 = no formal A/B test; partial/drug-level sets exploratory. (2) "> c" as stated is off M1's grid: r5 uses <=c->c, <c->c/2, >=c->c, >c->2c; as-stated is secondary. Synthetic dBSS(M1 vs b) at panel-limit cut-off: 0.087 stated vs 0.024 aligned. (b) now uses M1's selected tail family; (b) zero-censoring unit test added (gap to oracle Brier 0.0001-0.0003). (3) unweighted delete-1 jackknife is identical to s/sqrt(G) (checked to 1e-16): removed; jackknife only for genome-weighted and pooled OOF; percentile bootstrap removed, sign-flip added. (4) inner folds paired by size rank 1-8,2-7,3-6,4-5; controls explicitly outside Holm.

PARTLY/DISPUTED: r4 already specified pooling, floor S2, bound-as-stated, dBSS for claim B (r4 lines 54, 131, 63, 82). Corrected-t: your 2.25 is right (2.249 from sizes), but N_elig is wrong: each fold trains on all other clusters, so c = 1 + sum n_g/(N - n_g) with N over all 9 (6-cluster example 2.147, not 2.313). "robust" = corrected-t AND genome-weighted jackknife-t both pass at the Holm threshold; else name what failed.

Please: (a) separate BLOCKING flaws (change a claim's p-value, validity or wording) from EDITORIAL ones; (b) say whether r5 is lockable if only editorial items remain; (c) flag any claim of mine you think is wrong. Do not restate known limits (low power, fragile Brier leg). No new facts without a checkable source.
End with VERDICT: OK or VERDICT: REVISE + numbered fixes.
