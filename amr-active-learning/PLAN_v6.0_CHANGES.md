# PLAN_v6.0 (DRAFT) changes versus PLAN_v5.1

This table goes with `PLAN_v6.0_DRAFT.md`. Both files are drafts and are not locked. Base: PLAN_v5.1 (sha256 `497dec2c…cfa59`).

| # | Topic | PLAN_v5.1 | PLAN_v6.0 draft | Draft § |
|---|---|---|---|---|
| 1 | Status | Locked; screen 0/11 | v5.1 closed as a 0/11 null (proxy catalogue, D1–D4). v6.0 is the new, separately approved version required by v5.1 §0 | header |
| 2 | Catalogue and protected block | Fallback name-regex proxy (D1) | AMRFinderPlus 4.2.7 / DB 2026-10-29.1, `--plus --organism`. Keep Type AMR + Scope core. Drop PARTIAL_CONTIG_ENDX. Acquired-gene INTERNAL_STOP and PARTIALX count as absent | 3.1–3.2 |
| 3 | Feature units | Proxy keyword columns | Binary per exact Element symbol, plus a per-gene `<gene>_DISRUPT` feature for POINT_DISRUPT. The rule is live (118 Kp rows in a partial snapshot), not empty | 3.3 |
| 4 | Block (ii) candidates | Excluded proxy-protected columns | Former proxy columns go back into χ² selection | 3.4 |
| 5 | Zero-shot prior | None (3-state K only) | q = 1 − 2^(−c), c = distinct matching core elements. Hand-written drug→Subclass token table. Generic class tokens are not mapped. 3 rows flagged unverified | 4 |
| 6 | K(x) | Proxy regex; N list for gene-acquisition drugs | R+ if c ≥ 1; N only for Kp amikacin/gentamicin/tobramycin/tetracycline and Sa erythromycin; otherwise U? | 4.4 |
| 7 | Screen seeds | Seed 11 | 5 fresh seeds 101, 103, 107, 109, 113. Seeds 11/23/37/53/71 permanently retired | 5.1 |
| 8 | Screen scoring set | T′ of the held-out clade | Inner split of U′ only (fixed-hash inner seed). T′ never scored | 5.2 |
| 9 | Gate aggregation | Median over clades, one seed | Median over clades, then median over 5 seeds. Thresholds unchanged: AUROC [0.58, 0.88], nAUPRC [0.15, 0.85], gap ≥ 0.10. No cap raise | 5.3 |
| 10 | Stop rule | No pair passes → no pilot | Fewer than 3 pairs pass → v6.0 null, no AL evaluation | 5.4 |
| 11 | Pair selection | ≤ 2 per species | Passing pairs by median gap, ≤ 4 in total | 5.4 |
| 12 | Evaluation | 5-seed pilot with K2/K4 go rules | 60-seed pre-registered evaluation. K2/K4 descriptive only | 6 |
| 13 | Arms | B0, B1, B3, B6, LICA | + B1s lineage-stratified random (10 average-linkage strata on the round-0 pool D, Hamilton allocation). + PPLD (exploratory) | 7 |
| 14 | Novelty arm | — | PPLD pre-registered as exploratory. Overlap with LICA's d̃ term judged substantial (simplified variant) | 7.7 |
| 15 | Primary test | Holm over H1 (vs random) and H2 (vs margin) | Pooled cross-pair, seed-blocked, one-sided paired t-test of LICA − b for each b ∈ {B1, B1s, B3, B6}. Intersection–union (all 4 must reject). Powered at +0.02 | 8.1 |
| 16 | Secondary | — | Per-pair IUT with Holm across pairs; v5.1 H1/H2; labels-to-90% full-pool nAUPRC censored at 51 (Wilcoxon, Holm over 4) | 8.2 |
| 17 | Seeds and power | 5 seeds | S = 60 (seeds 2001–2060), fixed. No re-estimation | 8.3 |
| 18 | Compute | — | ≈ 173 s per clade-seed (projection), 23–34.6 h evaluation, ≈ 46 min screen | 8.4 |
| — | Unchanged | — | Budget B 0–50 + nAUPRC-AULC; clade_N only; n ≥ 215; split 0.27–0.33 / ±0.05; weighted χ² refit; m0 = 100; w_cap = 10; crc32 seeds; LICA γ, ε0, EPIG; committee; no causation or clinical claims; sealed labels closed | 2, 9 |
