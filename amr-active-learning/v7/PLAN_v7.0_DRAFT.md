# LineageGuard-BP: PLAN v7.0 (DRAFT r1, NOT LOCKED)

**Status: DRAFT r1**, 3 Dec 2026 (IST). Built from Neon (High) round 1 ("D1+") and the cross-check `v7/NEON21_CROSSCHECK.md`. Not locked. There is no `PLAN_v7.0.lock`. Locking needs Nipun's explicit approval. Prepared by Grok Bot (research assistant); no AI is an author. No model has been fitted for this draft. No `clade_k` row, T′ label or sealed outer label was read.

**What came before.** PLAN_v5.1 closed null (0/11). PLAN_v6.0 closed null (1/11, needed 3; `v6/screen_v60.json`, `PLAN_v6.0.lock`). Both stand as reported. v7.0 is a new question, not a re-analysis of v6.

## §0. Inferential status (fixed now)

- Every v7.0 run on the Yu et al. Kp clades is a **pre-registered internal development study**. The v6 screen already saw those clades' labels. The status is never upgraded after a run.
- Wording rule: "pre-registered development result". Never "confirmatory", "validated" or "clinically validated". Predictions are associations, never causes. No clinical-use claim.
- A confirmatory claim would need fresh data (for example newer NCBI AST records), which needs the user's OK and a new pre-registration.
- The estimand is "on these 4 clades of this deposit". It does not cover other datasets or clinical performance.

## §1. Question

Can **one** model, trained once on censored MIC intervals that were recorded under old CLSI rules, give categories at **current** CLSI and EUCAST breakpoints under clade hold-out that are:
- (H1) better than a classifier trained on the recorded (stale) labels, and
- (H2) not worse than classifiers retrained separately for each breakpoint set?

Prior work: Shuaibu 2026 (Zenodo doi:10.5281/zenodo.23279195) did the censored likelihood on Kp MICs but no breakpoint read-out and no clade hold-out. Aselstyne et al. 2026 (bioRxiv doi:10.64898/2026.06.28.734076) relabelled to CLSI but used bound substitution and dropped intermediates. Both are cited; neither claim is repeated as ours.

## §2. Data

- Yu et al. Mendeley deposit (`doi:10.17632/zs2mbjv7dn.3`), Kp only, plus the v6 AMRFinderPlus outputs for clade genomes (v6 allowlist features, unchanged). No new outside data.
- Shifted drugs: gentamicin, tobramycin, amikacin, piperacillin-tazobactam.
- Unshifted controls: meropenem, cefoxitin (CLSI values **UNVERIFIED** against M100; secondary source only).
- MIC rows: unit mg/L; non-disk methods; one row per genome; genomes with conflicting intervals dropped; off-grid values (Etest) rounded up to the next doubling dilution and flagged.
- Intervals on the log2 grid: reported k means latent Y ∈ (k−1, k]; "≤k" (−∞, k]; "<k" (−∞, k−1]; ">k" (k, ∞); "≥k" (k−1, ∞).
- Breakpoints (mg/L): see `NEON21_CROSSCHECK.md` §2. R thresholds as "reported MIC ≥ r": gentamicin and tobramycin 16 / 8 / 4 (CLSI old / CLSI current / EUCAST v16.1); amikacin 64 / 16 / 16; pip-tazo 128 / 32 / 16; meropenem — / 4 / 16; cefoxitin — / 32 / none.
- Platform and study are **never** features. They are used only for stratified reporting.

## §3. Cells and splits

- Leave-one-clade-out over the 4 verified Kp clades (`clade_1`–`clade_4`, v6 `verified_clades`). Train on the other 3 clades; test on the whole held-out clade. `training`/`val` rows (dev-856) are never used in training or testing here.
- A (drug, clade, breakpoint set) cell is scored if the held-out clade has ≥ 20 R and ≥ 20 not-R among decidable rows at that threshold. Up to 16 cells per breakpoint set for the shifted drugs. Counts of excluded cells are reported.
- Pre-lock, label-free step: count held-out rows with an MIC vs a recorded label only (presence only, no values).
- Held-out rows with no MIC are not scored at current breakpoints and are counted.

## §4. Models (all fixed before any clade is scored)

- **M1 (primary):** boosted interval-censored normal AFT on log2 MIC. XGBoost `survival:aft` (`aft_loss_distribution=normal`) if the user approves installing XGBoost; otherwise LightGBM with a custom interval-censored normal objective. The gradient and Hessian are checked against finite differences before lock. P(R at r) = P(Y > log2 r − 1).
- **M1-lin (secondary):** linear ridge interval-censored normal AFT (scipy L-BFGS).
- **(a) Retrained classifier:** the v6 committee (5 LightGBM + 1 logistic regression, `lgal`), retrained per breakpoint set on labels re-derived from MIC intervals at that threshold; undecidable rows dropped.
- **(b) Point regression:** LightGBM L2 on log2 MIC with censored bounds used as exact values; P(R) from a normal with residual SD estimated in training.
- **(c) Reference:** the v6 committee on recorded labels.
- Hyperparameters: one small grid, chosen only by inner grouped CV on dev-856 (§7), then frozen. The decision threshold is probability 0.5 for every arm.
- Seeds: 5 model seeds per cell, averaged within the cell. No split seeds, since each held-out clade is used whole.

## §5. Endpoints

**Primary metric:** balanced accuracy (BA) of R vs not-R at the target threshold, on decidable held-out rows, with each drug weighted equally (each cell weight 1/(cells of that drug)).

**H1 (superiority over stale labels; partly by construction):** at CLSI current, pooled over the 4 shifted drugs, mean ΔBA(M1 − c) ≥ +0.05 **and** one-sided paired t-test across cells p < 0.05.

**H2 (non-inferiority, the main methodological claim):** for **each** of {CLSI current, EUCAST v16.1}, pooled over the 4 shifted drugs: the one-sided 95% lower confidence limit of mean ΔBA(M1 − a) > −0.02 **and** the point estimate ≥ −0.01. Intersection-union across the 2 sets.

"Positive result" = H1 and H2 both pass. Each is reported whatever the other shows.

**Secondary (pre-registered, reported, not gating):**
1. Superiority of M1 over (a): mean ΔBA ≥ +0.02 and p < 0.05, per set.
2. AUROC and nAUPRC per arm; Brier score on decidable rows.
3. Interval log-likelihood vs an intercept-only null for M1, M1-lin and (b); essential agreement (±1 dilution) on exact rows.
4. Amikacin S vs not-S at CLSI current (S ≤ 4), where 32.6% of dev rows straddle: M1 vs (a) with "sweep bounds" (all-S, all-not-S and score-threshold completions; approximate, not proven sharp).
5. Controls (meropenem, cefoxitin): ΔBA(M1 − c) expected near 0; |Δ| > 0.03 is flagged as a warning sign.
6. Old-CLSI read-out of M1 vs (c) (consistency check).
7. Platform-stratified BA; per-ST error tables; panel-bound × clade Cramér's V (descriptive).
8. Error breakdown: wrong calls within 1 dilution of the threshold vs further. Descriptive; no claim that near errors are assay noise.
9. Very major / major error rates, descriptive only, no clinical claim.
10. Per-drug sign consistency of ΔBA (the cells share training clades, so the cross-cell t-test is anti-conservative; stated in every report).

## §6. Power and feasibility (honest notes)

- Cells ≤ 16 per set. The SD of cell ΔBA(M1 − a) is unknown. With 16 cells, true Δ = 0, NI power = 0.98 / 0.82 / 0.60 / 0.45 at SD 0.02 / 0.03 / 0.04 / 0.05. With true Δ = −0.01 it is 0.60 / 0.36 / 0.25 / 0.19. Two sets under intersection-union lower this further. These are assumptions, not measurements.
- Dev-856 shows the relabelled classifier keeps ≥ 98.8% of rows at every R threshold, so **a superiority win over (a) is unlikely**. A null on H2 is a real possibility.
- H1 is likely to pass because the recorded labels follow the old rules (96.7–99.3% agreement in dev). It shows that relabelling matters, not that M1 is new.
- Compute: 6 drugs × 4 clades × up to 3 sets × 5 arms × 5 seeds on ≤ 2,259 genomes. Expected to be well under the v6 run size; timed on dev before lock.
- Nothing here guarantees a positive result.

## §7. Dev-only headroom check (after lock, before any clade is scored)

- Data: dev-856 only, pan-matrix features (777 genomes; 0 of 856 have AMRFinderPlus output). The feature mismatch with §2 is a known limitation.
- Split: 5-fold GroupKFold by MLST ST (ST unknown = one group).
- Proceed to §3–5 only if, on the 4 shifted drugs at CLSI current: (i) mean ΔBA(M1 − c) ≥ +0.03; (ii) mean ΔBA(M1 − a) ≥ −0.01; (iii) the SD of fold-level ΔBA(M1 − a) ≤ 0.04.
- If annotating dev genomes with AMRFinderPlus is approved first (needs BV-BRC assemblies), the check uses those features instead. This choice is made before lock.

## §8. Stop rules

- S1: the dev check fails → v7.0 closes with a dev-only report; no clade is scored.
- S2: fewer than 8 scorable cells for a breakpoint set → that set is reported descriptively and H2 is not tested for it; if both sets fail S2, H2 is not tested.
- S3: the M1 gradient check fails, or XGBoost cannot be installed and the fallback is not ready → fix before lock; never after.
- S4: peak RSS > 2.5 GiB → fewer threads; arms and seeds never change.

## §9. Deviations policy

- Any change after lock goes to `v7/DEVIATIONS.md` with time (IST), reason and the affected sections, before any affected result exists.
- After any clade prediction exists, only bug fixes are allowed. Both the original and the fixed results are reported.
- No tuning on held-out clades. No change of thresholds, margins, drugs, cells or metrics after seeing clade results.
- Unlisted variants are never treated as neutral. No feature family is dropped because it is lineage-associated.

## §10. Open items before lock

1. User OK to install XGBoost (software only) or use the LightGBM fallback.
2. User decision on annotating dev-856 with AMRFinderPlus (BV-BRC assemblies; t80u approval scope to be confirmed).
3. Verify the control CLSI breakpoints (meropenem, cefoxitin) against M100, or mark them unverified in the paper.
4. Neon round 2 review.
