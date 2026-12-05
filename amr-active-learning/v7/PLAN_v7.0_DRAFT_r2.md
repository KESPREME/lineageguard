# LineageGuard-BP: PLAN v7.0 (DRAFT r2, NOT LOCKED)

**Status: DRAFT r2**, 3 Dec 2026 (IST). Built from Neon (High) rounds 1 and 2 and the cross-checks `v7/NEON21_CROSSCHECK.md` and `v7/NEON22_CROSSCHECK.md`. **Not locked.** There is no `PLAN_v7.0.lock`. Locking needs Nipun's explicit approval and a Neon round 3 that ends in VERDICT: OK or a stated residual risk. Prepared by Grok Bot (research assistant); no AI is an author. No model has been fitted for this draft. No `clade_k` row, T′ label or sealed outer label was read.

**What came before.** PLAN_v5.1 closed null (0/11). PLAN_v6.0 closed null (1/11, needed 3; `v6/screen_v60.json`, `PLAN_v6.0.lock`). Both stand as reported. v7.0 is a new question, not a re-analysis of v6.

## §0. Inferential status (fixed now)

- Every v7.0 run on the Kp genomes with AMRFinderPlus features is a **pre-registered internal development study**. The v5.1 and v6.0 screens already saw the labels of these genomes (every clade genome). The status is never upgraded after a run.
- Wording rule: "pre-registered development result". Never "confirmatory", "validated" or "clinically validated". Predictions are associations, never causes. No clinical-use claim.
- **Overlap statement.** Dev-856 (Kp genomes that are only `training`/`val` in every Yu split) is disjoint from the 2,259 evaluation genomes (checked 3 Dec 2026: the `training`/`val` genome ids number 856 and none has an AMRFinderPlus file). Dev-856 is never used for training or scoring in §3–5.
- A confirmatory claim would need fresh data (for example newer NCBI AST records), which needs the user's OK and a new pre-registration.
- Estimand: "performance of this pipeline, trained on the other clonal groups of this deposit, on a held-out clonal group". It does not cover other datasets, species or clinical performance. Clonal groups are not independent draws from a population (§3).

## §1. Questions (two claims, each stands alone)

- **C1 (headline, superiority):** where a binary classifier must drop rows because the MIC interval straddles the breakpoint (amikacin S ≤ 4 mg/L at CLSI current), does one censored-interval model trained on **all** rows rank held-out isolates better than a binary model trained on the decidable rows only?
- **C2 (safety, non-inferiority):** at the R thresholds, where almost no rows are lost, is the same single model not worse than binary models retrained for each breakpoint?

Prior work: Shuaibu 2026 (Zenodo doi:10.5281/zenodo.23279195) did the censored likelihood on Kp MICs, with no breakpoint read-out and no clonal-group hold-out. Aselstyne et al. 2026 (bioRxiv doi:10.64898/2026.06.28.734076) relabelled to CLSI by bound substitution and dropped isolates between S and R. Both are cited; neither claim is repeated as ours. Whether Aselstyne used outdated Kp breakpoints is **UNVERIFIED** and is not stated.

## §2. Data

- Yu et al. Mendeley deposit (`doi:10.17632/zs2mbjv7dn.3`), Kp only, plus the v6 AMRFinderPlus outputs (v6 allowlist features, unchanged). No new outside data.
- Shifted drugs: gentamicin, tobramycin, amikacin, piperacillin-tazobactam.
- Unshifted controls (rule: every unshifted Kp drug whose R threshold could be checked on public FDA sources): meropenem (≤1 / 2 / ≥4), imipenem (≤1 / 2 / ≥4), cefepime (≤2 / SDD 4–8 / ≥16). Sources: FDA labels and notices, see `NEON22_CROSSCHECK.md` §3. **Excluded, reported:** cefoxitin (FDA STIC ≤4 / 8 / ≥16 vs CLSI and older FDA labels ≤8 / 16 / ≥32: standards disagree) and tetracycline (current CLSI Enterobacterales value UNVERIFIED). The control list was fixed by this rule after v6 results were known; it is not blind.
- MIC rows: unit mg/L; non-disk methods; one row per genome; genomes with conflicting intervals dropped; off-grid values (Etest) rounded up to the next doubling dilution and flagged.
- Intervals on the log2 grid: reported k means latent Y ∈ (k−1, k]; "≤k" (−∞, k]; "<k" (−∞, k−1]; ">k" (k, ∞); "≥k" (k−1, ∞).
- Breakpoints: `NEON21_CROSSCHECK.md` §2. Binary label vectors are defined by threshold, not by standard name. "Reported MIC ≥ t" as R (or not-S) threshold:

| Drug | R vector(s) used in C2 | S-vs-not-S vector (C1 only) |
|---|---|---|
| Gentamicin | ≥ 8 (CLSI cur) and ≥ 4 (EUCAST v16.1 R, equals CLSI-cur not-S) | not used |
| Tobramycin | ≥ 4 (EUCAST R, equals CLSI-cur not-S). CLSI-cur R ≥ 8 differs in 2 of 543 dev rows: sensitivity only | not used |
| Amikacin | ≥ 16 (CLSI cur and EUCAST give the same vector) | **not-S ≥ 8** (S ≤ 4, CLSI cur) |
| Pip-tazo | ≥ 32 (CLSI cur) and ≥ 16 (EUCAST R, equals CLSI-cur not-S) | not used |

  That is 6 distinct R vectors (gentamicin 2, tobramycin 1, amikacin 1, pip-tazo 2). Controls: R ≥ 4 (meropenem, imipenem), ≥ 16 (cefepime).
- Platform and study are **never** features. They are used only for stratified reporting and one sensitivity fit (§5).

## §3. Clusters, splits and inference unit

- **Clonal groups (label-free, fixed by rule now).** From the 7-locus MLST allele profiles of the STs present in the 2,259 genomes, link STs that differ at exactly 1 locus and take connected components ("SLV-linked groups"; not eBURST clonal complexes). Groups with ≥ 20 genomes are **hold-out groups**. Counted label-free on 3 Dec 2026: **12 hold-out groups, 1,839 genomes** (sizes 595, 572, 214, 100, 77, 77, 69, 37, 34, 24, 20, 20). Genomes in smaller groups, and the 46 genomes with unassigned ST, are always training-only. The group list is frozen at lock (script and sha256 stored).
- **Leave-one-group-out (LOGO):** train on all other genomes with a usable MIC; score the held-out group. No `training`/`val` (dev-856) genome is used.
- **Eligibility of a (group, endpoint) pair**, applied at run time by rule: ≥ 10 R (or not-S) and ≥ 10 not-R (or S) among decidable held-out rows. Counts of ineligible pairs are reported. The 20 + 20 rule of r1 cannot hold for groups of 20–40 genomes.
- **Inference unit = the hold-out group.** For C2, per group: average ΔAUROC over the drug's eligible vectors, then over drugs with an eligible vector (each drug weight 1). One number per group. Cross-drug and cross-fold dependence stay inside that number.
- **Interval:** t-interval on the group-level differences with df = (eligible groups − 1), one-sided α = 0.025. Sensitivity: group-level bootstrap and delete-one-group jackknife; weights by group size. With few groups these intervals may under-cover; this is stated in every report.
- Yu 4-clade leave-one-clade-out is kept as a **descriptive secondary** (no formal test; 4 units).
- Held-out rows without an MIC are not scored at current breakpoints; they are counted.
- The training pool is fixed; the interval reflects the variation across held-out groups, not across training sets (Bates, Hastie & Tibshirani 2024 describe that distinction). Stated as a limitation.

## §4. Models (all fixed before any group is scored)

- **M1 (primary):** boosted interval-censored AFT on log2 MIC. XGBoost `survival:aft` if the user approves installing XGBoost; otherwise LightGBM with a custom interval-censored objective. The gradient and Hessian are checked against finite differences before lock. Distribution (normal or logistic) and scale: chosen by inner grouped CV on the real features inside each training set, never on held-out groups. P(R at r) = P(Y > log2 r − 1).
- **M1-lin (secondary):** linear ridge interval-censored AFT (scipy L-BFGS). **M1-E:** mean of the M1 and M1-lin probabilities, to match the structure of (a).
- **(a1) Matched binary comparator (primary):** single boosted binary model (same learner family and grid size as M1), retrained per label vector on labels re-derived from the MIC intervals; undecidable rows dropped.
- **(a) Committee (secondary):** the v6 committee (5 LightGBM + 1 logistic regression, `lgal`), retrained per label vector; undecidable rows dropped.
- **(b) Point regression (secondary, with a test):** LightGBM L2 on log2 MIC with censored bounds used as exact values; P(R) from a normal with residual SD estimated in training.
- **(c) Reference (descriptive audit only):** the v6 committee on recorded labels. Beating (c) at current breakpoints is partly by construction.
- Grids: one small grid per learner, same size for M1 and (a1), chosen in the inner CV. Seeds: 5 model seeds per fit, scores averaged.

## §5. Endpoints and tests

**Primary metric:** AUROC on decidable held-out rows (ranking; needs no cut-off and no calibration; prevalence is not part of it). Difference ΔAUROC = AUROC(M1) − AUROC(comparator), computed per held-out group and endpoint.

**C1 (superiority):** amikacin not-S (≥ 8) vs S (≤ 4) at CLSI current; M1 vs (a1); decidable held-out rows only (both arms scored on the same rows). Pass: one-sided α = 0.025, lower limit of the group-level interval of ΔAUROC > 0. **Eligibility rule (automatic):** C1 is tested only if the straddling share of amikacin MIC rows in the training pool is ≥ 15% and ≥ 6 groups are eligible; otherwise C1 is reported "not testable". Dev-856 shows 32.6% straddling; the pool share is not read before lock.

**C2 (non-inferiority):** the 6 R vectors of the 4 shifted drugs; M1 vs (a1); margin δ = 0.03 AUROC (a judgement, not derived from clinical data; sensitivity at 0.02 and 0.05). Pass: one-sided α = 0.025, lower limit of the group-level mean ΔAUROC > −0.03. No point-estimate rule. **Assay-sensitivity gate:** a drug's vectors enter C2 only if AUROC(a1) pooled over eligible groups is ≥ 0.70 (a rule that depends on the comparator only). Gated-out drugs are reported with their reason. If fewer than 3 drugs pass the gate, C2 is not tested.

**Positive result = C1 and C2 both pass.** Each is reported whatever the other shows. C2 alone = "non-inferior, no superiority". Neither is a clinical claim.

**Fixed-sequence secondary test (only after C1 and C2 have been evaluated):** M1 vs (b), one-sided superiority of ΔAUROC pooled over the C2 vectors and the C1 vector, same unit, α = 0.025.

**Other pre-registered secondaries (reported, not gating):**
1. M1, M1-E vs the committee (a): ΔAUROC with CI.
2. Brier skill score, nAUPRC, and BA at the training-fold prevalence cut-off (never 0.5), per arm.
3. Calibration slope and intercept of P(R) per arm. Interval log-likelihood vs an intercept-only null for M1, M1-lin and (b); essential agreement (±1 dilution) on exact rows.
4. Amikacin S vs not-S: "sweep bounds" on AUROC over completions of the straddling held-out rows (all-S, all-not-S, score-threshold sweep). Approximate, not proven sharp.
5. Controls (meropenem, imipenem, cefepime): ΔAUROC(M1 − a1) with the same δ; descriptive.
6. Three-class S/I(SDD)/R ranked probability score, M1 vs a pair of binary models. Descriptive (the I class is rare for tobramycin and amikacin).
7. M1 vs (c) at current and old CLSI (descriptive audit).
8. Platform-stratified AUROC; M1 refit on the largest single platform only (censoring sensitivity); per-ST error tables; panel-bound × group Cramér's V (descriptive).
9. Wrong calls within 1 dilution of the threshold vs further (no assay-noise claim); very major / major error rates (descriptive).
10. Yu 4-clade leave-one-clade-out results (descriptive).

## §6. Power and feasibility (honest notes)

- Own arithmetic (noncentral t; SD = between-group SD of group-level ΔAUROC, **unknown**; α .025 one-sided; margin 0.03): true Δ = 0 / −0.01. G = 6: 0.51 / 0.26 at SD 0.03; 0.22 / 0.12 at SD 0.05. G = 8: 0.68 / 0.37; 0.31 / 0.16. G = 12: 0.88 / 0.56; 0.47 / 0.24. For C1 with a true gain of 0.03 the numbers equal the Δ = 0 column. Eligible groups per endpoint will probably be fewer than 12.
- Dev-856 shows (a1) keeps ≥ 98.8% of rows at every R threshold, so a superiority win at R thresholds is unlikely; only amikacin S ≤ 4 loses rows (32.6%, concentrated in ST16 and "other").
- C1's mechanism (dropped rows skew the training lineages; V = 0.596) is a hypothesis from dev descriptive counts. Nothing says M1 will win.
- **Nothing here guarantees a positive result.** A null on C1, C2 or both is a real possibility.
- Compute: one LOGO run = ≤ 12 groups × 4 shifted drugs × ≤ 3 label vectors × 7 arms × 5 seeds, plus inner CV. Timed on dev before lock.

## §7. Dev-only sanity check (after lock, before any group is scored)

- Data: dev-856 only, pan-matrix features (777 genomes; 0 of 856 have AMRFinderPlus output). The feature mismatch with §2 is a known limitation, so **no accuracy or SD threshold is tied to this check.**
- Split: 5-fold GroupKFold by MLST ST.
- Proceed to §3–5 only if all hold: (i) the M1 gradient check passes; (ii) on at least 3 of the 4 shifted drugs, held-out interval log-likelihood of M1 beats the intercept-only null (Shuaibu's LOSO scores for these drugs were near 0 nats); (iii) the pooled calibration slope of P(R) at CLSI current for M1 is in [0.7, 1.3]. The numbers 3 of 4 and [0.7, 1.3] are judgements, not derived.
- If the check fails: **fallback (pre-registered):** an audit paper on label staleness, censoring structure and partial-identification bounds, descriptive only, no model-superiority claim. No group is scored.
- If annotating dev-856 with AMRFinderPlus is approved first (needs BV-BRC assemblies), the check uses those features. The choice is made before lock.

## §8. Stop rules

- S1: dev check fails → fallback in §7; no group is scored.
- S2: fewer than 6 eligible groups for an endpoint → that endpoint is descriptive only. If C1 is not testable, only C2 and the secondaries run.
- S3: the M1 gradient check fails, or XGBoost cannot be installed and the fallback is not ready → fix before lock; never after.
- S4: peak RSS > 2.5 GiB → fewer threads; arms and seeds never change.

## §9. Deviations policy

- Any change after lock goes to `v7/DEVIATIONS.md` with time (IST), reason and the affected sections, before any affected result exists.
- After any group prediction exists, only bug fixes are allowed. Both the original and the fixed results are reported.
- No tuning on held-out groups. No change of thresholds, margins, drugs, groups or metrics after seeing results.
- Unlisted variants are never treated as neutral. No feature family is dropped because it is lineage-associated.

## §10. Open items before lock

1. Neon round 3 (blocking flaws only).
2. User OK to install XGBoost (software only) or use the LightGBM fallback.
3. User decision on annotating dev-856 with AMRFinderPlus (BV-BRC assemblies; t80u scope to confirm).
4. Freeze the clonal-group list and script (sha256) at lock.
5. Optional, needs the user's OK: a second species (E. coli aminoglycosides, same deposit) to add groups. Not part of this draft.
