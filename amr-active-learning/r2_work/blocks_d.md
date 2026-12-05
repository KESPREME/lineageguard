### 5.2 Split inside the pool only (never T′) [r2]

For screen seed s, pair p and each **evaluation clade** c of p — the same clades §6 evaluates: the 3 largest eligible verified clades, or 2 if only 2 are eligible, determined after §3.1 exclusions. The v5.1 screen code's `max_clades=4` is replaced by this rule, so no pair can pass on a clade that is never evaluated.

1. Outer split: v5.1 C4 `grouped_split` of clade c with split seed `zlib.crc32(b"v6-split|%s|%s|%d" % (pair, clade, s))`. This gives U′(s) and T′(s). **No T′(s) row is scored, predicted or used in any way in the screen.**
2. Inner split: the same constrained grouped split applied to U′(s) alone, with seed `zlib.crc32(b"v6-inner|%s|%s|%d" % (pair, clade, s))`. Single-linkage clusters are recomputed within U′(s), with test fraction 0.27–0.33 of |U′| and |π_inner-val − π_U′| ≤ 0.05. This gives U′_a (inner pool) and U′_b (inner validation). Only pool labels enter this prevalence check.
3. Zero-shot: the v5.1 learner fitted on L0, scored on U′_b, giving AUROC and nAUPRC.
4. Augmented oracle: the v5.1 learner fitted on L0 ∪ U′_a, with U′_a weighted as target (W = min(n_S/100, 10)) and weighted χ² refit, scored on U′_b.
5. Augmented gap = augmented nAUPRC − zero-shot nAUPRC, on U′_b.
6. The within-clade oracle (U′_a → U′_b) is reported, not gated (as v5.1).

"The v5.1 learner" is the full evaluation committee (5 stratified-bootstrap LightGBMs + 1 L2-logit, `committee.Committee`), as in `lgal/screen.py` at `f2a07e2`. The "3 fits per clade" in §8.4 are steps 3, 4 and 6.

**C4 fallback (unchanged v5.1 rule, now stated).** `split.grouped_split` makes up to 500 draws. It returns the first draw that meets both the size band and the prevalence bound. If none does, it returns the draw with the smallest score |frac − 0.30|/0.03 + |Δπ|/0.05 and flags `constrained_ok = False`. Fallback counts are reported per cell for the outer, inner and evaluation splits. A fallback split is used, not discarded.

### 5.3 Gate (thresholds unchanged)

- Per seed: the median over clades of zero-shot AUROC, zero-shot nAUPRC and augmented gap.
- Per pair: the median of each across the 5 screen seeds.
- **Pass** if the 5-seed median zero-shot AUROC is in **[0.58, 0.88]**, the 5-seed median zero-shot nAUPRC is in **[0.15, 0.85]**, and the 5-seed median augmented gap is **≥ 0.10**.
- **The 0.88 cap is not raised.**

### 5.4 Stop rule

- **If fewer than 3 pairs pass, v6.0 closes as a null. No AL evaluation is run, and that is the reported result.**
- If 3 or more pass, the evaluation pairs are the passing pairs ranked by 5-seed median augmented gap (ties go to larger labelled n), **up to 4 pairs** in total. This replaces v5.1's "at most 2 per species", which could not satisfy a 3-pair stop rule when most candidates are Kp. The cap of 4 is set by compute (§8.4; open decision O2).

### 5.5 Disclosure [r2]

Screen pools U′(s) overlap genomes that will later be in evaluation test sets T′(e), because each clade is reused. The screen never scores T′(s), but it does see labels of genomes that become evaluation test genomes. With test fraction ≈ 0.30, a genome is in at least one of the 5 screen pools with probability 1 − 0.3^5 ≈ 0.998 (0.996–0.999 over the 0.27–0.33 band). This is why the status of the whole v6.0 source-LOCO study is fixed in advance as internal validation (development), not confirmatory (header, O1).

## 6. Evaluation design (replaces the v5.1 5-seed pilot) [r2]

- Cells: (pair, held-out clade) for each evaluation pair, using the 3 largest eligible verified clades (2 if only 2 are eligible, e.g. Sa ciprofloxacin), after §3.1 exclusions. These are exactly the screened clades (§5.2). L0 = all other verified clades (v5.1 §3 item 4).
- Evaluation split seed per (cell, seed e): `zlib.crc32(b"v6-split|%s|%s|%d" % (pair, clade, e))`, so Kp drugs that share a clade no longer reuse the same split draws. One split per (cell, seed), shared by all arms. Correlation between cells that share a clade remains, because they share genomes (§8.3).
- Split, learner, filter refit, w_cap, committee and LightGBM settings: v5.1, unchanged.
- Fitting scope: χ² selection, the pool distance kernel, σ, strata, π_K, EPIG and every learner are fitted on L0 ∪ A_r (or on the pool without labels, where v5.1 says so). lgal at `f2a07e2` fits no feature scaler (binary features; the L2-logit takes raw 0/1 inputs). If v6.0 code adds any scaler or preprocessor, it is fitted on L0 ∪ A_r only, never on T′.
- Arms: §7. Seeds: §8.3. Every arm shares the (cell, seed) split and the round-0 committee (as v5.1).
- The engineering gate (peak RSS ≤ 2.5 GiB) is kept. K2 (random B50 − B0 ≥ +0.03 on ≥ 2 clades) and K4 are **reported descriptively per pair**. They are not go/no-go gates for v6.0, because the evaluation is the pre-registered test itself.
- Leakage rules (v5.1, `alloop.py` header) apply to the new arms too: T′ never enters feature selection, distances, σ, strata, π_K, EPIG, the PPLD score or facility location.

## 7. Arms

| Code | Arm | Status |
|---|---|---|
| B0 | Source-only (round 0 only) | unchanged |
| B1 | Uniform random | unchanged |
| B1s | **Lineage-stratified random** | **new baseline** |
| B3 | Margin (uncertainty without lineage) | unchanged |
| B6 | TypiClust-Phylo | unchanged |
| LICA | LICA v5 (EPIG + three-state catalogue term + facility location, CELF) | unchanged; not renamed or re-described as novel |
| PPLD | Prior–posterior lineage discordance | **new, exploratory** (§7.7) |

### 7.6 B1s specification (new) [r2]

- Pool order: pool genomes are sorted by `genome_id` (string order) before D and the linkage are computed, so ties do not depend on input row order.
- Strata: average-linkage hierarchical clustering of the **round-0 pool-only distance matrix D** (`distances.pool_distance` on the round-0 L0-fitted SNP selection; T′ excluded; the same D as LICA and TypiClust-Phylo), cut with `fcluster(..., t=10, criterion="maxclust")`. Strata are fixed for all rounds. `maxclust` can return fewer than 10 clusters when distances tie; the realised number of strata is used as is and reported.
- Why this choice: the pool is a single held-out clade, so a clade-level stratum would be trivial. The v5.1 split clusters at the 5th-percentile cutoff are mostly tiny, and a batch of 10 spread over them is near-uniform random. k = 10 equals the batch size, so one round can touch every stratum. It uses no labels.
- Collapse check (reported, not gated): per cell-seed, the realised number of strata, the largest stratum's share of the pool, and the effective number of strata exp(H) with H the Shannon entropy of stratum sizes. If B1s mostly collapses to one giant stratum, B1s behaves like B1; that is reported, and B1s stays in 𝔅. Whether collapse happens on Kp/Sa pools is unknown until the evaluation runs.
- Allocation per round: let n_g be the unlabelled count in stratum g. The quota for the batch of b = 10 is proportional to n_g, by the largest-remainder (Hamilton) method, with remainder ties broken by the arm RNG. Draw uniformly without replacement within each stratum. If a stratum runs out, its shortfall is reallocated by the same rule over the non-empty strata.
- RNG: `default_rng(seed*97 + zlib.crc32(b"B1s_stratrandom") % 1000)` (v5.1 C7 scheme), created once per (cell, seed, arm) and persisting across rounds 1–5, as `alloop.run_clade` already does for every arm. Checked: with offsets B0_source 228, B1_random 260, B3_margin 413, B6_typiclust 28, LICA_v5 24, B1s_stratrandom 518 and PPLD 462, no two (arm, seed) pairs over seeds 2001–2060 share an RNG seed. The implementation asserts this.

### 7.7 PPLD (novelty candidate) and its overlap with LICA [r2]

**How LICA's existing catalogue term works (`lgal/alloop.py::_lica_select`):**
- The node weight is a = (1 − γ)·ũ + γ·d̃ + ε0, with γ = 0.5 and ε0 = 0.05.
- ũ is EPIG, rank-normalised (zero in round 0).
- For graded genomes (K ∈ {R+, N}), d̃ is the rank-normalised |p̄(x) − π_K|. π_K is the source-label rate P(R | tier). For U? genomes, d̃ = ũ.
- a feeds a facility-location objective Σ_j a_j max_{i∈S∪A} sim_ij over the pool, maximised by CELF. That objective already favours representative points in dense, uncovered regions of the pool.

**What PPLD would be:**
- Discordance term: δ(x) = |p̄_r(x) − q_d(x)| if K(x) ∈ {R+, N}; δ(x) = 2·min(p̄_r(x), 1 − p̄_r(x)) if K(x) = U?. **[r2]** For U? genomes, PPLD uses committee uncertainty instead of the prior, so a U? genome with c = 0 is never scored against a prior of 0. That keeps "U? is never neutral".
- Score: s(x) = δ(x) × f_{g(x)}, where p̄_r is the 6-member committee mean at round r, q_d is the frozen §4.2 prior, and f_g = n_g / Σ_h n_h is the unlabelled fraction of x's B1s stratum.
- Greedy batch **[r2, corrected]**: pick x* = argmax s; then decrement n_{g(x*)} by 1, recompute f_h = n_h / Σ_j n_j for every stratum h, and rescore. Ties are broken by the arm RNG (`default_rng(seed*97 + zlib.crc32(b"PPLD") % 1000)`, persisting across rounds). Round 0 uses the round-0 committee.
- A labelled genome leaves the pool, so PPLD never re-queries the same genome. It can still spend several picks on a group whose discordance persists. That is a disclosed limitation of an exploratory arm, not a fix target.

**Overlap verdict: substantial (and larger in r2).**
- PPLD's core signal, disagreement between the model and a catalogue prior, is already LICA's d̃ term. LICA's facility location already does the job of the stratum-frequency multiplier. With the r2 U? rule, PPLD also mirrors LICA's U? fallback to uncertainty.
- PPLD differs in these ways:
  - The prior is a count-graded, label-free q instead of a source-calibrated 2-tier π_K.
  - It has no EPIG.
  - It uses an explicit stratum-frequency weight instead of facility location.
- PPLD is best described as a **simplified variant or ablation of LICA's catalogue-disagreement term, not a new method in kind**. Literature novelty of this variant has not been checked and is **unverified**.
- It is pre-registered as a separately named **exploratory** arm [O9]. It is not part of the primary or secondary tests, because adding it to the intersection–union family (§8.1) would change the primary hypothesis.

