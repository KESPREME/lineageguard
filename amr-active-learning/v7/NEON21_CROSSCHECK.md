# NEON21_CROSSCHECK: cross-check of Neon (High) round 1 on v7 ("D1+")

Prepared 3 Dec 2026, 01:00 IST, by Grok Bot (research assistant). No AI is an author. Nobody was contacted. No account or sign-up was used. No model was fitted. No held-out clade (`clade_k`) row, no T′ label and no sealed outer label was read. Only dev-856 rows (Kp genomes that are `training`/`val` in every Yu split) were read for new counts.

Reviewer input: Neon round 1 recommendation as relayed in the brief (the response file is not saved on the box; `gemini_ask/gemini_prompt21_neon.md` is the prompt). Every number below comes from a file named beside it.

New files this round:
- `v7/desc_stats_v7r2.py` → `v7/desc_stats_v7r2_dev856.json` (sha256 `e434d609…5926`). Dev-856 only.
- `v7/overlap/`: Zenodo code package `zenodo_package.zip` (762 kB, code and small result tables only; md5 `40c2ac2f…1e5d` matches the record; the 102 MB `amr_genes.csv` data file was **not** fetched), GitHub files `gh_root_README.md`, `gh_benchmark_README.md`, `gh_reinterpret_data_with_mic.py`, `gh_clsi_breakpoints_20250527.csv`, and the public EUCAST v16.1 breakpoint PDF `eucast_v16.1.pdf`.

---

## 1. Overlap check

### 1.1 Shuaibu 2026, Zenodo doi:10.5281/zenodo.23279195 (README and code read)

What it does (README §1–4, `results/stage4_per_drug_2x4.csv`):
- 77,382 lab-measured MIC readings, 41 drugs, 5,584 BV-BRC Kp genomes, 22 study strata, 76.6% censored.
- Features: BV-BRC `sp_gene` AMR gene presence/absence.
- Four censoring strategies (bound substitution, complete-case, dichotomisation, interval-censored likelihood) × two model classes (linear, gradient-boosted AFT "IntervalBoost", own implementation; cites XGBoost `survival:aft`, Barnwal, Cho & Hocking, *J Comput Graph Stat* 2022;31:1292–1302, as quoted in the README, DOI not checked).
- Validation: random K-fold, leave-one-study-out (LOSO), label permutation.
- Score: held-out interval-censored Gaussian log-likelihood per reading vs an intercept-only null.
- Headline: interval likelihood beats bound substitution under LOSO (+0.858 nats linear, +1.028 boosted, 26/26 drugs). But under LOSO only 3/26 drugs beat the null, and only gentamicin survived the permutation screen. LOSO was not distinguishable from permuted labels across the panel (+0.008 nats, P = 0.48).
- LOSO interval-model scores for our drugs, linear / boosted (nats vs null): amikacin 0.005 / −0.028; gentamicin 0.068 / 0.013; pip-tazo −0.106 / 0.081; tobramycin −0.007 / 0.042.
- Interval convention: `">64"` → `[log2 64, ∞)`, `"≤0.25"` → `(−∞, log2 0.25]` (`mic_censoring.py` description).
- The word "breakpoint" does not appear in the README, code or result files (`grep -ri breakpoint`: no hits).
- Manuscript: "Submitted to *Microbial Genomics*, 2026" (README). Not found published; **UNVERIFIED**.

Overlap with D1+: **high on the method.** The censored likelihood, the boosted AFT, the linear AFT, the Kp BV-BRC corpus, gene-presence features, the bound-substitution baseline (our (b)) and the log-likelihood-vs-null score all exist there. **Not covered:** reading categories at breakpoints, breakpoint revision (old CLSI → current CLSI / EUCAST), categorical metrics (balanced accuracy, AUROC, VME/ME), phylogenetic clade hold-out, and comparison with per-breakpoint retrained classifiers. So D1+'s novelty has to be stated as **breakpoint portability under lineage shift**, not "censored likelihood for MIC". Shuaibu must be cited as the method precedent.

Warning for us: on the same drugs, the interval model barely beats an intercept-only null under study hold-out. A log-likelihood primary endpoint would likely be null.

### 1.2 Aselstyne et al. 2026, bioRxiv doi:10.64898/2026.06.28.734076; github chandar-lab/amr-pred (abstract, both READMEs, relabelling script and breakpoint CSV read)

What it does:
- 9 species–drug pairs from the NCBI AST browser; Kp pairs are meropenem and tobramycin (`config/dataset/`).
- Relabels by MIC with CLSI breakpoints, cited as M100 35th ed. 2025 (`benchmark_README`). Censored MICs are "doubled for `>`, halved for `<`" and thresholded; isolates between S and R are **dropped** (`reinterpret_data_with_mic.py`, README). This is bound substitution plus dichotomisation, not a censored model.
- k-mer features, XGBoost and others; phylogenetic folds from dashing distances + Ward clustering; an external clinical test set (NCBI records 2025-07-28 to 2026-09-22).
- Abstract: up to 19% label swap; random CV "yielding closer F1 scores than phylogeny-aware splits in all cases" when compared with the external clinical set.

Overlap with D1+: **moderate on comparator (a)** (relabel-then-classify). No interval-censored model, no multi-breakpoint read-out, no clade hold-out claim of superiority.

Observation, not verified against their outputs: in `gh_clsi_breakpoints_20250527.csv` the *Klebsiella pneumoniae* rows carry pre-revision values (amikacin 16/64, gentamicin 4/16, tobramycin 4/16, pip-tazo 16/128), while *E. coli* and *Enterobacter cloacae* rows carry the revised ones (4/16, 2/8, 2/8, 8/32). If their Kp tobramycin set was labelled from that row, it used the obsolete CLSI breakpoint. We have not checked their output files, so this must not be stated as their error in any paper without checking. Nobody will be contacted.

Context to report honestly: their finding that phylogeny-aware splits under-estimated external clinical F1 is a caveat to our clade hold-out framing. It does not invalidate a clade hold-out as a stress test, but the paper must not claim the clade hold-out predicts clinical performance.

## 2. Breakpoints (mg/L, Enterobacterales)

| Drug | CLSI old (≤S / ≥R) | CLSI current (≤S / ≥R) | EUCAST v16.1 (S≤ / R>) | Sources |
|---|---|---|---|---|
| Gentamicin | 4 / 16 (I 8) | 2 / 8 (I 4), M100-Ed33, 2023 | 2 / 2, bracketed "(2)" for systemic infections | CLSI AST News Update 2023 Table 2; FDA rationale page (gentamicin, tobramycin, amikacin); Schuetz et al., *J Clin Microbiol*, doi:10.1128/jcm.01623-23; EUCAST v16.1 PDF |
| Tobramycin | 4 / 16 (I 8) | 2 / 8 (I 4), Ed33 | 2 / 2, bracketed for systemic | same |
| Amikacin | 16 / 64 (I 32) | 4 / 16 (I 8), Ed33 | 8 / 8, bracketed for systemic | same |
| Pip-tazo | 16/4 / 128/4 (I 32–64) | 8/4 / 32/4 (SDD 16/4), M100-Ed32, 2022 | 8 / 8 (ATU 16) | FDA "Piperacillin Tazobactam – Injection products" and FDA rationale page; EUCAST v16.1 |
| Meropenem (control) | — | 1 / 4 | 2 / 8 | CLSI: **UNVERIFIED** (secondary only: amr-pred CSV citing M100-Ed35); EUCAST v16.1 verified |
| Cefoxitin (control) | — | 8 / 32 | screen only, no clinical breakpoint | CLSI: **UNVERIFIED** (secondary only); EUCAST verified |
| Imipenem, cefepime, tetracycline | — | 1/4; 2/16 (SDD 4–8); 4/16 | 2/4; 1/4; none | CLSI **UNVERIFIED** (secondary only); EUCAST verified |

- The FDA now recognises the CLSI M100 36th ed. (2026) with listed exceptions (FDA "Notices of Updates", checked 3 Dec 2026), and its rationale page recognises the Ed33 aminoglycoside values above.
- "Unchanged since 2017" for the controls is **UNVERIFIED**. M100 itself was not read (paywalled / account needed).
- On a doubling grid, EUCAST "R > x" equals "reported MIC ≥ 2x". So the R thresholds used are: gentamicin / tobramycin 16 (old), 8 (CLSI), 4 (EUCAST); amikacin 64, 16, 16; pip-tazo 128, 32, 16. Amikacin's CLSI-current and EUCAST R thresholds coincide.

## 3. Dev-856 descriptive counts (`v7/desc_stats_v7r2_dev856.json`)

Rules: unit mg/L, non-disk methods; off-grid values rounded up to the next doubling dilution (gentamicin 1, tobramycin 8, amikacin 1, meropenem 4 rows); genomes with conflicting intervals dropped (gentamicin 5, amikacin 4, meropenem 2, imipenem 4). Lineage proxy = MLST ST, because dev-856 genomes carry no `clade_k` label by construction. ST groups: ST258 335, ST16 116, ST512 42, ST17 33, ST34 25, other 305.

### 3.1 How many intervals can be categorised

| Drug | n | R vs not-R decidable: CLSI old / current / EUCAST | S vs not-S decidable at CLSI current | R/not-R flips old → current |
|---|---|---|---|---|
| Gentamicin | 686 | 100 / 100 / 99.6% | 99.6% | 65 (9.5%) |
| Tobramycin | 543 | 99.4 / 100 / 100% | 100% | 95 (17.6% of 540) |
| Amikacin | 585 | 99.5 / 98.8 / 98.8% | **67.4%** (191 straddle) | 168 (29.2% of 575) |
| Pip-tazo | 614 | 100 / 100 / 100% | 100% | 72 (11.7%) |
| Meropenem | 598 | — / 99.8 / 98.5% | 99.8% | control |
| Cefoxitin | 557 | — / 100 / — | 100% | control |

**Key finding.** For the R vs not-R endpoint, the relabelled classifier (a) loses ≤ 1.2% of rows. So D1+ cannot beat (a) by "keeping rows (a) must drop", except for amikacin's S breakpoint. Any gain over (a) must come from sharing information across thresholds. A superiority hypothesis over (a) has a low prior. A **non-inferiority** test vs (a) is the honest way to test "train once, read at any breakpoint".

### 3.2 Per-ST counts (R / not-R at CLSI current; full table in JSON)

- Amikacin: ST258 188/45, ST16 7/91, ST512 29/12, ST17 2/25, ST34 13/4, other 24/138.
- Tobramycin: ST258 223/10, ST16 72/28, other 94/60, ST512 8/8.
- Pip-tazo: ST258 210/12, ST16 73/37, other 127/105.
- Gentamicin: ST258 118/125, ST16 9/100, other 122/118.
R prevalence differs strongly by lineage, so the lineage-prevalence shortcut stays a live risk.

### 3.3 Panel lower limit vs lineage (Cramér's V; permutation null, 2,000 shuffles)

| Drug | V (ST × left-censor bound) | V (platform × left bound) | V (ST × platform) | V (ST × S-straddle, CLSI current) |
|---|---|---|---|---|
| Gentamicin | 0.261 (null p95 0.188, p 0.002) | 0.773 | 0.318 | 0.134 (p 0.07) |
| Tobramycin | 0.277 (null p95 0.286, p 0.06) | 0.810 | 0.411 | — |
| Amikacin | 0.282 (null p95 0.177, p < 0.001) | 0.805 | 0.425 | **0.596** (null p95 0.138) |
| Meropenem | 0.249 (p 0.01) | 0.744 | 0.415 | 0.067 |
| Cefoxitin | 0.098 (p 0.94) | 0.630 | 0.259 | — |

Amikacin straddling rows (mostly "≤8"): ST16 81/98, other 69/163, ST17 16/27, but ST258 24/238. V(platform × straddle) = 0.563. **The neon concern is confirmed:** censoring bounds are set by the panel, and the panel is associated with lineage. Any analysis that drops straddling rows (comparator (a) at amikacin S≤4) drops them selectively by lineage. Also, the interval likelihood assumes censoring is non-informative given the features; that holds only if panel choice is independent of MIC given the genome, which is **unverified**.

## 4. Point-by-point verdicts

| # | Reviewer point | Verdict | Evidence / change |
|---|---|---|---|
| 1 | One interval-censored AFT model on log2 MIC intervals, boosted + linear | **Accept, modified** | LightGBM has no AFT objective; XGBoost is not installed in `lgal/.venv` (checked). Primary M1 = boosted interval-censored normal AFT (XGBoost `survival:aft` if the user OKs installing it; otherwise a LightGBM custom objective, gradient checked by finite differences before lock). Linear AFT is secondary. One primary model only, to limit multiplicity. |
| 2 | Read P(MIC ≥ b) at any breakpoint without retraining | **Accept, made precise** | Latent log2 MIC Y; reported dilution k means Y ∈ (k−1, k]; "≤k" → (−∞, k]; "<k" → (−∞, k−1]; ">k" → (k, ∞); "≥k" → (k−1, ∞). P(reported ≥ r) = P(Y > log2 r − 1). This differs by half a dilution from Shuaibu's `[log2 64, ∞)` for ">64"; the grid convention is fixed in the plan. |
| 3 | Comparator (a): classifier on labels re-derived at the target breakpoint | **Accept; hypothesis reframed** | §3.1: (a) keeps ≥ 98.8% of rows at every R threshold. Primary vs (a) becomes non-inferiority (margin −0.02 balanced accuracy), with superiority reported as secondary. |
| 4 | Comparator (b): point regression treating censored values as exact | **Accept as secondary baseline** | Same as Shuaibu's "naive" bound substitution; no novelty claim. |
| 5 | Comparator (c): classifier on recorded labels | **Accept; labelled "partly by construction"** | Recorded labels match old CLSI in 96.7–99.3% of dev rows (`desc_stats_dev856.json`), so beating (c) at current breakpoints mostly shows that relabelling matters. Controls (meropenem, cefoxitin) test that M1 does not beat (c) where nothing shifted. |
| 6 | Existing clade hold-out | **Accept, modified** | No AL pool now, so leave-one-clade-out over the 4 verified Kp clades (v6 `verified_clades`), up to 16 shifted-drug cells. Status: pre-registered development (v6 screen saw these labels). Aselstyne's split-vs-clinical result reported as a caveat. |
| 7 | Score all test rows with interval log-likelihood and censored Brier | **Modify: secondary, not primary** | Log-likelihood exists only for MIC models, not classifiers. Shuaibu LOSO scores for these drugs are near 0 nats vs null (§1.1), so a log-likelihood primary is likely null and not comparable across arms. Brier on decidable rows for every arm; log-likelihood vs intercept-only null for M1 and (b). |
| 8 | Partial-identification [min, max] bounds on AUROC/nAUPRC for straddling rows | **Accept, scoped** | R thresholds: ≤ 1.2% straddle in dev, so bounds are expected to be narrow. Amikacin S≤4: 32.6% straddle, wide bounds. Sharp bounds over all completions are not computed; the plan uses the two all-one-class completions plus a score-threshold sweep, called "sweep bounds" and labelled approximate. |
| 9 | Near (≤ 1 dilution) vs far error breakdown, no assay-noise claim | **Accept** | Descriptive only. |
| 10 | Check overlap with Shuaibu 2026 | **Done** | §1.1: method overlap high; breakpoint portability and clade hold-out not covered. Must cite. |
| 11 | Check overlap with Aselstyne 2026 / amr-pred | **Done** | §1.2: overlap on relabelling (our (a)); Kp breakpoint-CSV observation; caveat on phylogeny-aware splits. |
| 12 | Panel lower limit vs clade association | **Done on dev with an ST proxy; confirmed** | §3.3. Plan adds platform-stratified reporting, keeps platform out of the features, and makes amikacin S≤4 a secondary analysis, not primary. A clade-level version is computed only at evaluation and is descriptive. |
| 13 | Drugs: amikacin, gentamicin, tobramycin, pip-tazo + unshifted controls | **Accept** | Controls: meropenem and cefoxitin (both have 4 verified clades). Their CLSI values are **UNVERIFIED** against M100 (secondary source only). Tetracycline has no EUCAST breakpoint. |

## 5. Extra issues found (not raised by the reviewer)

- **Dev features.** 0 of 856 dev genomes have AMRFinderPlus output or an assembly on the box; 777 are in the Panaroo pan matrix (`desc_stats_dev856.json`). The dev check must use pan-matrix features, which differ from the evaluation features. Annotating dev genomes would need their BV-BRC assemblies; t80u approved BV-BRC public assemblies, but this round was told not to download, so the user should confirm before it is done.
- **Clade rows without MIC.** Held-out rows with only a recorded S/R label cannot be relabelled. They are excluded from current-breakpoint scoring and counted.
- **Cell dependence.** Leave-one-clade-out cells share training clades; a t-test across cells treats them as independent and is anti-conservative. Stated as a limitation, with a per-drug sign-consistency check.
- **Power.** Unknown SD of the cell-level difference. With 16 cells and true Δ = 0, NI power (margin 0.02) is 0.98 / 0.82 / 0.60 / 0.45 at SD 0.02 / 0.03 / 0.04 / 0.05. If the true Δ is −0.01, power falls to 0.60 / 0.36 / 0.25 / 0.19 (noncentral t, own calculation; SD values are assumptions, not measured).
