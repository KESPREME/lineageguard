# LineageGuard-AL — PLAN v5.1 (locked amendment to PLAN_v5)

Status: LOCKED before any K. pneumoniae or S. aureus data is downloaded and before any confirmatory target-test (T) label is used. The SHA-256 of this file and the lock time are recorded in `PLAN_v5.1.lock` and in the `lgal/` git history.

Prepared 26 Nov 2026 (IST) by Grok (research assistant). No AI is an author. Nobody was contacted. No sign-up was made. No sealed outer label was touched.

Base document: `PLAN_v5.md` (unchanged). Every rule in PLAN_v5 stays in force unless this file replaces it.
Evidence: `NEON15_CROSSCHECK.md`, `/workspace/gemini_ask/gemini_response15_neon.md` (Neon, High), `pilot_v5/PILOT_REPORT.md`, `pilot_v5/pilot_results.json`, `pilot_v5/screen_results.json`.
User approval (26 Nov 2026): lock v5.1, then fetch the public Yu et al. K. pneumoniae and S. aureus files from Mendeley Data `doi:10.17632/zs2mbjv7dn.3` only.

---

## 0. Why this amendment exists

The E. coli pilot (PLAN_v5 §5.1) was an engineering shakedown, not a valid test of LICA:

1. `lgal/data.py` treated every value of the Yu `split` column as a clade. `training` (811 rows on cipro) and `val` (642) are not genetic clades.
2. All 7 E. coli pairs failed the within-clade oracle-gap gate. On 6 of 7 pairs the within-clade-only oracle was worse than zero-shot, because it discards the source data the learner actually uses.
3. The catalogue proxy was inert on ciprofloxacin (0 determinant columns), because QRDR point mutations are not in a pangenome.
4. Seed variance was high (clade_2 B0 SD 0.163; clade_3 B0 SD 0.232). Causes: cluster-blocked test draws with no size or prevalence constraint, a feature filter fitted on L0 only, and per-genome target weight W = n_S/m0 = 15.35.

**This amendment is the single logged design iteration allowed by PLAN_v5 §5.1 rule 3.** It is spent once, as one bundle, before new species are screened. No further design change is allowed before Freeze 1 without a new, separately logged and user-approved version.

## 1. Changes (the whole bundle)

### C1. Headroom gate: augmented gap, prospective only

- Replaces PLAN_v5 §3 screen item 2.
- Augmented oracle = the v5.1 learner (§C5–C6) trained on L0 ∪ U′ (all source clades plus the whole pseudo-target pool, pool weighted as acquired target data), scored on T′.
- Augmented gap = augmented-oracle nAUPRC − zero-shot nAUPRC on the same T′.
- **Gate: median source-LOCO augmented gap ≥ 0.10.** The transfer windows stay: median zero-shot AUROC ∈ [0.58, 0.88] and nAUPRC ∈ [0.15, 0.85].
- The within-clade-only oracle gap is still computed and reported, but is not a gate.
- Scope: applied only to species not yet screened (K. pneumoniae, S. aureus). **E. coli pairs stay exploratory/shakedown.** E. coli–ciprofloxacin (augmented gap 0.172 under v5) is not retroactively qualified.

### C2. Real AMRFinderPlus 4.2.7 with `--organism`

- The catalogue K(x) ∈ {R+, N, U?} and the protected feature block come from AMRFinderPlus 4.2.7 run on each genome's assembly with `--organism Klebsiella_pneumoniae` or `--organism Staphylococcus_aureus` (database 2026-10-29.1 already on the box), with point-mutation reporting.
- Mapping: R+ if an AMR element (gene or POINT) is reported whose class/subclass covers the drug. N only if no such element is reported **and** the run screened the drug's known loci for that organism. Otherwise U?. Unlisted or unrecognised variants are U?, never N.
- **Requirement for a qualified pilot:** real AMRFinderPlus calls for 100% of analysed genomes.
- **Known constraint, stated before download:** the Mendeley deposit holds pangenome tables, core-SNP VCFs, annotations and metadata, not per-genome assemblies. The assemblies are on BV-BRC, which is outside the current approval. If assemblies are not available locally, AMRFinderPlus cannot be run on these pairs. That is logged as a deviation, never faked, and the pilot then runs with the fallback proxy below and is labelled **UNQUALIFIED (advisory)**. A qualified go/no-go then needs a user-approved assembly fetch and a re-run.
- **Fallback proxy (pre-specified now, used only under that deviation):** pangenome-annotation regex on Yu gene names + annotation text.
  - K. pneumoniae: aminoglycosides (amikacin, gentamicin, tobramycin) `(aac|aph|ant|aad|arma|rmt|npma)`; cefepime `(ctx-m|ctxm|kpc|ndm|vim|imp-|oxa-48|oxa48|cmy|dha)`; cefoxitin `(cmy|dha|fox|acc|mox|act-|kpc|ndm|vim|imp-|oxa-48|oxa48)`; imipenem, meropenem `(kpc|ndm|vim|imp-|oxa-48|oxa48|oxa-181|oxa-232|carbapenem)`; piperacillin_tazobactam `(ctx-m|ctxm|kpc|ndm|vim|imp-|oxa-|tem|cmy|dha)`; tetracycline `(tet)`; nitrofurantoin `(oqx)`.
  - S. aureus: cefoxitin, methicillin `(meca|mecc)`; erythromycin `(erm|msr|mph|mef|ere)`; clindamycin `(erm|lnu|lin[ab]|vga|lsa|cfr)`; ciprofloxacin `(qnr)`.
  - **Absence may map to N only for gene-acquisition-dominated drugs:** K. pneumoniae aminoglycosides and tetracycline; S. aureus cefoxitin, methicillin, erythromycin, clindamycin. For every other drug (β-lactams and carbapenems in K. pneumoniae, where porin and chromosomal changes also act; ciprofloxacin and nitrofurantoin, where point mutations dominate), absence of a listed gene maps to **U?**, never N. This also corrects the v5 proxy, which mapped unscreened absence to N.

### C3. Verified genetic-cluster clades

- Fix in `data.py`: only Yu `split` values matching `clade_<k>` are clades. `training` and `val` are **not** clades. Their rows are excluded from L0, from pseudo-targets, and from every gate. Their counts (n, R, S) go into a disclosed audit table only.
- Verification rule (pre-stated): a `clade_<k>` is "verified" if its median within-clade core-SNP Hamming distance (on the cached SNP block) is smaller than its median distance to genomes of the other `clade_*` values. Unverified clades are reported and excluded.
- Eligibility (fixes a v5 code mismatch with PLAN_v5 §3 item 2): ≥ 40 R, ≥ 40 S, and n ≥ 215 so that N_pool = ⌊0.7 n⌋ ≥ 150. The v5 code used n ≥ 150.
- Source set L0 for a held-out clade = all other verified clades (eligible or not).

### C4. Tighter grouped split (variance fix 1)

- Keep within-clade single-linkage clusters at the 5th-percentile Hamming cutoff; whole clusters only (no near-duplicates across U′/T′).
- New constraint: accept a split only if n_test ∈ [0.27 n, 0.33 n] **and** |π_test − π_clade| ≤ 0.05.
- Procedure: for draw k = 0 … 499, shuffle clusters with seed (seed, k); add clusters in order, skipping any cluster that would push n_test above 0.33 n; accept the first draw meeting both constraints. If none does, use the draw minimising |n_test/n − 0.30|/0.03 + |π_test − π_clade|/0.05 and flag it.
- The split is computed once per (pair, clade, seed) and shared by every arm (already true in v5).
- Labels of the held-out pseudo-target enter only this prevalence constraint; they never enter model fitting, filtering, acquisition or tuning.

### C5. Feature filter refit on L0 ∪ A_r (variance fix 2)

- Restores PLAN_v5 changelog item 4. At every round r ≥ 1 and for every arm, blocks (ii) pangenome and (iii) core-SNP are re-selected by **weighted** χ² on L0 ∪ A_r, using the learner's sample weights (source 1, target W from §C6). The protected block (i) is fixed.
- The pool-only distance kernel and σ for LICA and TypiClust-Phylo are fixed at round 0 (L0-fitted SNP selection, pool rows only, T′ excluded).

### C6. Per-sample weight cap (variance fix 3)

- Stated before any v5.1 result: **W = min(n_S / m0, w_cap), m0 = 100 (locked by the v5 pilot grid), w_cap = 10.0.**
- Rationale (stated now, not tuned): one acquired genome may carry at most the weight of 10 source genomes, i.e. two leaves' worth at `min_child_samples = 5`. At n_S = 1,500 and B = 50, target share stays ≈ 25%.
- The committee itself is unchanged: 5 stratified-bootstrap LightGBMs + 1 L2-logit, fixed `n_estimators = 200`, no early stopping.

### C7. Reproducibility fix

- `alloop.py` seeded the arm RNG with Python `hash(arm)`, which changes between processes. Replaced with `zlib.crc32(arm)`.

## 2. Unchanged (restated)

- Primary endpoint: nAUPRC-AULC over B ∈ {0, 10, 20, 30, 40, 50}, trapezoid / 50, unclipped.
- Confirmatory Holm family: 2 one-sided hypotheses (H1 LICA v5 vs random, H2 LICA v5 vs margin), α = 0.05.
- m0 = 100. γ = 0.50. ε0 = 0.05. Batch 10, 5 rounds. LightGBM defaults as PLAN_v5 §2.5.
- Arms in the pilot: B0 source-only, B1 random, B3 margin, B6 TypiClust-Phylo, LICA v5. Seeds 11, 23, 37, 53, 71.
- Gates: engineering (RSS ≤ 2.5 GiB); K2 random gain B50 − B0 ≥ +0.03 on ≥ 2 pseudo-target clades; K4 LICA − random mean AULC ≥ +0.005 or LICA wins on ≥ 2 clades, **and** mean LICA − TypiClust ≥ 0.
- U? is never treated as neutral. Lineage-associated features are not suppressed for being lineage-associated. Predictive association is not called causation. No clinical-validation claim.

## 3. Screen and pilot protocol for the new species

1. Candidate pairs: every K. pneumoniae and S. aureus drug in the Yu split tables with ≥ 2 eligible verified clades (§C3).
2. Screen: source-LOCO over the eligible verified clades (up to 4), seed 11, v5.1 split and learner. Gate = §C1.
3. Pilot pairs: pairs that pass §C1, at most **2 per species**, ranked by descending median augmented gap (PLAN_v5 §3 diversity rule). Ties broken by larger labelled n.
4. Pilot: the 3 largest eligible verified clades of each pilot pair held out one at a time (2 if only 2 are eligible; then "≥ 2 clades" rules mean both). L0 = all other verified clades. 5 arms × 5 seeds × B 0–50.
5. Report per arm AULC mean ± SD, per-seed LICA − random, K2/K4 per pair, and whether the pilot is qualified (§C2) or advisory.
6. If no pair passes §C1, no pilot is run and that is reported as the result.

## 4. Development vs confirmatory use (open item)

The K. pneumoniae and S. aureus clades used here are source-LOCO development data. PLAN_v5 uses clade units for confirmatory analysis too. Before Freeze 1, the confirmatory unit for each pair must be designated and the overlap with these development runs disclosed. That decision is for the user and Dr. Singh; it is not made here. Sealed outer labels stay closed.

## 5. Deviation log (appended after lock, never edited above this line)

Deviations discovered during execution are written to `v51/DEVIATIONS.md`, not into this file.
