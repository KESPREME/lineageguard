# LineageGuard-AL: PLAN v6.0 (DRAFT, NOT LOCKED)

**Status: DRAFT.** This file is not locked. There is no `PLAN_v6.0.lock`, and this file has not been committed as a locked plan. Locking needs Nipun's explicit approval. Any sha256 quoted for this file is only a draft fingerprint.

**What this plan closes.** PLAN_v5.1 is closed as a **null result: 0 of 11 screenable pairs passed** the locked seed-11 headroom screen (`pilot_v51/REPORT_v51.md`). That screen used the pre-specified name-regex proxy catalogue, with deviations D1–D4 (plus D5, no pilot run) logged in `v51/DEVIATIONS.md`. The v5.1 result stands as reported. It is not re-screened, re-labelled or re-qualified.

**Why this is a new version.** PLAN_v5.1 §0 says that no further design change is allowed before Freeze 1 "without a new, separately logged and user-approved version". v6.0 is that new version. It takes effect only after the user approves it and it is locked.

Prepared 1 Dec 2026 (IST) by Grok Bot (research assistant). No AI is an author. Nobody was contacted, and no sign-up was made. No sealed outer label and no custodian key was touched. No lgal code was changed. No screen, AUROC, gap or AL number has been computed on the AMRFinderPlus features. The only AMRFinderPlus outputs read for this draft were schema-level counts (Type, Scope, Subtype, Method, Class, Subclass, Element symbol), and they were never joined to phenotype labels.

Base document: `PLAN_v5.1.md` (sha256 `497dec2ca73d287cae868072d585460afdeca1d50dd4243df6aea6e3748cfa59`, locked 2026-11-26 02:31:47 IST, lgal commit `b8ec00b`), which in turn rests on `PLAN_v5.md`. **Every rule in PLAN_v5.1 and PLAN_v5 stays in force unless a section below replaces it.** §9 lists what is unchanged.

Evidence used: `NEON15_CROSSCHECK.md`; `/workspace/gemini_ask/gemini_response16_neon.md` (Neon, Medium); `/workspace/gemini_ask/gemini_response17_neon.md` (Neon, High); `pilot_v5/pilot_results.json` (E. coli pilot timings and per-seed AULC); `pilot_v51/screen_v51.json`; lgal source at commit `f2a07e2`; AMRFinderPlus DB `2026-10-29.1` files `fam.tsv` and `AMRProt-mutation.tsv`.

---

## 1. Scope

- Organism–drug pairs: the 11 pairs that were screenable under v5.1, as follows. K. pneumoniae (Kp): amikacin, cefepime, cefoxitin, gentamicin, imipenem, meropenem, piperacillin-tazobactam, tetracycline, tobramycin. S. aureus (Sa): ciprofloxacin, erythromycin.
- Not screenable, unchanged from v5.1 (fewer than 2 eligible verified clades): Kp nitrofurantoin, Sa cefoxitin, Sa clindamycin, Sa methicillin.
- Data: the Yu et al. Mendeley deposit `doi:10.17632/zs2mbjv7dn.3`, as fetched under v5.1, plus BV-BRC public assemblies (approved under t80u) annotated by AMRFinderPlus. No other outside data.
- E. coli stays exploratory/shakedown only (v5.1 C1).

## 2. Budget and primary endpoint (unchanged from v5.1)

- Fixed label budget B ∈ {0, 10, 20, 30, 40, 50}, batch 10, 5 rounds.
- Primary endpoint per (pair, held-out clade, seed, arm): nAUPRC-AULC = trapezoid area of nAUPRC over B ∈ [0, 50], divided by 50, unclipped (`lgal/metrics.py: aulc`). nAUPRC = (AUPRC − π)/(1 − π) on T′.
- A percent-of-pool budget, which Neon suggested in response 16 and then withdrew in response 17, is **not** used.

## 3. Features and catalogue from AMRFinderPlus (replaces v5.1 C2 fallback proxy and the protected block)

### 3.1 Source

- AMRFinderPlus **4.2.7**, database **2026-10-29.1** (`amrfinder_db/latest` → `2026-10-29.1`; the logs read "Software version: 4.2.7, Database version: 2026-10-29.1").
- Run as `amrfinder -n <assembly> --organism {Klebsiella_pneumoniae|Staphylococcus_aureus} --plus` (`v51/fetch_annotate.sh`). Outputs go to `pilot_v51/amrfinder/tsv/{kp|sa}_<genome_id>.tsv`.
- Real output has these columns: `Element symbol`, `Scope`, `Type`, `Subtype`, `Class`, `Subclass`, `Method`, and others.
- Genomes that have no AMRFinderPlus output when annotation finishes are excluded from every analysis before any screen number is computed. Their count is reported per pair. The v5.1 C2 qualification rule (real calls for 100% of analysed genomes) is then met by construction. **Open decision O7:** a maximum allowed exclusion fraction per pair.

### 3.2 Row filter (fixed)

Keep a row only if every condition holds:

1. `Type == "AMR"` (drops STRESS and VIRULENCE).
2. `Scope == "core"` (drops every `plus` row, including plus-scope AMR).
3. `Method != "PARTIAL_CONTIG_ENDX"`.
4. For acquired genes (`Subtype == "AMR"`): `Method ∉ {"INTERNAL_STOP", "PARTIALX"}`. Such rows count as **absent**.

Rows with `Subtype ∈ {"POINT", "POINT_DISRUPT"}` (Methods `POINTX` or `POINTN`) are kept, subject to rules 1–3.

### 3.3 Feature units (protected block (i), fixed, never filtered)

- **Acquired gene or exact point mutation** (`Subtype` AMR or POINT): one binary feature per exact `Element symbol` (for example `blaKPC-2`, `gyrA_S84L`, `parC_S80F`).
- **POINT_DISRUPT rule** (loss of function in porins and regulators): one binary feature per **gene**, `<gene>_DISRUPT`. Here `<gene>` is the text of `Element symbol` before the first `_`, and the feature is 1 if any POINT_DISRUPT row is reported in that gene. For example, `ompK35_E42RfsTer47` and `ompK35_G208VfsTer5` both set `ompK35_DISRUPT = 1`. The exact frameshift or stop symbols are not separate features.
- **Correction to the brief.** The brief expected the POINT_DISRUPT rule might be empty. In the partial snapshot read for this draft (14:20 IST, 1 Dec 2026: about 155 Kp and 1,617 Sa output files), `Subtype == POINT_DISRUPT` appears in 118 Kp core-AMR rows across 91 genomes (ompK35, ompK36, ramR, nfsB, oqxR, cirA, mgrB) and in 2 Sa rows (uhpT). POINT_DISRUPT is a `Subtype` value; its `Method` is `POINTX`. A count that filters `Method == POINT_DISRUPT` returns 0, which probably explains the earlier "0 rows". The rule is live, not empty. These are schema counts on a partial snapshot, not dataset sizes of record.
- Vocabulary: every feature unit seen in at least one annotated genome of the species. This uses no labels, so it may use all annotated genomes. There is no frequency filter.

### 3.4 Other feature blocks

- Block (ii), pangenome: the top 2,500 by weighted χ², refit on L0 ∪ A_r (v5.1 C5). **Change:** the v5.1 proxy-protected columns (`AMR_KEYWORDS` regex on gene name and annotation) are no longer protected. They return to the block (ii) candidate set and are selected by χ² like any other column.
- Block (iii), core SNP: unchanged (top 2,500 by weighted χ², refit on L0 ∪ A_r).
- No feature is suppressed for being lineage-associated (v5.1 §2).

## 4. Zero-shot catalogue prior (new; written from schema and catalogue only)

### 4.1 Matching rule

- For each kept row, split `Subclass` on `/` and trim whitespace. A row **matches** drug d if any resulting token is in d's token set T(d) (§4.3), by exact whole-token, case-sensitive comparison.
- Hyphenated combination tokens such as `CEFEPIME-TANIBORBACTAM` or `CEFTAZIDIME-AVIBACTAM` are not equal to `CEFEPIME` and do not match.
- The `Class` column is **never** used. For example, oqxAB has Class `NITROFURAN/PHENICOL/QUINOLONE/TETRACYCLINE` but Subclass `NITROFURANTOIN/PHENICOL/QUINOLONE/TIGECYCLINE`, so it does not match tetracycline.
- **Class-generic Subclass tokens are not mapped by default.** These are tokens equal to the class name: `BETA-LACTAM`, `AMINOGLYCOSIDE`, `MACROLIDE`, `LINCOSAMIDE`, `PHENICOL`, `EFFLUX`. In particular, generic `BETA-LACTAM` is never mapped to carbapenems or cephalosporins. The generic `AMINOGLYCOSIDE` token (rmtC, rmtF1, rmtG, i.e. 16S rRNA methyltransferases) is a flagged open decision (O3).
- c_d(x) = number of **distinct feature units** (§3.3) in genome x that match d.

### 4.2 Monotone map (fixed, not fitted)

**q_d(x) = 1 − 2^(−c_d(x))**, so c = 0, 1, 2, 3 gives q = 0, 0.5, 0.75, 0.875.

Justification, stated before any number:
- It is strictly increasing, bounded in [0, 1), and has no free parameter. Nothing is fitted on any label.
- One determinant gives 0.5, not near 1, because a single catalogued element is not always expressed or sufficient, and many elements here are regulators or low-level mechanisms. Each further independent determinant halves the remaining distance to 1.
- It is used only in rank-based or absolute-difference forms (§7.7). A different monotone map would change the PPLD scores but would not change the R+ tier.

### 4.3 Drug-to-Subclass table (fixed)

These tokens exist in DB 2026-10-29.1 (`fam.tsv` subclass field and `AMRProt-mutation.tsv` for Kp and Sa). The DB has **no `CEPHAMYCIN` and no `PIPERACILLIN`/inhibitor token**. AmpC enzymes (blaCMY, blaDHA, blaACT, blaFOX, blaMOX) and ESBLs (blaCTX-M) all carry `CEPHALOSPORIN`.

| Pair | Token set T(d) | Status | Notes (Subclass values seen in the partial snapshot; no phenotype join) |
|---|---|---|---|
| Kp amikacin | `AMIKACIN` | verified (schema) | Hits: `AMIKACIN/KANAMYCIN/TOBRAMYCIN` (aac(6')-Ib), `AMIKACIN/KANAMYCIN/QUINOLONE/TOBRAMYCIN` (aac(6')-Ib-cr5), `AMIKACIN/KANAMYCIN` (aph(3')-VI), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. Generic `AMINOGLYCOSIDE` (rmt*) excluded by default (O3). AMRFinderPlus labels armA as `GENTAMICIN` in this output, so armA does not count for amikacin. The schema is followed, not overridden. |
| Kp gentamicin | `GENTAMICIN` | verified (schema) | Hits: `GENTAMICIN` (aac(3)-II*, armA), `APRAMYCIN/GENTAMICIN/TOBRAMYCIN` (aac(3)-IVa), `GENTAMICIN/KANAMYCIN/TOBRAMYCIN` (ant(2'')-Ia), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. Generic `AMINOGLYCOSIDE` per O3. |
| Kp tobramycin | `TOBRAMYCIN` | verified (schema) | Hits: every Subclass containing `TOBRAMYCIN` above. Generic `AMINOGLYCOSIDE` per O3. |
| Kp cefepime | `CEPHALOSPORIN`, `CARBAPENEM` | **unverified mapping** | `CEPHALOSPORIN` does not separate ESBLs from AmpC or OXA-1, which (by the author's understanding, not checked against a source) hydrolyse cefepime poorly. `CARBAPENEM` includes carbapenemases and porin changes (ompK35/ompK36). `CEFIDEROCOL`-only (cirA) and generic `BETA-LACTAM` are excluded. |
| Kp cefoxitin | `CARBAPENEM`, `CEPHALOSPORIN` | **unverified mapping** | No `CEPHAMYCIN` token. AmpC (the main cefoxitin determinant, by the author's understanding, unverified) is mixed with ESBLs (not cefoxitin-active) under `CEPHALOSPORIN`, so this set is over-inclusive. The alternative `CARBAPENEM` only is under-inclusive (O4). |
| Kp imipenem | `CARBAPENEM` | verified (schema) | Includes porin ompK35/ompK36 POINT and POINT_DISRUPT rows, which AMRFinderPlus itself assigns `CARBAPENEM`. |
| Kp meropenem | `CARBAPENEM` | verified (schema) | As imipenem. |
| Kp piperacillin-tazobactam | `CARBAPENEM`, `CEPHALOSPORIN` | **unverified mapping** | No piperacillin or inhibitor token. blaOXA-1 is labelled `CEPHALOSPORIN` in this output. TEM-1/SHV-1 (generic `BETA-LACTAM`) are excluded by rule. ESBLs under `CEPHALOSPORIN` are, by the author's understanding (unverified), largely tazobactam-inhibited, so the set is over-inclusive (O4). |
| Kp tetracycline | `TETRACYCLINE` | verified (schema) | Hits: tet(A), tet(B), tet(D); ramR loss-of-function (`CHLORAMPHENICOL/FLUOROQUINOLONE/TEMOCILLIN/TETRACYCLINE/TIGECYCLINE`). Exact token only: `TIGECYCLINE`-only rows (ramR_A19V, rpsJ, oqxAB) are excluded. `DOXYCYCLINE` and `MINOCYCLINE` tokens exist in the DB but were not seen in Kp output, and are excluded. |
| Sa ciprofloxacin | `QUINOLONE`, `FLUOROQUINOLONE` | verified (schema) | Hits: QRDR POINT rows gyrA_S84L/A, parC_S80F/Y, parC_E84K/G, parE_P451S/D432N, etc. gyrB_R143I is `AMINOCOUMARIN` and is excluded. Efflux (norA) is not in core output, so absence is not evidence of susceptibility (§4.4). |
| Sa erythromycin | `ERYTHROMYCIN` | verified (schema) | Hits: erm(A), erm(B), erm(C), msr(A), mph(C). Excluded: lnu(*), vga(A), lsa(E) (`LINCOSAMIDE`, `LINCOSAMIDE/STREPTOGRAMIN`). Note: erm(C) has 12 `PARTIAL_CONTIG_ENDX` rows in the snapshot. Under §3.2 those genomes read erm(C)-absent unless a full copy is also reported (O8). |

The table must not be edited after any screen number on AMRFinderPlus features exists. If an unverified row is changed before lock, the change is logged in the lock record.

### 4.4 Three-state catalogue K(x) for LICA (v5.1 C2 main rule, operationalised)

- **R+** if c_d(x) ≥ 1.
- **N** if c_d(x) = 0 **and** d is in the N-eligible set. This is v5.1 C2's "the run screened the drug's known loci", set to the gene-acquisition-dominated drugs that v5.1 already named, intersected with the screenable pairs: **Kp amikacin, gentamicin, tobramycin, tetracycline; Sa erythromycin.**
- **U?** otherwise. That covers every Kp β-lactam and carbapenem, and Sa ciprofloxacin, where porin, expression or efflux changes are not fully covered by the core catalogue. U? is never treated as neutral. Whether Sa ciprofloxacin may use N (its QRDR loci are screened by `--organism`) is open decision O5.
- LICA's π_K (source P(R | tier), `alloop._catalogue_pi`) and its handling of U? are unchanged.

### 4.5 Reported, not gated

The catalogue-only AUROC of q_d on T′ is reported descriptively per cell after the evaluation. It is never used to choose pairs, tokens or arms.

## 5. Headroom screen (replaces v5.1 §3 items 2–3; gate thresholds unchanged)

### 5.1 Seeds

- Screen seeds: **101, 103, 107, 109, 113**.
- **Permanently retired: 11, 23, 37, 53, 71.** They are never used again in v6.0 for any screen, evaluation or tuning.
- Not used, to avoid confusion with `config.CONFIRMATORY_SEEDS`: 97, 131, 151, 173. Seed 113 is in that list but was never run there, so it is used here as a screen seed only.

### 5.2 Split inside the pool only (never T′)

For screen seed s, pair p and eligible verified held-out clade c (up to 4, as v5.1):

1. Outer split: v5.1 C4 `grouped_split` of clade c with seed s gives U′(s) and T′(s). **No T′(s) row is scored, predicted or used in any way in the screen.**
2. Inner split: the same v5.1 C4 constrained grouped split applied to U′(s) alone, with seed `zlib.crc32(b"v6-inner-%d" % s)` (fixed-hash). Single-linkage clusters are recomputed within U′(s), with test fraction 0.27–0.33 of |U′| and |π_inner-val − π_U′| ≤ 0.05. This gives U′_a (inner pool) and U′_b (inner validation). Only pool labels enter this prevalence check.
3. Zero-shot: the v5.1 learner fitted on L0, scored on U′_b, giving AUROC and nAUPRC.
4. Augmented oracle: the v5.1 learner fitted on L0 ∪ U′_a, with U′_a weighted as target (W = min(n_S/100, 10)) and weighted χ² refit, scored on U′_b.
5. Augmented gap = augmented nAUPRC − zero-shot nAUPRC, on U′_b.
6. The within-clade oracle (U′_a → U′_b) is reported, not gated (as v5.1).

### 5.3 Gate (thresholds unchanged)

- Per seed: the median over clades of zero-shot AUROC, zero-shot nAUPRC and augmented gap.
- Per pair: the median of each across the 5 screen seeds.
- **Pass** if the 5-seed median zero-shot AUROC is in **[0.58, 0.88]**, the 5-seed median zero-shot nAUPRC is in **[0.15, 0.85]**, and the 5-seed median augmented gap is **≥ 0.10**.
- **The 0.88 cap is not raised.**

### 5.4 Stop rule

- **If fewer than 3 pairs pass, v6.0 closes as a null. No AL evaluation is run, and that is the reported result.**
- If 3 or more pass, the evaluation pairs are the passing pairs ranked by 5-seed median augmented gap (ties go to larger labelled n), **up to 4 pairs** in total. This replaces v5.1's "at most 2 per species", which could not satisfy a 3-pair stop rule when most candidates are Kp. The cap of 4 is set by compute (§8.4; open decision O2).

### 5.5 Disclosure

Screen pools U′(s) overlap genomes that will later be in evaluation test sets T′(e), because each clade is reused. The screen never scores T′(s), but it does see labels of genomes that become evaluation test genomes. This is the v5.1 §4 development/confirmatory overlap. It is disclosed here and left for the user and Dr. Singh (O1).

## 6. Evaluation design (replaces the v5.1 5-seed pilot)

- Cells: (pair, held-out clade) for each evaluation pair, using the 3 largest eligible verified clades (2 if only 2 are eligible, e.g. Sa ciprofloxacin). L0 = all other verified clades (v5.1 §3 item 4).
- Split, learner, filter refit, w_cap, committee and LightGBM settings: v5.1, unchanged.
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

### 7.6 B1s specification (new)

- Strata: average-linkage hierarchical clustering of the **round-0 pool-only distance matrix D** (`distances.pool_distance` on the round-0 L0-fitted SNP selection; T′ excluded; the same D as LICA and TypiClust-Phylo), cut into **k = 10** clusters (`fcluster(..., t=10, criterion="maxclust")`). Strata are fixed for all rounds.
- Why this choice: the pool is a single held-out clade, so a clade-level stratum would be trivial. The v5.1 split clusters at the 5th-percentile cutoff are mostly tiny, and a batch of 10 spread over them is near-uniform random. k = 10 equals the batch size, so one round can touch every stratum. It uses no labels.
- Allocation per round: let n_g be the unlabelled count in stratum g. The quota for the batch of b = 10 is proportional to n_g, by the largest-remainder (Hamilton) method, with remainder ties broken by the arm RNG. Draw uniformly without replacement within each stratum. If a stratum runs out, its shortfall is reallocated by the same rule over the non-empty strata.
- RNG: `default_rng(seed*97 + zlib.crc32(b"B1s_stratrandom") % 1000)` (v5.1 C7 scheme).

### 7.7 PPLD (novelty candidate) and its overlap with LICA

**How LICA's existing catalogue term works (`lgal/alloop.py::_lica_select`):**
- The node weight is a = (1 − γ)·ũ + γ·d̃ + ε0, with γ = 0.5 and ε0 = 0.05.
- ũ is EPIG, rank-normalised (zero in round 0).
- For graded genomes (K ∈ {R+, N}), d̃ is the rank-normalised |p̄(x) − π_K|. π_K is the source-label rate P(R | tier). For U? genomes, d̃ = ũ.
- a feeds a facility-location objective Σ_j a_j max_{i∈S∪A} sim_ij over the pool, maximised by CELF. That objective already favours representative points in dense, uncovered regions of the pool.

**What PPLD would be:**
- Score: s(x) = |p̄_r(x) − q_d(x)| × f_{g(x)}.
- p̄_r is the 6-member committee mean at round r. q_d is the frozen §4.2 prior. f_g = n_g / Σ_h n_h is the unlabelled fraction of x's B1s stratum.
- Select the batch greedily by s: after each pick, n_g and f decrease by one, and ties are broken by the arm RNG. Round 0 uses the round-0 committee.

**Overlap verdict: substantial.**
- PPLD's core signal, disagreement between the model and a catalogue prior, is already LICA's d̃ term. LICA's facility location already does the job of the clade/stratum-frequency multiplier.
- PPLD differs in these ways:
  - The prior is a count-graded, label-free q instead of a source-calibrated 2-tier π_K.
  - It is defined for every genome, including c = 0 genomes, where LICA substitutes EPIG for U?. That is where PPLD would target uncatalogued resistance.
  - It has no EPIG.
  - It uses an explicit stratum-frequency weight instead of facility location.
- PPLD is best described as a **simplified variant or ablation of LICA's catalogue-disagreement term, not a new method in kind**. Literature novelty of this variant has not been checked and is **unverified**.
- It is pre-registered as a separately named **exploratory** arm. It is not part of the primary or secondary confirmatory tests, because adding it to the intersection-union family (§8.1) would change the primary hypothesis.

## 8. Statistics

### 8.1 Primary hypothesis (replaces v5.1's 2-hypothesis Holm family as primary)

- Baseline set 𝔅 = {B1, B1s, B3, B6}. B0 is excluded, because it is not an acquisition strategy. LICA vs B0 is reported descriptively.
- For each evaluation seed s and baseline b: D_{s,b} = the **equal-weight mean over all evaluation cells** of (AULC_LICA − AULC_b) on the shared split.
- H0_b: E[D_b] ≤ 0 against H1_b: E[D_b] > 0. Tested with a one-sided paired (seed-blocked) t-test across the S evaluation seeds, α = 0.05.
- **"Best baseline" without peeking: an intersection–union test (IUT).** The primary claim "LICA beats the best baseline" holds only if **all four** H0_b are rejected, each at α = 0.05. The IUT is level-α with no multiplicity adjustment. That makes it the same as testing against whichever baseline turns out strongest, without choosing that baseline from data or from the unqualified E. coli pilot.
- Minimum effect of interest: **+0.02 AULC**, used to size S (§8.3). The point estimate and one-sided 95% CI are reported for every b. Calling the effect "practically meaningful" further requires min_b mean(D_b) ≥ 0.02. That threshold is descriptive, not part of the test (O6).
- Sensitivity: a one-sided Wilcoxon signed-rank test on the same D_{s,b}.

### 8.2 Secondary analyses

1. **Per-pair tests.** For each evaluation pair, the same IUT with D computed over that pair's cells only. Holm–Bonferroni across evaluation pairs, α = 0.05.
2. v5.1's H1 (LICA vs random) and H2 (LICA vs margin) on the pooled D, Holm over the 2, reported for continuity.
3. **Label-efficiency endpoint.**
   - L = the smallest B ∈ {0, 10, …, 50} at which LICA's (or arm b's) nAUPRC on T′ reaches **90% of the full-pool nAUPRC**. Full-pool nAUPRC is the v5.1 augmented oracle trained on L0 ∪ all of U′(e), scored on T′(e), for the same cell and seed.
   - **Censored at 51** if the target is not reached by B = 50.
   - Cell-seeds whose full-pool nAUPRC ≤ 0 are excluded and counted.
   - Per seed, the mean over cells of (L_LICA − L_b). One-sided Wilcoxon signed-rank test (LICA needs fewer labels), Holm over the 4 baselines.
   - nAUPRC is used rather than raw AUPRC so that this endpoint uses the same metric as the primary endpoint. The brief said "AUPRC" (O6).
4. Descriptive: per-arm AULC mean ± SD; per-seed differences; K2/K4; Brier score and FSR at B = 50; PPLD vs LICA and vs 𝔅; catalogue-only AUROC of q_d.

### 8.3 Power and evaluation seed count (fixed now)

Measured input, descriptive only: the E. coli ciprofloxacin pilot (`pilot_v5`, 5 seeds, proxy catalogue, unqualified), paired AULC difference LICA − random:
- clade_2: −0.006, 0.445, 0.090, 0.034, −0.122. SD = **0.214**.
- clade_3: 0.051, 0.061, −0.035, −0.041, 0.071. SD = **0.055**.

The per-pair requirement n = (2.486·SD/0.02)² (normal approximation, one-sided α = 0.05, 80% power) gives **47 (SD 0.055) to 709 (SD 0.214) seeds per pair**. The earlier "707" rounded down; 708.04 rounds up to 709. Per-pair tests cannot be primary, so §8.1 pools.

For the pooled seed-level mean over k cells, assuming independence across cells (an **unverified assumption**), SD_D ≈ SD_cell/√k:

| k cells | SD_cell 0.055 | SD_cell 0.156 (RMS of the two) | SD_cell 0.214 |
|---|---|---|---|
| 8 (minimum: 3 pairs incl. Sa ciprofloxacin) | 6 | 48 | 89 |
| 9 (3 pairs × 3) | 6 | 42 | 79 |
| 12 (4 pairs × 3) | 4 | 32 | 60 |

**Fixed: S = 60 evaluation seeds.**
- At S = 60, 80% power at Δ = 0.02 holds for SD_D ≤ 0.0623, i.e. SD_cell ≤ 0.176 at k = 8, 0.187 at k = 9 and 0.216 at k = 12, under independence.
- Cells that share a clade across Kp drugs will often get the same split (the split depends on the clade's SNP rows and the seed, and differs only through the prevalence check). That creates positive correlation between cells and lowers the effective k. The power figures are therefore optimistic.
- The IUT's power is at most that of its weakest comparison.

**Evaluation seeds (60, explicit):** 2001, 2002, 2003, 2004, 2005, 2006, 2007, 2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026, 2027, 2028, 2029, 2030, 2031, 2032, 2033, 2034, 2035, 2036, 2037, 2038, 2039, 2040, 2041, 2042, 2043, 2044, 2045, 2046, 2047, 2048, 2049, 2050, 2051, 2052, 2053, 2054, 2055, 2056, 2057, 2058, 2059, 2060.

These are disjoint from the screen seeds {101, 103, 107, 109, 113}, the retired seeds {11, 23, 37, 53, 71} and `config.CONFIRMATORY_SEEDS`.

**No re-estimation.** The screen runs no AL arms, so it produces no LICA − baseline paired SD. Getting one would need AL runs on screen seeds, which is outcome peeking. S = 60 is final and is not changed by any later number.

### 8.4 Compute estimate (projection, not a measurement)

- Measured: the E. coli pilot `total_wall_s` = 1,726 s for 3 clades × 5 seeds × 5 arms **plus the m0 grid** (`pilot_v5/pilot_results.json`). That is ≈ 115 s per clade-seed. Because it includes the m0 grid, it is an over-estimate for those arms. It was 1 process with 5 LightGBM threads.
- It used the v5 L0-only filter. The v5.1 per-round weighted χ² refit adds cost that has not been measured.
- Per AL arm ≈ 115/4 ≈ 29 s per clade-seed, since B0 is round 0 only. v6.0 has 6 AL arms + B0, so ≈ **173 s per clade-seed** (n_S on Kp/Sa is similar in size to E. coli clade_2's 1,535; unverified for cost).
- Evaluation at S = 60:
  - 8 cells: ≈ 83,000 s ≈ **23 h**.
  - 9 cells: ≈ 93,400 s ≈ **26 h**.
  - 12 cells (cap): ≈ 124,600 s ≈ **34.6 h**.
- These are within the v5 40 h engineering limit, with 1 process × 5 threads.
- Screen: the v5.1 seed-11 screen took 552 s for all 15 pairs (`screen_v51.json`). With 5 seeds and the same 3 fits per clade, ≈ **46 min**.
- The evaluation starts only after `fetch_annotate.sh` finishes, because that job uses 3 × 2 threads on the 8-core box.

## 9. Unchanged from v5.1 (restated)

- Clades: only `clade_<k>` values are clades. `training`/`val` rows go to the audit table only. The clade verification rule (C3) is unchanged.
- Eligibility: ≥ 40 R, ≥ 40 S, n ≥ 215 (C3). This already covers Neon's "pool ≥ 100".
- Split: within-clade single-linkage at the 5th-percentile Hamming cutoff, whole clusters, n_test ∈ [0.27n, 0.33n], |π_test − π_clade| ≤ 0.05, 500 draws, fallback flagged (C4). One split per (cell, seed), shared by all arms.
- Filter: weighted χ² refit on L0 ∪ A_r every round; the pool distance kernel and σ are fixed at round 0 (C5).
- Weights: W = min(n_S/m0, w_cap), m0 = 100, **w_cap = 10.0** (C6).
- Committee: 5 stratified-bootstrap LightGBMs + 1 L2-logit, n_estimators 200, no early stopping. LightGBM defaults as PLAN_v5 §2.5.
- Fixed-hash seeding with `zlib.crc32`, never Python `hash()` (C7).
- LICA: γ = 0.50, ε0 = 0.05, EPIG on 5 LightGBM members (x* ≤ 300 from the unlabelled pool), facility location with CELF.
- U? is never neutral. Lineage-associated features are not suppressed. Predictive association is not called causation. No clinical-validation claim.
- Sealed outer labels stay closed until Freeze 1 and Dr. Singh's sign-off. The v5.1 §4 confirmatory-unit decision stays open.

## 10. Open decisions before lock (user, and Dr. Singh where noted)

- O1. Development/confirmatory status of these source-LOCO runs, and the screen–evaluation genome overlap (§5.5). User and Dr. Singh.
- O2. Evaluation pair cap of 4 (replacing v5.1's 2 per species), and S = 60 seeds (≈ 23–35 h).
- O3. Map the generic `AMINOGLYCOSIDE` token (rmt*) to Kp amikacin, gentamicin and tobramycin? Default: no.
- O4. The unverified rows: Kp cefepime, cefoxitin and pip-tazo. Keep `CARBAPENEM`+`CEPHALOSPORIN` (over-inclusive), use `CARBAPENEM` only (under-inclusive), or allow a short, pre-registered element-level list (for example AmpC families for cefoxitin) built from the catalogue only?
- O5. Sa ciprofloxacin: allow K = N on c = 0 (QRDR loci screened), or keep U? (default)?
- O6. Whether +0.02 is a hard success threshold rather than the powering effect, and nAUPRC vs raw AUPRC for the 90% label-efficiency target.
- O7. Maximum allowed per-pair fraction of genomes lacking AMRFinderPlus output.
- O8. `PARTIAL_CONTIG_ENDX` rows (e.g. 12 erm(C), 25 tet(K) in the Sa snapshot) are dropped, as the brief specifies. That reads split-contig genes as absent. Keep, or count such rows as present?
- O9. Include PPLD at all, given the substantial overlap with LICA's catalogue term (§7.7)?

## 11. Deviation log

After lock, deviations go to `v6/DEVIATIONS.md` and are never edited into this file.
