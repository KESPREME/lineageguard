## Verification of Round-1 Fixes (#1–#16)

All 6 round-1 blocking issues are resolved, and the accepted/modified/rejected dispositions are verified as follows:

| R1 # | Disposition | Panel Verification |
| --- | --- | --- |
| **#1** | Modified | **Verified (see Should-Fix #1 below for a remaining seed-formula mismatch).** Fixing the primary estimand to the conditional split-average $\Delta_b = E[D_b \mid \text{fixed clades, } L_0, \text{data}]$ makes $D_{1,b}, \dots, D_{60,b}$ genuinely i.i.d. given fixed data, validating the paired $t$-test for "on these clades" claims. Pre-registering Nadeau–Bengio (§8.1a; MDEs arithmetically verified) as secondary and adding the clade-consistency criterion (§8.1b) cleanly separates within-dataset performance from cross-clade generalization. |
| **#2** | Modified | **Verified.** The exact dual gate ($\bar{D}_b / \text{SE}_b > t_{0.95,59}$ and $\bar{D}_b \ge 0.02$ for all $b \in \mathcal{B}$) is strictly level $\le 0.05$ under the IUT, r1's 80%-at-0.02 claim is properly retracted, and $\text{MDE}_1 = \max(0.02, t^*\text{SE}) + 0.842\text{SE}$ improves on the round-1 approximation when $t^*\text{SE} > 0.02$. All §8.3 MDE table entries check out arithmetically. |
| **#3** | Accepted | **Verified.** §0 locks v6.0 source-LOCO permanently as a pre-registered internal development study before any screen, prohibiting retroactive upgrading (one stale word in §7.7 noted under Minor #4). |
| **#4** | Modified | **Verified.** §4.3 and §4.3.1 lock deterministic, zero-phenotype-join mappings from `fam.tsv` and `AMRProt.fa` (`F_AmpC` via `bla-C`, `F_OXA1/2/10`, `IR_TEM/SHV`, `G_rmt`), with `v6/catalogue_lists.tsv` hashed into the lock record. Dropping absent `blaBIL` is correct. |
| **#5** | Accepted | **Verified.** §3.2 replaces the blacklist with an exact AMRFinderPlus 4.2.7 `Method` whitelist, keeps `PARTIAL_CONTIG_ENDX/N` with a locked "no coverage floor" policy plus `% Coverage of reference` reporting, and §3.1 explicitly retains valid 0-data-row TSVs as all-zero vectors. |
| **#6** | Modified | **Verified.** Keeping O3 (`rmt*`/`npmA*` uncounted in $c_d$, `armA` left on its schema `GENTAMICIN` token) while adding the §4.4 class-generic + `G_rmt` `U?` guard prevents pan-aminoglycoside-resistant genomes from ever being labelled `K = N` (susceptible) in LICA or PPLD, while retaining those genes in protected block (i). Confirming 0 generic `MACROLIDE` rows and `LINEZOLID`-only Sa `23S` rows closes the erythromycin check. |
| **#7** | Accepted | **Verified.** §10 pre-lock checklist blocks lock until code, unit tests, *E. coli* timing, `catalogue_lists.tsv`, and final `lgal` commit SHA are frozen (see Should-Fix #3 for one missing pre-lock check). |
| **#8** | Modified | **Verified.** PPLD now substitutes model uncertainty $2\min(\bar{p}_r, 1 - \bar{p}_r)$ whenever $K(x) = \text{U?}$ (preserving the `U?` invariant), corrects the greedy $n_g$/$f_h$ update math, and logs high-confidence disagreement picks (one stale prose bullet noted under Minor #4). |
| **#9** | Accepted | **Verified (see Should-Fix #2 for $L_0$/denominator clarity).** §5.2 aligns screen clades exactly with §6 evaluation clades, re-checks C3 eligibility post-exclusion, adds the missingness audit, and locks 5%/pair and 10%/clade caps. |
| **#10** | Accepted | **Verified.** Censoring at `60`, reporting % censored per arm, and dropping a seed only if all cells are excluded are sound (one edge-case clarification noted under Minor #5). |
| **#11** | Modified | **Verified.** Canonical `genome_id` sorting before `D`/`linkage`, reporting cluster counts and $\exp(H)$, and asserting 420 distinct RNG seeds across the 7 arms × 60 seeds resolve the reproducibility and collapse-visibility concerns. |
| **#12** | Accepted | **Verified.** Primary equal-weight-per-pair aggregation (with equal-weight-per-cell sensitivity) and the §8.3 equicorrelated power table ($\rho_{\text{cell}} \in \{0, 0.3, 0.5\}$) plus $\text{MDE}_1$/$\text{MDE}_4$ bounds address the imbalance and correlation issues. |
| **#13** | Modified | **Verified.** Screen uses the full 6-member committee, existing `lgal/split.py` C4 fallback is documented, and outer/inner fallback counts are reported separately. |
| **#14** | Modified | **Verified.** Existing `alloop._catalogue_pi` rule (unweighted $L_0$ R-fraction; empty tier $\to 0.5$; tier counts logged) and absence of feature scaling for binary inputs in `lgal/committee.py` are explicitly documented. |
| **#15** | Accepted | **Verified.** Pre-lock *E. coli* 1-clade × 1-seed timing and mandatory completion of all 60 checkpointed seeds are locked (see Minor #7 on the lower bound of the pair cap). |
| **#16** | Accepted | **Verified.** All 49 `AMRProt-mutation.tsv` Kp/Sa gene prefixes confirmed underscore-free with a loud parser assertion (see Should-Fix #3 to dry-run this before lock). |

## Remaining Issues

### Blocking Issues

None.

### Should-Fix Issues

1. **[Reproducibility / ML] Contradictory split-seed formulas between §5.2 and §6 — Severity: should-fix**

   - **Flaw:** §5.2 item 1 passes raw unsalted `seed s` to the outer screen split and §5.2 item 2 specifies `zlib.crc32(b"v6-inner-%d" % s)` (unsalted by pair/clade), directly contradicting §5.2 item 8 (*"All split seeds are salted by pair (§6)"*) and §6 (`v6-split|{species}|{drug}|{clade}|{e}` and `v6-inner|{species}|{drug}|{clade}|{s}`). Furthermore, §6 names only evaluation seed `e` in the `v6-split` template, leaving the outer screen split formula ambiguous.
   - **Exact fix:** Update §5.2 item 1 to `zlib.crc32(f"v6-split|{species}|{drug}|{clade}|{s}".encode())`, update §5.2 item 2 to `zlib.crc32(f"v6-inner|{species}|{drug}|{clade}|{s}".encode())`, and change `evaluation seed e` in §6 to `seed s (for both screen and evaluation seeds)`.

2. **[Biostatistics / Data Hygiene] Pair missingness denominator and $L_0$ disposition of >10%-missing clades are undefined (§3.1) — Severity: should-fix**

   - **Flaw:** §3.1 caps exclusions at 5% of "the pair's labelled genomes" and 10% per clade ("A clade over its cap is ineligible"), leaving two pre-screen ambiguities: (a) whether the 5% pair denominator is all labelled genomes in verified `clade_<k>` clades for that pair (excluding `training`/`val` audit rows) or only the 2–3 evaluated clades, and (b) whether a verified clade exceeding the 10% cap is ineligible only as a *held-out* clade or is also excluded from $L_0$ when training models for the pair's other clades.
   - **Exact fix:** Add two sentences to §3.1: (a) the 5% pair missingness denominator is all labelled genomes in verified `clade_<k>` clades for that pair (excluding `training`/`val`), and (b) lock the $L_0$ rule for any clade exceeding the 10% cap (recommended: exclude it from held-out evaluation/screening only, retaining its validly annotated genomes in $L_0$—or exclude it from $L_0$ as well; either choice is valid once locked before screening). Also lock the final per-clade cap value (10% vs 5%) in §10 before signing `PLAN_v6.0.lock`.

3. **[Bacterial Genomics / Reproducibility] Pre-lock checklist lacks a schema-only dry-run parse on the completed AMRFinderPlus TSVs (§3.3, §4.3.1, §10) — Severity: should-fix**

   - **Flaw:** §3.3's parser fails loudly if any `POINT_DISRUPT` gene prefix is absent from the 49 `AMRProt-mutation.tsv` prefixes, and §4.3.1 silently assigns unmapped symbols to no family list. Because only a partial snapshot (155 Kp / 1,617 Sa TSVs) was checked, locking before validating the parser on the finished annotation TSVs risks a mid-screen runtime crash or an unnoticed `bla*`/`rmt*` unmapped symbol forcing a post-lock code deviation.
   - **Exact fix:** Add item 6 to the §10 pre-lock checklist: once `fetch_annotate.sh` completes and **before lock**, run a schema-only dry-run parse (zero phenotype join) over all completed Kp and Sa TSVs verifying (i) exact 23-column header compliance, (ii) zero `POINT_DISRUPT` prefix assertion failures, and (iii) inspection of any §4.3.1 unmapped core-AMR symbols to confirm none belong to `F_AmpC`, `F_OXA1/2/10`, `IR_TEM/SHV`, or `G_rmt`.

### Minor Issues

1. **[Pre-registration Consistency] Stale r1 prose in §7.7 — Severity: minor**

   - **Flaw:** §7.7's final sentence refers to *"the primary or secondary confirmatory tests"*, violating §0's wording rule (*"never 'confirmatory'"*). Bullet 2 under *"PPLD differs in these ways"* still states that PPLD targets uncatalogued resistance on `c = 0` genomes where LICA uses EPIG for `U?`, which contradicts r2's updated PPLD formula using model uncertainty on `U?`.
   - **Exact fix:** Replace *"confirmatory tests"* with *"development analyses"*, and revise bullet 2 to state that PPLD replaces EPIG with model uncertainty $2\min(\bar{p}_r, 1 - \bar{p}_r)$ on `U?` genomes.

2. **[Biostatistics] Precision on pair-level IUT $p$-value and all-excluded pair handling (§8.2) — Severity: minor**

   - **Flaw:** §8.2 item 1 applies Holm–Bonferroni across evaluation pairs without stating explicitly that each pair's single IUT $p$-value is $p_p = \max_{b \in \mathcal{B}} p_{p,b}$. §8.2 item 3 does not specify behavior if all cells of one pair (but not all pairs) are excluded on a seed due to `full-pool nAUPRC <= 0`.
   - **Exact fix:** State explicitly in §8.2.1 that Holm–Bonferroni is applied across the $P$ pair-level IUT $p$-values $p_p = \max_{b \in \mathcal{B}} p_{p,b}$, and in §8.2.3 that the per-seed mean averages over pairs with at least one non-excluded cell on that seed.

3. **[Biostatistics] Primary claim phrasing (§8.1) — Severity: minor**

   - **Flaw:** Quoting the primary claim as *"LICA beats the best baseline by at least +0.02 AULC"* can be misread as rejecting $H_0: \Delta_b \le 0.02$, even though §8.1 clarifies the +0.02 bar is a point-estimate gate.
   - **Exact fix:** Rephrase the quoted claim to *"LICA statistically beats every baseline on these clades with an observed point-estimate gain of at least +0.02 AULC."*

4. **[Engineering / Genomics] Lower bound of pair-cap fallback (§8.4) and header list reference (§3.1) — Severity: minor**

   - **Flaw:** §8.4 allows lowering the pair cap before lock if 12 cells exceed 40 h without noting it cannot go below 3 (which would conflict with §5.4's 3-pair stop rule). §3.1 references *"the 23-column header listed above"* although only 7 column names are listed.
   - **Exact fix:** State in §8.4 that the pair cap may be lowered only to 3 (and if 9 cells still exceed 40 h, adjust parallelism or raise the wall-clock limit before lock). In §3.1, reference the exact 23-column AMRFinderPlus 4.2.7 header constant checked in the parser unit test.

VERDICT: REVISE
