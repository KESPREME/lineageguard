## Blocking Issues

1. **[Biostatistics] Repeated-split pseudoreplication invalidates the $S = 60$ paired $t$-test and Wilcoxon test (§8.1, §8.3) — Severity: blocking**

  - **Flaw:** The 60 evaluation seeds are repeated 70/30 pool/test splits of the exact same 8–12 finite clades sharing the exact same source set $L_0$. Because splits share ~30% of test genomes, ~70% of pool genomes, and identical $L_0$, $D_{1,b}, \dots, D_{60,b}$ are strongly positively correlated rather than i.i.d. replicates. A standard paired $t$-test (or Wilcoxon signed-rank test) over $S = 60$ splits drives $\text{SE} = s_D / \sqrt{S} \to 0$ as $S$ increases, inflating Type I error far above 5% for any claim beyond Monte Carlo split averaging on these frozen clades (Nadeau & Bengio, 2003).

  - **Exact fix:** (a) Explicitly state whether the primary test targets only the **conditional split-average estimand** on these fixed clades ($H_0: E_{\text{split, RNG}}[D_b \mid \text{fixed clades}, L_0] \le 0$), or—to support within-clade generalization claims—replace (or co-report as co-primary) the naive $t$-test with a **Nadeau–Bengio variance-corrected paired $t$-test** incorporating the split overlap ratio $\rho_{\text{split}} = n_{\text{test}}/n_{\text{pool}} \approx 0.43$ (computed per clade and combined accounting for cross-drug clade sharing). (b) Add a pre-registered **clade-level consistency criterion** (e.g., $\bar{D}_{c,b} > 0$ in a majority of evaluation pairs and at least $\lceil 2k/3 \rceil$ cells) so one outlier clade cannot drive a pooled rejection. (c) Salt split seeds by `(pair, clade, seed)` rather than `(clade, seed)` so K. pneumoniae drugs on the same clade do not automatically reuse identical splits.

2. **[Biostatistics] Proposed O6 ("+0.02 is a hard bar") directly contradicts the §8.3 power calculation (§8.1, §8.3, O6) — Severity: blocking**

  - **Flaw:** §8.1 tests $H_{0b}: E[D_b] \le 0$ and treats $+0.02$ as descriptive, while §8.3 sizes $S = 60$ for 80% power at true $\Delta = +0.02$. Making $+0.02$ a hard pass bar breaks that calculation under either mathematical definition:

    - Under a **super-superiority null** ($H_{0b}: E[D_b] \le 0.02$), power at $\Delta = 0.02$ drops to **5% ($=\alpha$)**.

    - Under a **dual gate** (reject $H_{0b}: E[D_b] \le 0$ at $\alpha = 0.05$ **and** require $\min_b \bar{D}_b \ge 0.02$), at true $\Delta = 0.02$ the marginal probability $\Pr(\bar{D}_b \ge 0.02) \approx 50\%$ for one baseline and strictly **$< 50\%$** across all four IUT comparisons simultaneously.

  - **Exact fix:** Lock the exact mathematical definition in §8.1 (recommended: primary test $H_{0b}: E[D_b] \le 0$ across all four baselines plus hard practical-relevance gate $\min_b \bar{D}_b \ge 0.02$) and rewrite §8.3 to report the actual 80%-power minimum detectable effect under that rule (approximately $\Delta \approx 0.02 + 0.84 \cdot \text{SE}$ per comparison for the dual gate, or $\Delta \approx 0.02 + 2.49 \cdot \text{SE} \approx 0.04$ for a super-superiority null). Remove any claim of 80% power at $\Delta = 0.02$.

3. **[Biostatistics] Proposed O1 allows retroactive upgrading of development runs to confirmatory (§5.5, §9, O1) — Severity: blocking**

  - **Flaw:** Labelling runs "development until the supervisor agrees they are confirmatory" permits outcome-dependent status upgrading after execution. Furthermore, because the 5-seed headroom screen uses labels from $U'(s)$ across 5 splits—covering $1 - 0.3^5 = 99.8\%$ of every genome that later enters evaluation $T'(e)$—to apply a stop rule and select top pairs, these source-LOCO runs have structural screen–evaluation genome overlap and cannot be strictly confirmatory.

  - **Exact fix:** Fix the inferential status **before lock and before running the screen**: permanently designate v6.0 source-LOCO as a **pre-registered internal validation / development study**, reserving "confirmatory" exclusively for the sealed outer labels (Freeze 1). If the supervisor wishes to treat source-LOCO as confirmatory despite §5.5's disclosed overlap, record that signed decision before running the screen—never afterward.

4. **[Bacterial Genomics / Pre-registration] Proposed O4 gene list for Kp cefepime, cefoxitin, and piperacillin-tazobactam is missing from the draft (§4.3, O4) — Severity: blocking**

  - **Flaw:** Adopting O4 without writing the exact gene/family mappings into §4.3 leaves an unlocked investigator degree of freedom prior to screening. Keeping the draft's current `CARBAPENEM + CEPHALOSPORIN` fallback is biologically flawed: ESBLs (`blaCTX-M`) do not hydrolyze cefoxitin and are generally tazobactam-inhibited, whereas plasmid AmpCs (`blaCMY`, `blaDHA`) hydrolyze cefepime poorly on their own.

  - **Exact fix:** Before lock, derive and embed in §4.3 deterministic, machine-readable mappings directly from AMRFinderPlus DB `2026-10-29.1` `fam.tsv` (`node_id` / `parent_node_id` / `Element symbol` prefixes, zero phenotype join):

    - **Kp cefoxitin:** `Subclass` token `CARBAPENEM` (carbapenemases + `ompK35`/`ompK36` porins) $\cup$ acquired/plasmid AmpC families (`blaCMY`, `blaDHA`, `blaFOX`, `blaACT`, `blaMIR`, `blaMOX`, `blaACC`, `blaLAT`, `blaBIL`); exclude ESBLs.

    - **Kp cefepime:** `Subclass` token `CARBAPENEM` $\cup$ ESBL families (`blaCTX-M`, `blaPER`, `blaVEB`, `blaGES`, plus `blaSHV`/`blaTEM` alleles carrying `Subclass == CEPHALOSPORIN` in `fam.tsv`); exclude AmpC families and `blaOXA-1`.

    - **Kp piperacillin-tazobactam:** `Subclass` token `CARBAPENEM` $\cup$ AmpC families above $\cup$ `blaOXA-1`/`blaOXA-2`/`blaOXA-10` families $\cup$ `fam.tsv` inhibitor-resistant `blaTEM`/`blaSHV` alleles; exclude classic ESBLs (`blaCTX-M`).

5. **[Bacterial Genomics / Reproducibility] §3.2 contradicts proposed O8, uses an incomplete `Method` blacklist, and §3.1 risks deleting pan-susceptible 0-hit genomes (§3.1, §3.2, O8) — Severity: blocking**

  - **Flaw:** (a) §3.2 Rule 3 drops `PARTIAL_CONTIG_ENDX`, directly contradicting O8. (b) Rule 4 blacklists only `INTERNAL_STOP` and `PARTIALX`, silently passing nucleotide-mode partial hits (`PARTIALN`, `PARTIAL_CONTIG_ENDN`) and setting no `% Coverage of reference` floor for `PARTIAL_CONTIG_ENDX` (where very short contig-edge fragments can generate spurious hits). (c) §3.1 excludes genomes with "no AMRFinderPlus output" without distinguishing failed/missing runs from **valid 0-hit TSVs** (header row only, common in pan-susceptible S. aureus); accidentally dropping 0-hit TSVs would selectively purge susceptible genomes.

  - **Exact fix:** (a) Replace §3.2 Rules 3–4 with an explicit **`Method` whitelist**: for `Subtype == "AMR"`, keep `Method ∈ {"ALLELEX", "EXACTX", "BLASTX", "ALLELEN", "EXACTN", "BLASTN", "PARTIAL_CONTIG_ENDX", "PARTIAL_CONTIG_ENDN"}`, and lock either a `% Coverage of reference >= 50` (or `>= 40`) floor for `PARTIAL_CONTIG_END*` or explicitly lock "no coverage floor"; for `Subtype ∈ {"POINT", "POINT_DISRUPT"}`, keep `Method ∈ {"POINTX", "POINTN"}`. (b) Define valid annotation in §3.1 strictly as: assembly FASTA non-empty, `amrfinder` exit status 0, and output TSV present with valid header—explicitly **retaining** valid 0-data-row TSVs as all-zero feature vectors.

6. **[Bacterial Genomics] Proposed O3 (excluding `AMINOGLYCOSIDE` / `rmt*`) plus `armA` omission misclassifies pan-aminoglycoside-resistant K. pneumoniae as `K = N` (susceptible) (§4.3, §4.4, O3) — Severity: blocking**

  - **Flaw:** 16S rRNA methyltransferases (`rmtB`, `rmtC`, `rmtF1`, `rmtG`, `rmtH`, `npmA`, `armA`) confer high-level pan-aminoglycoside resistance (amikacin + gentamicin + tobramycin). Because NCBI AMRFinderPlus assigns `rmt*` to `Subclass = AMINOGLYCOSIDE` and `armA` to `GENTAMICIN`, excluding `AMINOGLYCOSIDE` while keeping Kp amikacin, gentamicin, and tobramycin in the `N`-eligible set (§4.4) assigns $c_d(x) = 0 \implies K(x) = \text{N}$ (expected susceptible) to the strongest aminoglycoside resistance genes in K. pneumoniae. A parallel risk exists for S. aureus erythromycin if core `23S` rRNA mutations or `erm(T)` carry generic `MACROLIDE` without `ERYTHROMYCIN`.

  - **Exact fix:** Audit `fam.tsv` and `AMR_DNA-Staphylococcus_aureus.tab` (schema-only, no phenotype join) before lock: (a) Map core `rmt*`/`npmA` (or `Subclass == AMINOGLYCOSIDE` if `fam.tsv` confirms all core Kp hits are pan-aminoglycoside determinants) and `armA` to all three Kp aminoglycosides (`amikacin`, `gentamicin`, `tobramycin`) using the same catalogue-only principle as O4. (b) Check all core Sa rows carrying `MACROLIDE` without `ERYTHROMYCIN` (e.g., `23S` rRNA A2058/A2059 mutations, `erm(T)`, `rplD`/`rplV`), and include `MACROLIDE` in $T(\text{Sa erythromycin})$ if all core hits confer erythromycin resistance.

## Should-Fix Issues

7. **[ML / Reproducibility] Plan cannot be locked without freezing the v6.0 `lgal` commit SHA (Preamble, §3–§8) — Severity: should-fix**

  - **Flaw:** The draft cites commit `f2a07e2` and states no code has changed, yet v6.0 adds major new components (AMRFinderPlus parser, `POINT_DISRUPT` collapse, §4.3 prior, inner pool split, B1s, PPLD, IUT). Locking prose before code permits silent implementation drift.

  - **Exact fix:** Implement all v6.0 code and automated unit tests (leakage checks, 0-hit TSV handling, `POINT_DISRUPT` collapsing, deterministic `linkage` sorting, scaler fit strictly on $L_0 \cup A_r$) **before lock**, run a 1-clade × 1-seed E. coli shakedown (no Kp/Sa access), and record the final git commit SHA in `PLAN_v6.0.lock`.

8. **[ML / Active Learning] PPLD violates "U? is never neutral", gets trapped by permanent disagreement, and contains a mathematical typo (§7.7, O9) — Severity: should-fix**

  - **Flaw:** (a) Setting $q_d(x) = 0$ when $c_d(x) = 0$ on `U?` drugs treats unlisted variants as hard susceptible ($P(R) = 0$), contradicting §4.4 and §9 ("U? is never treated as neutral"). (b) Because $q_d$ is frozen and PPLD has no uncertainty term, once the model learns an uncatalogued resistance mechanism ($\bar{p}_r \to 0.95$, $q=0$) or a silenced gene ($\bar{p}_r \to 0.05$, $q=0.5$), $\vert{}\bar{p}_r - q_d\vert{}$ stays permanently high and PPLD wastes later rounds re-querying high-confidence genomes. (c) §7.7 states "after each pick, $n_g$ and $f$ decrease by one", which is mathematically impossible since $f_g \in [0, 1]$.

  - **Exact fix:** Correct the update rule to "decrement $n_{g(x^)}$ by 1 and recompute $f_h = n_h / \sum_j n_j$ for all strata $h$." Either explicitly document PPLD's $q = 0$ on $c = 0$ as an intentional ablation contrast on `U?` drugs (not respecting the `U?` invariant), or replace $\vert{} \bar{p}_r - q_d \vert{}$ with model uncertainty $2\min(\bar{p}_r, 1 - \bar{p}_r)$ whenever $K(x) = \text{U?}$.

9. **[Biostatistics / Genomics] Screen-vs-evaluation clade mismatch and post-exclusion eligibility gaps (§1, §3.1, §5.2, §6, O7) — Severity: should-fix**

  - **Flaw:** (a) §5.2 screens on "up to 4" clades whereas §6 evaluates on the "3 largest" clades, so a pair can pass based on a 4th clade that is never evaluated. (b) §1 hardcodes the 11 v5.1 pairs while §3.1 removes unannotated genomes before screening; dropping up to 5% of genomes (O7) can push a borderline clade below `n ≥ 215` or `≥ 40 R / ≥ 40 S`, or hide >20% missingness concentrated inside a single clade while staying <5% pair-wide.

  - **Exact fix:** (a) Screen on the **exact same clades** that will be evaluated (the 3 largest eligible verified clades, or 2 if only 2 exist). (b) Enforce O7 at **both** pair ($\le 5\%$) and per-clade ($\le 5\%$ or $\le 10\%$) levels, specify the pre-lock failure action (re-annotate or drop pair prior to screening), re-verify clade eligibility after excluding unannotated genomes, and report excluded vs included resistance rates per clade as an informative-missingness audit.

10. **[Biostatistics] Label-efficiency endpoint censoring at `51` distorts the 10-label scale (§8.2) — Severity: should-fix**

  - **Flaw:** On the grid $B \in \{0, 10, 20, 30, 40, 50\}$, censoring non-reaching runs at `51` penalizes failure to reach 90% of full-pool nAUPRC by only 1 label relative to $B = 50$, vs 10 labels between $B = 40$ and $B = 50$. Handling when all cells in a seed have `full-pool nAUPRC <= 0` is also unspecified.

  - **Exact fix:** Set the right-censoring value to **`60`** (one grid step above 50, corresponding to restricted mean labels-to-target on $[0, 60]$), explicitly drop seeds only if all cells are excluded (reporting the count), and co-report the **% of censored cell-seeds per arm** alongside the Wilcoxon test.

11. **[ML / Active Learning] B1s `maxclust=10` collapse risk, row-order-dependent tie-breaking, and RNG seed-collision risk (§7.6) — Severity: should-fix**

  - **Flaw:** (a) On clonal bacterial Hamming distances, average-linkage hierarchical clustering cut at `maxclust=10` frequently produces one giant cluster (~90% of the pool) plus nine tiny outlier clusters—collapsing proportional allocation into near-uniform random (B1)—and exact distance ties can cause `fcluster(..., criterion="maxclust")` to return $\neq 10$ clusters. (b) `scipy.cluster.hierarchy.linkage` breaks exact distance ties by input row order. (c) Seeding with `seed * 97 + crc32(...) % 1000` over consecutive seeds `2001..2060` can collide across arms whenever two arms' `crc32 % 1000` offsets differ by a multiple of 97, and §7.6 does not state whether the RNG persists across rounds 1–5.

  - **Exact fix:** (a) Canonically sort pool genomes by `genome_id` before computing `D` and `linkage`. (b) Replace average-linkage `maxclust=10` with deterministic $k$-medoids (PAM, $k = 10$) on $D$, or keep average-linkage and pre-register reporting the effective number of strata ($\exp(H)$) to verify B1s did not collapse to B1. (c) Use `np.random.default_rng(np.random.SeedSequence([seed, zlib.crc32(arm_name.encode())]))`, persistent across rounds 1–5.

12. **[Biostatistics] Equal cell weighting and optimistic power under cross-drug clade correlation and IUT joint rejection (§8.1, §8.3) — Severity: should-fix**

  - **Flaw:** Equal weight per cell weights 3-clade Kp pairs 1.5× higher than 2-clade S. aureus ciprofloxacin; without a species cap (O2), all 4 passing pairs can be Kp, giving 100% Kp weight on the same 3 MDR clades. Furthermore, §8.3 computes single-comparison power assuming cell independence, ignoring both cross-drug clade correlation (which shrinks effective $k$ toward 3–4) and the joint-rejection penalty of a 4-way IUT when multiple baselines are competitive.

  - **Exact fix:** Use **equal weight per pair** (average clades within pair first, then average pairs) as primary—or pre-register it as a co-primary sensitivity analysis—and update §8.3 to report realistic power under positive cross-cell correlation ($\rho_{\text{cell}} = 0.3\text{–}0.5$) and 4-way IUT joint rejection.

## Minor Issues

13. **[ML / Evaluation] Ambiguous screen learner architecture and undefined C4 fallback behavior in inner splits (§5.2, §8.4, §9) — Severity: minor**

  - **Flaw:** §5.2 refers to "the v5.1 learner" while §8.4 mentions "3 fits per clade", leaving unclear whether the screen uses the full 6-member committee or a single LightGBM. In addition, inner splits of $U'(s)$ (as small as ~150 genomes) will hit C4 whole-cluster constraints more frequently, and the fallback rule is unspecified.

  - **Exact fix:** Confirm the screen uses the exact 6-member evaluation committee, specify the exact C4 fallback procedure (e.g., among 500 draws meeting the 0.27–0.33 size constraint, pick the minimum $|\Delta\pi|$; if none meet size, relax size bounds symmetrically by $\pm 0.02$ steps), and log fallback counts per cell.

14. **[ML / Active Learning] Unspecified LICA $\pi_K$ smoothing for empty/sparse tiers and L2-logit scaling scope (§3.3, §4.4, §6) — Severity: minor**

  - **Flaw:** If `R+` or `N` has 0 or very few genomes in $L_0$, unsmoothed $\pi_K = P(R \mid K)$ is undefined or unstable. Also, because the §3.3 vocabulary spans all annotated species genomes, the plan should confirm that L2-logit feature scaling is fit strictly on $L_0 \cup A_r$ (never $T'$).

  - **Exact fix:** Document the exact smoothing or fallback-to-`U?` rule in `alloop._catalogue_pi` (e.g., require $n_{L_0, K} \ge 5$, otherwise treat as `U?`, or apply Beta(1, 1) smoothing), and explicitly confirm in §6 that all scalers/preprocessors are fit strictly on $L_0 \cup A_r$.

15. **[Engineering] Unmeasured weighted $\chi^2$ refit cost risks breaching the 40 h runtime limit (§8.4) — Severity: minor**

  - **Flaw:** The 34.6 h estimate for 12 cells × 60 seeds excludes the unmeasured per-round weighted $\chi^2$ refit cost.

  - **Exact fix:** Time 1 clade × 1 seed on the E. coli shakedown with full v6.0 code before locking O2, and pre-specify per-seed checkpointing with an explicit rule to complete all $S = 60$ seeds (never stopping early at fewer seeds).

16. **[Bacterial Genomics] Unverified assumption that no `POINT_DISRUPT` gene name contains `_` (§3.3) — Severity: minor**

  - **Flaw:** Splitting `Element symbol` on the first `_` breaks if any gene name in `AMRProt-mutation.tsv` includes an underscore.

  - **Exact fix:** Assert before lock (via a schema check on `AMRProt-mutation.tsv` for Kp and Sa) that no `POINT_DISRUPT` gene symbol contains `_`, or extract the gene symbol directly from the mutation table's gene column.

## Panel Assessment of Proposed Resolutions O1–O9

- **O1 (development until supervisor agrees confirmatory):** **Revise (Blocking #3).** Never permit post-hoc upgrading to confirmatory. Permanently label v6.0 source-LOCO as pre-registered internal validation/development due to §5.5's 99.8% screen–evaluation genome overlap, reserving "confirmatory" for Freeze 1—or obtain Dr. Singh's signed status decision before running the screen.

- **O2 (4-pair cap, 60 seeds):** **Accept with caveats (#1, #12, #15).** Replacing the 2-per-species cap is necessary for the 3-pair stop rule, but note it allows 4 Kp / 0 Sa pairs (reinforcing pair-level weighting and cross-drug correlation adjustments). Benchmark the weighted $\chi^2$ refit on E. coli before locking 60 seeds, and recognize that $S = 60$ reduces split Monte Carlo noise rather than finite-clade sampling variance.

- **O3 (generic `AMINOGLYCOSIDE` / `rmt*` not counted):** **Reject (Blocking #6).** Excluding `rmt*` (and `armA`) while classifying Kp amikacin/gentamicin/tobramycin $c = 0$ genomes as `K = N` actively mislabels pan-aminoglycoside-resistant K. pneumoniae as susceptible. Include `rmt*`, `npmA`, and `armA` from `fam.tsv` for all three Kp aminoglycosides (and audit `MACROLIDE` for Sa erythromycin).

- **O4 (short catalogue-only gene list for cefepime, cefoxitin, pip-tazo):** **Approve principle; Blocking until written into §4.3 (#4).** Lock exact `fam.tsv`-derived lists before screening.

- **O5 (Sa ciprofloxacin $c = 0$ is `U?`, not `N`):** **Approve.** Biologically accurate because core AMRFinderPlus output omits `norA`/`norB`/`norC`/`mepA` efflux overexpression; consistent with "U? is never neutral."

- **O6 (+0.02 is a hard bar; 90% target uses nAUPRC):** **Split (Blocking #2, Should-fix #10).** Using **nAUPRC** for the 90% target is correct (prevents prevalence inflation from raw AUPRC), provided censoring changes from `51` to `60`. Making **+0.02 a hard bar** requires explicitly specifying dual-gate vs super-superiority null and updating §8.3's power numbers so they do not contradict the bar.

- **O7 (max 5% missing annotation per pair):** **Accept with strengthening (Blocking #5, Should-fix #9).** Add a per-clade missingness cap ($\le 5\text{–}10\%$), specify failure action, re-check clade eligibility after exclusions, audit R/S rates in excluded genomes, and explicitly retain valid 0-hit TSVs.

- **O8 (`PARTIAL_CONTIG_ENDX` counts as present):** **Approve biologically; Blocking until §3.2 is updated (#5).** Split-contig plasmid hits (`erm(C)`, `tet(K)`, `bla*`) are real in short-read assemblies. Replace §3.2 Rules 3–4 with an explicit `Method` whitelist and document the `% Coverage of reference` policy for `PARTIAL_CONTIG_END*`.

- **O9 (PPLD stays exploratory):** **Approve keeping exploratory (Should-fix #8).** Fix the greedy `$f$` update error and address/document the `U?` $q = 0$ contradiction before lock.

VERDICT: REVISE
