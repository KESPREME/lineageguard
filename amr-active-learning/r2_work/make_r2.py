import re
src=open('PLAN_v6.0_DRAFT.md',encoding='utf-8').read()
s=src
def rep(old,new,count=1):
    global s
    n=s.count(old)
    assert n==count, (n, old[:80])
    s=s.replace(old,new)
def block(start_head, end_head, new):
    """replace text from start_head (inclusive) to end_head (exclusive)"""
    global s
    i=s.index(start_head); j=s.index(end_head, i+len(start_head))
    s=s[:i]+new+s[j:]

# ---------- header ----------
rep("# LineageGuard-AL: PLAN v6.0 (DRAFT, NOT LOCKED)",
"# LineageGuard-AL: PLAN v6.0, revision r2 (DRAFT, NOT LOCKED)")
rep("**Status: DRAFT.** This file is not locked.",
"**Status: DRAFT r2.** Revision r2 (1 Dec 2026, IST) applies the round-1 review of Neon (High), `gemini_ask/gemini_response18_neon.md`. Each round-1 issue, its verdict (accept / modify / reject), the evidence and the change are listed in `PLAN_v6.0_r2_CROSSCHECK.md`. The r1 file `PLAN_v6.0_DRAFT.md` is left unchanged. This file is not locked.")

rep("**Why this is a new version.**", "**Why this is a new version.**",1)
# insert §0 after the 'Why this is a new version' paragraph
anchor = "v6.0 is that new version. It takes effect only after the user approves it and it is locked.\n"
rep(anchor, anchor + """
**§0. Inferential status (fixed before lock and before any screen; resolves O1).**
- Every v6.0 source-LOCO run (screen and evaluation) is a **pre-registered internal development study**. This status is fixed now. It is not upgraded to "confirmatory" after any run, whatever the result.
- Reason: the 5-seed screen sees labels of genomes that later sit in evaluation test sets T′(e) (§5.5). With a test fraction of about 0.30, a genome is in the screen pool in at least one of 5 splits with probability 1 − 0.3⁵ = 0.9976 if the splits were independent. The splits are cluster-constrained, so this figure is an approximation and the true overlap is unverified until the splits are drawn. It is reported per cell.
- "Confirmatory" is reserved for the sealed outer labels at Freeze 1, under Dr. Singh's sign-off. A confirmatory source-LOCO study would need a fresh pre-registration on data not used by this screen.
- Wording rule for every v6.0 report: "pre-registered development result", never "confirmatory", "validated" or "clinically validated". Predictive association is never called causation.
""")

# ---------- §3.1 ----------
rep("""- Genomes that have no AMRFinderPlus output when annotation finishes are excluded from every analysis before any screen number is computed. Their count is reported per pair. The v5.1 C2 qualification rule (real calls for 100% of analysed genomes) is then met by construction. **Open decision O7:** a maximum allowed exclusion fraction per pair.""",
"""- **Valid annotation (fixed).** A genome is validly annotated if and only if (a) its assembly FASTA is non-empty, (b) its `amrfinder` log shows exit status 0, and (c) its output TSV exists and its first line is the 23-column header listed above. A valid TSV with **zero data rows** is kept and gives an all-zero catalogue feature vector. It is never treated as missing. (Snapshot check, 1 Dec 2026: 2 of 811 Kp TSVs and 0 of 1,617 Sa TSVs are header-only. These are schema counts on a partial snapshot, not dataset sizes of record.)
- Genomes without a valid annotation when `fetch_annotate.sh` finishes are retried once with the same command and versions. Those still invalid are excluded from every analysis before any screen number is computed.
- **Missingness caps (resolves O7).** Per pair: at most **5%** of the pair's labelled genomes excluded. Per clade: at most **10%** of the clade's labelled genomes excluded. A clade over its cap is ineligible. A pair over its cap is not screened. Both are recorded before the screen.
- After exclusions, clade eligibility (≥ 40 R, ≥ 40 S, n ≥ 215; v5.1 C3) is re-checked on the included genomes only. §1's list of 11 pairs is the candidate list; a pair that drops below 2 eligible clades is not screened.
- **Missingness audit (descriptive only).** Per clade: number excluded, and the R and S counts among excluded vs included genomes. These are pool labels from the Yu et al. deposit, never sealed outer labels. The audit is reported; it is never used to choose pairs, clades, tokens or arms.
- The v5.1 C2 qualification rule (real calls for 100% of analysed genomes) is then met by construction.""")

# ---------- §3.2 ----------
rep("""3. `Method != "PARTIAL_CONTIG_ENDX"`.
4. For acquired genes (`Subtype == "AMR"`): `Method ∉ {"INTERNAL_STOP", "PARTIALX"}`. Such rows count as **absent**.

Rows with `Subtype ∈ {"POINT", "POINT_DISRUPT"}` (Methods `POINTX` or `POINTN`) are kept, subject to rules 1–3.""",
"""3. **Method whitelist (replaces the r1 blacklist).**
   - `Subtype == "AMR"`: keep only `Method ∈ {ALLELEX, EXACTX, BLASTX, ALLELEN, EXACTN, BLASTN, PARTIAL_CONTIG_ENDX, PARTIAL_CONTIG_ENDN}`.
   - `Subtype ∈ {"POINT", "POINT_DISRUPT"}`: keep only `Method ∈ {POINTX, POINTN}`.
   - Every other Method (for example `INTERNAL_STOP`, `PARTIALX`, `PARTIALN`, `HMM`) means the row is dropped, and that element counts as **absent**.
4. **Partial contig-end hits count as present (resolves O8).** `PARTIAL_CONTIG_ENDX/N` rows are kept with **no extra coverage floor** beyond AMRFinderPlus's own reporting thresholds. Locked as "no coverage floor". The `% Coverage of reference` of every kept `PARTIAL_CONTIG_END*` row is reported per species. (Snapshot check: 152 core-AMR `PARTIAL_CONTIG_ENDX` rows across Kp and Sa, all with coverage between 50% and 90%; no `PARTIAL_CONTIG_ENDN`, `PARTIALN` or `HMM` rows seen. Partial snapshot, not of record.)

Methods seen in the 1 Dec snapshot for core AMR rows: ALLELEX, BLASTX, EXACTX, INTERNAL_STOP, PARTIALX, PARTIAL_CONTIG_ENDX, POINTX, POINTN. The whitelist is fixed regardless of what the finished run contains.""")

# ---------- §3.3 POINT_DISRUPT gene parse ----------
rep("Here `<gene>` is the text of `Element symbol` before the first `_`,",
"Here `<gene>` is the text of `Element symbol` before the first `_` (checked: no Kp or Sa gene symbol in `AMRProt-mutation.tsv` contains `_`; the 49 distinct gene prefixes are plain names such as `ompK35`, `ramR`, `gyrA`; the multi-underscore symbol `ramR_Y59_M133del` still parses to `ramR`. The parser asserts that `<gene>` is in that gene list and fails loudly otherwise),")

# ---------- §4.1 generic tokens ----------
rep("The generic `AMINOGLYCOSIDE` token (rmtC, rmtF1, rmtG, i.e. 16S rRNA methyltransferases) is a flagged open decision (O3).",
"**Resolves O3:** the generic `AMINOGLYCOSIDE` token (in this DB: the fam.tsv `rmt` family rmtA–rmtI, the `npmA_gen` family npmA/npmB/npmC, and some aac alleles such as aac(6')-33) is **not counted** in c_d for any drug. armA keeps its own `GENTAMICIN` token, so it counts for gentamicin only, as the schema says. To stop these genomes being read as expected-susceptible, §4.4 adds a U? guard.")

# ---------- §4.3 table rows ----------
rep("These tokens exist in DB 2026-10-29.1 (`fam.tsv` subclass field and `AMRProt-mutation.tsv` for Kp and Sa). The DB has **no `CEPHAMYCIN` and no `PIPERACILLIN`/inhibitor token**. AmpC enzymes (blaCMY, blaDHA, blaACT, blaFOX, blaMOX) and ESBLs (blaCTX-M) all carry `CEPHALOSPORIN`.",
"These tokens exist in DB 2026-10-29.1 (`fam.tsv` subclass field, `AMRProt.fa` header field 8 = allele Subclass, and `AMRProt-mutation.tsv` for Kp and Sa). The DB has **no `CEPHAMYCIN` and no `PIPERACILLIN`/inhibitor token** (checked: the only inhibitor-combination token in `AMRProt.fa` is `CEFEPIME-TANIBORBACTAM`). AmpC enzymes and ESBLs both carry `CEPHALOSPORIN`, so the three β-lactam rows below use **catalogue family lists** (§4.3.1) in addition to tokens (resolves O4).")

rep("""| Kp cefepime | `CEPHALOSPORIN`, `CARBAPENEM` | **unverified mapping** | `CEPHALOSPORIN` does not separate ESBLs from AmpC or OXA-1, which (by the author's understanding, not checked against a source) hydrolyse cefepime poorly. `CARBAPENEM` includes carbapenemases and porin changes (ompK35/ompK36). `CEFIDEROCOL`-only (cirA) and generic `BETA-LACTAM` are excluded. |
| Kp cefoxitin | `CARBAPENEM`, `CEPHALOSPORIN` | **unverified mapping** | No `CEPHAMYCIN` token. AmpC (the main cefoxitin determinant, by the author's understanding, unverified) is mixed with ESBLs (not cefoxitin-active) under `CEPHALOSPORIN`, so this set is over-inclusive. The alternative `CARBAPENEM` only is under-inclusive (O4). |""",
"""| Kp cefepime | match = token `CARBAPENEM` ∪ (token `CEPHALOSPORIN` **and not** in F_AmpC ∪ F_OXA1) | **unverified mapping** (catalogue-only lookup; drug rationale from Neon round 1, not checked against a primary source) | Excludes AmpC families and the OXA-1 family. `CEFIDEROCOL`-only (cirA) and generic `BETA-LACTAM` are excluded. Allele-level Subclass decides SHV/TEM: e.g. blaSHV-12 (`CEFIDEROCOL/CEPHALOSPORIN`) matches; blaSHV-1, blaTEM-1 (`BETA-LACTAM`) do not. |
| Kp cefoxitin | match = token `CARBAPENEM` ∪ F_AmpC | **unverified mapping** (as above) | No `CEPHAMYCIN` token. Class A ESBLs (`CEPHALOSPORIN` without AmpC family) are not matched. Kp symbols in F_AmpC seen in the snapshot: blaCMY-2, blaCMY-4, blaCMY-6, blaDHA, blaFOX-5. |""")

rep("""| Kp piperacillin-tazobactam | `CARBAPENEM`, `CEPHALOSPORIN` | **unverified mapping** | No piperacillin or inhibitor token. blaOXA-1 is labelled `CEPHALOSPORIN` in this output. TEM-1/SHV-1 (generic `BETA-LACTAM`) are excluded by rule. ESBLs under `CEPHALOSPORIN` are, by the author's understanding (unverified), largely tazobactam-inhibited, so the set is over-inclusive (O4). |""",
"""| Kp piperacillin-tazobactam | match = token `CARBAPENEM` ∪ F_AmpC ∪ F_OXA1 ∪ F_OXA2 ∪ F_OXA10 ∪ IR_TEM/SHV | **unverified mapping** (as above) | No piperacillin or inhibitor token. blaCTX-M family is not matched unless another rule matches the same genome. TEM-1/SHV-1 are not matched. Snapshot Kp symbols in these lists: OXA-1/2/10 family 1 symbol each; IR_TEM/SHV: blaSHV-52 only. |""")

rep("Note: erm(C) has 12 `PARTIAL_CONTIG_ENDX` rows in the snapshot. Under §3.2 those genomes read erm(C)-absent unless a full copy is also reported (O8). |",
"`PARTIAL_CONTIG_ENDX` erm(C) rows count as present (§3.2 rule 4, O8). Generic `MACROLIDE` rows trigger the §4.4 U? guard; none seen in the Sa snapshot (the DB's generic-`MACROLIDE` families are erm(F), erm(U), erm(Z), mef(J) and others; the Sa 23S rows in `AMR_DNA-Staphylococcus_aureus.tsv` are `LINEZOLID`, not macrolide). |")

rep("""| Kp amikacin | `AMIKACIN` | verified (schema) | Hits: `AMIKACIN/KANAMYCIN/TOBRAMYCIN` (aac(6')-Ib), `AMIKACIN/KANAMYCIN/QUINOLONE/TOBRAMYCIN` (aac(6')-Ib-cr5), `AMIKACIN/KANAMYCIN` (aph(3')-VI), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. Generic `AMINOGLYCOSIDE` (rmt*) excluded by default (O3).""",
"""| Kp amikacin | `AMIKACIN` | verified (schema) | Hits: `AMIKACIN/KANAMYCIN/TOBRAMYCIN` (aac(6')-Ib), `AMIKACIN/KANAMYCIN/QUINOLONE/TOBRAMYCIN` (aac(6')-Ib-cr5), `AMIKACIN/KANAMYCIN` (aph(3')-VI), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. Generic `AMINOGLYCOSIDE` (rmt*) not counted (O3); §4.4 guard applies.""")

rep("The table must not be edited after any screen number on AMRFinderPlus features exists. If an unverified row is changed before lock, the change is logged in the lock record.",
"""#### 4.3.1 Catalogue family lists (fixed; zero phenotype join)

Family of a kept row, resolved in this order: (1) `Element symbol` equals an allele (field 4) in `AMRProt.fa` → that header's family node (field 5); (2) `Element symbol` is a `fam.tsv` `node_id`; (3) the text before the first `_` is a `fam.tsv` `node_id` (e.g. `blaSHV_C-112A` → `blaSHV`); otherwise the row is unmapped, logged, and belongs to no list. A row is in list F if F's root node is the row's family node or any `fam.tsv` ancestor of it (walk `parent_node_id`).

| List | Definition (DB 2026-10-29.1) |
|---|---|
| F_AmpC | `fam.tsv` subtree rooted at `bla-C` (class C β-lactamases; 60 descendant nodes, incl. blaCMY, blaDHA, blaFOX, blaACT, blaMIR, blaMOX, blaACC, blaLAT, blaCMY-FOX, CMY2-MIR-ACT-EC, blaPDC, blaCMH). `blaBIL`, which Neon listed, is not a node in this DB. |
| F_OXA1, F_OXA2, F_OXA10 | subtrees rooted at `blaOXA-1_fam`, `blaOXA-2_fam`, `blaOXA-10_fam` |
| IR_TEM/SHV | alleles in `AMRProt.fa` whose family chain contains `blaTEM` or `blaSHV` and whose product name (field 10) contains `inhibitor-resistant` (60 alleles in this DB) |
| G_rmt | subtrees rooted at `rmt` (rmtA–rmtI and armA) and `npmA_gen` (npmA, npmB, npmC); used only by the §4.4 guard |

The exact node and allele lists are written to `v6/catalogue_lists.tsv` by a script that reads only `fam.tsv` and `AMRProt.fa`. That file and its sha256 go in the lock record.

The table and the lists must not be edited after any screen number on AMRFinderPlus features exists. If an unverified row is changed before lock, the change is logged in the lock record.""")

# ---------- §4.4 ----------
rep("""- **U?** otherwise. That covers every Kp β-lactam and carbapenem, and Sa ciprofloxacin, where porin, expression or efflux changes are not fully covered by the core catalogue. U? is never treated as neutral. Whether Sa ciprofloxacin may use N (its QRDR loci are screened by `--organism`) is open decision O5.
- LICA's π_K (source P(R | tier), `alloop._catalogue_pi`) and its handling of U? are unchanged.""",
"""- **Class-generic guard (new in r2).** For an N-eligible drug, a genome with c_d(x) = 0 is **U?, not N**, if it has any kept row (i) whose Subclass tokens include the drug's class-generic token (`AMINOGLYCOSIDE` for the three Kp aminoglycosides, `MACROLIDE` for Sa erythromycin), or (ii) for Kp amikacin and tobramycin, in list G_rmt (this catches armA, whose token is `GENTAMICIN`). For Kp gentamicin, armA already gives c ≥ 1. The guard uses catalogue fields only and never changes c_d or q_d.
- **U?** otherwise. That covers every Kp β-lactam and carbapenem, and Sa ciprofloxacin, where porin, expression or efflux changes are not fully covered by the core catalogue. U? is never treated as neutral.
- **Sa ciprofloxacin (resolves O5):** c = 0 is **U?** (unknown), never N.
- LICA's π_K (source P(R | tier), `alloop._catalogue_pi`) and its handling of U? are unchanged. The existing rule, now written down: π_K = the unweighted R fraction among L0 genomes in tier K; an empty tier gets π_K = 0.5; no other smoothing. The L0 count per tier is logged per cell.""")

# ---------- §5.2 ----------
rep("For screen seed s, pair p and eligible verified held-out clade c (up to 4, as v5.1):",
"For screen seed s, pair p and held-out clade c, where c ranges over **exactly the clades that §6 would evaluate** (the 3 largest eligible verified clades, or 2 if only 2 are eligible). This replaces v5.1's \"up to 4\", so a pair cannot pass on a clade that is never evaluated:")
rep("3. Zero-shot: the v5.1 learner fitted on L0, scored on U′_b, giving AUROC and nAUPRC.",
"3. Zero-shot: the v5.1 learner, i.e. the full evaluation committee `lgal.committee.Committee` (5 stratified-bootstrap LightGBMs + 1 L2-logit, as `lgal/screen.py`), fitted on L0, scored on U′_b, giving AUROC and nAUPRC.")
rep("6. The within-clade oracle (U′_a → U′_b) is reported, not gated (as v5.1).",
"""6. The within-clade oracle (U′_a → U′_b) is reported, not gated (as v5.1).
7. C4 fallback (unchanged, as `lgal/split.py`): if none of the 500 draws meets both constraints, the draw minimising |n_test/n − 0.30|/0.03 + |Δπ|/0.05 is used and flagged. Fallback counts are reported per (pair, clade, seed), for outer and inner splits separately.
8. All split seeds are salted by pair (§6).""")

# ---------- §5.5 ----------
rep("This is the v5.1 §4 development/confirmatory overlap. It is disclosed here and left for the user and Dr. Singh (O1).",
"This is the v5.1 §4 development/confirmatory overlap. It is resolved by §0: all v6.0 source-LOCO runs are development runs, fixed in advance.")

# ---------- §6 ----------
rep("- Split, learner, filter refit, w_cap, committee and LightGBM settings: v5.1, unchanged.",
"""- Split, learner, filter refit, w_cap, committee and LightGBM settings: v5.1, unchanged, except the split seed.
- **Split seed salted by cell (new in r2).** The `grouped_split` seed for (pair, clade, evaluation seed e) is `zlib.crc32(f"v6-split|{species}|{drug}|{clade}|{e}".encode())`, and for the inner screen split `zlib.crc32(f"v6-inner|{species}|{drug}|{clade}|{s}".encode())`. Kp drugs on the same clade no longer reuse the same draws. All arms in a cell still share one split per seed.
- Preprocessing: catalogue, pangenome and SNP features are binary and are not scaled. `lgal/committee.py` has no scaler; the L2-logit and LightGBMs are fitted on L0 ∪ A_r only. Any preprocessor added later must be fitted on L0 ∪ A_r only, never on U′ \\ A_r or T′.""")

# ---------- §7.6 B1s ----------
rep("- Strata: average-linkage hierarchical clustering of the **round-0 pool-only distance matrix D**",
"- Pool genomes are sorted by `genome_id` before D and the linkage are computed, so ties do not depend on row order.\n- Strata: average-linkage hierarchical clustering of the **round-0 pool-only distance matrix D**")
rep("cut into **k = 10** clusters (`fcluster(..., t=10, criterion=\"maxclust\")`). Strata are fixed for all rounds.",
"cut into **k = 10** clusters (`fcluster(..., t=10, criterion=\"maxclust\")`). If ties make `fcluster` return fewer than 10 clusters, the returned clusters are used as they are. Strata are fixed for all rounds. Reported per cell-seed: the number of strata and the effective number exp(H) of the stratum-size distribution, so a collapse of B1s towards B1 is visible.")
rep("- RNG: `default_rng(seed*97 + zlib.crc32(b\"B1s_stratrandom\") % 1000)` (v5.1 C7 scheme).",
"- RNG: `default_rng(seed*97 + zlib.crc32(b\"B1s_stratrandom\") % 1000)` (v5.1 C7 scheme), created once per (cell, seed, arm) and persistent across rounds 1–5 (as `alloop.py` line 58). Checked: for the 7 arm names (`B0_source`, `B1_random`, `B3_margin`, `B6_typiclust`, `LICA_v5`, `B1s_stratrandom`, `PPLD`) and seeds 2001–2060, the 420 seed values are all distinct. The code asserts this at start-up.")

# ---------- §7.7 PPLD ----------
rep("- Score: s(x) = |p̄_r(x) − q_d(x)| × f_{g(x)}.",
"- Score: s(x) = δ(x) × f_{g(x)}, with δ(x) = |p̄_r(x) − q_d(x)| if K(x) ∈ {R+, N}, and δ(x) = 2·min(p̄_r(x), 1 − p̄_r(x)) (model uncertainty) if K(x) = U?. So PPLD never reads c = 0 on a U? drug as q = 0 (expected susceptible); U? is never neutral.")
rep("- Select the batch greedily by s: after each pick, n_g and f decrease by one, and ties are broken by the arm RNG. Round 0 uses the round-0 committee.",
"""- Select the batch greedily by s: after each pick x*, decrement n_{g(x*)} by 1 and recompute f_h = n_h / Σ_j n_j for every stratum h; ties are broken by the arm RNG. Round 0 uses the round-0 committee.
- Known limitation, not fixed: q_d is frozen, so on R+ or N genomes where the model confidently disagrees with the prior, δ stays high across rounds. This is reported (fraction of PPLD picks with p̄_r ∉ [0.1, 0.9]); PPLD is exploratory only (O9).""")
rep("- PPLD is best described as", "- PPLD is best described as",1)

# ---------- §8.1–8.3 ----------
new8 = r"""### 8.1 Primary hypothesis (replaces v5.1's 2-hypothesis Holm family as primary)

- Baseline set 𝔅 = {B1, B1s, B3, B6}. B0 is excluded, because it is not an acquisition strategy. LICA vs B0 is reported descriptively.
- **Weighting (changed in r2): equal weight per pair.** For each evaluation seed s and baseline b: D_{s,b} = mean over evaluation pairs of [mean over that pair's cells of (AULC_LICA − AULC_b)] on the shared split. Equal weight per cell is a pre-registered sensitivity analysis.
- **Estimand (stated in r2).** The primary estimand is the **conditional split-average** Δ_b = E[D_b | the fixed clades, L0 and data], where the expectation is over the split, bootstrap and arm randomness indexed by the seed. Given the fixed data, D_{1,b}, …, D_{60,b} are independent and identically distributed, so the paired t-test across seeds is valid for this estimand. It does **not** support a claim about new clades, new genomes or other datasets. Reports must say "on these clades".
- **Primary success rule (exact; resolves O6).** Let D̄_b and SE_b = s_{D,b}/√60 be the mean and standard error of D_{s,b} over the 60 seeds, and t* = t_{0.95, 59} = 1.671. The primary claim "LICA beats the best baseline by at least +0.02 AULC" holds if and only if, **for every b ∈ 𝔅**:
  1. H0_b: Δ_b ≤ 0 is rejected by the one-sided paired t-test at α = 0.05, i.e. D̄_b / SE_b > t*; **and**
  2. D̄_b ≥ +0.02 (hard bar on the point estimate).
  Equivalently, min_b [D̄_b − max(0.02, t*·SE_b)] ≥ 0. This is an intersection–union test (IUT): level α without multiplicity adjustment, and the same as testing against whichever baseline is strongest without choosing it from data. The +0.02 bar is a point-estimate gate, not a shifted null (H0: Δ ≤ 0.02 is **not** tested). Outcome categories: "met" (all 8 conditions), "significant but below bar" (all four tests reject, some D̄_b < 0.02), "not met".
- Reported for every b: D̄_b, one-sided 95% CI lower bound, and both gate results.
- Sensitivity: one-sided Wilcoxon signed-rank test on the same D_{s,b}; and equal weight per cell.

### 8.1a Generalisation-corrected test (pre-registered secondary)

- Because the 60 seeds re-split the same finite clades, a claim beyond these clades needs a variance correction. Reported for every b: the **Nadeau–Bengio corrected resampled t-test** (Nadeau & Bengio, 2003, *Machine Learning* 52:239–281), variance factor (1/S + n_test/n_train) with n_test/n_train taken as the mean ratio |T′|/|U′| over cells (≈ 0.30/0.70 = 0.43 by design). Treating U′ as the "training" part is a heuristic adaptation, because the learner also trains on L0 and only up to 50 pool labels; this is stated in every report.
- It does not change the primary decision. Its power is low (§8.3): an honest failure here means "no evidence beyond these clades".

### 8.1b Clade consistency (pre-registered, reported with the primary)

- For each b, the number of cells with mean over seeds of (AULC_LICA − AULC_b) > 0, and the number of pairs with D̄_{pair,b} > 0.
- "Consistent" means positive in at least ⌈2k/3⌉ of the k cells and in a majority of pairs, for every b. The primary result is always reported together with this criterion. If it fails, the report says the pooled result may be driven by a minority of clades.

### 8.2 Secondary analyses

1. **Per-pair tests.** For each evaluation pair, the same IUT (test part only) with D computed over that pair's cells only. Holm–Bonferroni across evaluation pairs, α = 0.05. The +0.02 bar is reported descriptively per pair.
2. v5.1's H1 (LICA vs random) and H2 (LICA vs margin) on the pooled D, Holm over the 2, reported for continuity.
3. **Label-efficiency endpoint.**
   - L = the smallest B ∈ {0, 10, …, 50} at which LICA's (or arm b's) nAUPRC on T′ reaches **90% of the full-pool nAUPRC** (nAUPRC, not raw AUPRC; resolves O6). Full-pool nAUPRC is the v5.1 augmented oracle trained on L0 ∪ all of U′(e), scored on T′(e), for the same cell and seed.
   - **Censored at 60** (one grid step above 50) if the target is not reached by B = 50. The per-seed mean difference is then a restricted mean on [0, 60].
   - Cell-seeds whose full-pool nAUPRC ≤ 0 are excluded and counted. A seed is dropped only if all its cells are excluded; the count is reported.
   - Per seed, the mean over pairs (then cells) of (L_LICA − L_b). One-sided Wilcoxon signed-rank test (LICA needs fewer labels), Holm over the 4 baselines. The percentage of censored cell-seeds per arm is reported beside the test.
4. Descriptive: per-arm AULC mean ± SD; per-seed differences; K2/K4; Brier score and FSR at B = 50; PPLD vs LICA and vs 𝔅; catalogue-only AUROC of q_d; split fallback counts; B1s strata counts and exp(H); screen–evaluation genome overlap per cell (§0).

### 8.3 Power, minimum detectable effect and evaluation seed count (fixed now)

Measured input, descriptive only: the E. coli ciprofloxacin pilot (`pilot_v5`, 5 seeds, proxy catalogue, unqualified), paired AULC difference LICA − random:
- clade_2: −0.006, 0.445, 0.090, 0.034, −0.122. SD = **0.214**.
- clade_3: 0.051, 0.061, −0.035, −0.041, 0.071. SD = **0.055**.

These are two 5-seed SDs from another species and a different feature set, so every number below is a planning projection, not a property of v6.0.

**What r2 corrects.** r1 claimed 80% power at Δ = +0.02. That holds only for the test without the bar. With the hard bar of §8.1, at a true Δ_b = 0.02 the chance that D̄_b ≥ 0.02 is about 50% for one baseline, and lower for all four together. **v6.0 does not have 80% power at Δ = 0.02**, and no report may say it does.

**Minimum detectable effect (MDE), S = 60, t* = 1.671, z_0.80 = 0.842.** Both gates depend on the same D̄_b, so the 80%-power MDE for one baseline is MDE₁ = max(0.02, t*·SE) + 0.842·SE, with SE = SD_D/√60. For all four baselines, if the four comparisons were independent, each needs power 0.8^{1/4} = 0.946 (z = 1.605); they share the LICA arm and are positively correlated, so the truth lies between MDE₁ and MDE₄.

| SD_D | SE | MDE, test only | MDE₁ (dual gate) | MDE₄ (dual gate, 4 indep.) | NB-corrected test only (§8.1a) |
|---|---|---|---|---|---|
| 0.020 | 0.0026 | 0.007 | 0.022 | 0.024 | 0.034 |
| 0.040 | 0.0052 | 0.013 | 0.024 | 0.028 | 0.067 |
| 0.0623 | 0.0080 | 0.020 | 0.027 | 0.033 | 0.105 |
| 0.080 | 0.0103 | 0.026 | 0.029 | 0.037 | 0.134 |
| 0.100 | 0.0129 | 0.032 | 0.032 | 0.042 | 0.168 |

(Normal approximation for the power quantile; t* for the critical value. Computed by `r2_work/calc.py`.)

**From cell SD to SD_D.** Cells share clades and L0, so assume equicorrelation ρ_cell between cell differences: SD_D ≈ SD_cell·√((1 + (k−1)ρ_cell)/k). ρ_cell is **unknown** (unverified); 0, 0.3 and 0.5 are shown. Equal weight per pair is approximated by equal weight per cell here (unverified for unequal cell counts).

| SD_cell | k | ρ_cell = 0 | 0.3 | 0.5 |
|---|---|---|---|---|
| 0.055 | 8 / 12 | MDE₁ 0.022 / 0.022 | 0.024 / 0.024 | 0.025 / 0.024 |
| 0.156 | 8 / 12 | 0.026 / 0.025 | 0.032 / 0.030 | 0.038 / 0.037 |
| 0.214 | 8 / 12 | 0.028 / 0.027 | 0.043 / 0.042 | 0.052 / 0.051 |

Plain reading: with 60 seeds, the plan can reliably detect a true gain of about +0.022 to +0.05 AULC over each baseline on these clades, depending on noise and cell correlation. A true gain of exactly +0.02 passes the bar only about half the time or less. The generalisation-corrected test (§8.1a) needs a true gain of roughly +0.03 to +0.2 or more and will usually not reach significance.

**Fixed: S = 60 evaluation seeds (resolves O2: 4-pair cap, 60 seeds).** More seeds reduce split noise but do not reduce the finite-clade variance in §8.1a; the cap is set by compute (§8.4).

**Evaluation seeds (60, explicit):** 2001, 2002, 2003, 2004, 2005, 2006, 2007, 2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026, 2027, 2028, 2029, 2030, 2031, 2032, 2033, 2034, 2035, 2036, 2037, 2038, 2039, 2040, 2041, 2042, 2043, 2044, 2045, 2046, 2047, 2048, 2049, 2050, 2051, 2052, 2053, 2054, 2055, 2056, 2057, 2058, 2059, 2060.

These are disjoint from the screen seeds {101, 103, 107, 109, 113}, the retired seeds {11, 23, 37, 53, 71} and `config.CONFIRMATORY_SEEDS`.

**No re-estimation.** The screen runs no AL arms, so it produces no LICA − baseline paired SD. Getting one would need AL runs on screen seeds, which is outcome peeking. S = 60 is final and is not changed by any later number.

"""
block("### 8.1 Primary hypothesis", "### 8.4 Compute estimate", new8)

# ---------- §8.4 ----------
rep("- The evaluation starts only after `fetch_annotate.sh` finishes, because that job uses 3 × 2 threads on the 8-core box.",
"""- The evaluation starts only after `fetch_annotate.sh` finishes, because that job uses 3 × 2 threads on the 8-core box.
- **Before lock:** time 1 E. coli clade × 1 seed with the full v6.0 code (all 7 arms, per-round weighted χ² refit). E. coli is shakedown-only (v5.1 C1); no Kp or Sa label is read. If the projected 12-cell time exceeds the 40 h limit, the pair cap is lowered before lock, never S.
- Per-seed checkpointing. All 60 seeds are completed; the run is never stopped early at fewer seeds or after looking at results.""")

# ---------- §9 ----------
rep("- Fixed-hash seeding with `zlib.crc32`, never Python `hash()` (C7).",
"- Fixed-hash seeding with `zlib.crc32`, never Python `hash()` (C7). r2 adds the per-cell split-seed salt (§6).")
rep("- Sealed outer labels stay closed until Freeze 1 and Dr. Singh's sign-off. The v5.1 §4 confirmatory-unit decision stays open.",
"- Sealed outer labels stay closed until Freeze 1 and Dr. Singh's sign-off. The v5.1 §4 confirmatory-unit decision for the outer labels stays open; source-LOCO status is fixed by §0.")

# ---------- §10 ----------
new10 = """## 10. Resolved items O1–O9 (r2 defaults) and pre-lock checklist

| Item | r2 resolution | Where |
|---|---|---|
| O1 | Development status fixed in advance; no retroactive upgrade; confirmatory needs a fresh pre-registration | §0 |
| O2 | Cap of 4 evaluation pairs; S = 60 | §5.4, §8.3 |
| O3 | Generic `AMINOGLYCOSIDE` (rmt*, npm*) not counted in c_d; U? guard instead | §4.1, §4.4 |
| O4 | Catalogue-only family lists from `fam.tsv`/`AMRProt.fa`, written out | §4.3, §4.3.1 |
| O5 | Sa ciprofloxacin c = 0 is U? | §4.4 |
| O6 | +0.02 hard bar on the point estimate, plus one-sided test; honest MDE; nAUPRC for the 90% target | §8.1, §8.3 |
| O7 | ≤ 5% excluded per pair, ≤ 10% per clade; eligibility re-checked | §3.1 |
| O8 | Partial contig-end hits count as present; no coverage floor | §3.2 |
| O9 | PPLD stays exploratory | §7.7 |

Still open for the user (and Dr. Singh where noted): the per-clade cap value (10% chosen here; 5% is the stricter alternative); whether Dr. Singh signs the §0 status before the screen.

**Pre-lock checklist (lock is blocked until all hold):**
1. All v6.0 code written in `lgal`: AMRFinderPlus parser with the §3.1 validity rule and §3.2 whitelist, POINT_DISRUPT collapse, §4.3.1 list builder, §4.4 guard, inner screen split, per-cell split salt, B1s, PPLD, IUT and §8.1a statistics.
2. Unit tests pass: no T′ index reaches feature selection, distances, σ, strata, π_K, EPIG, PPLD or facility location; header-only TSVs give all-zero vectors; POINT_DISRUPT collapse; genome_id sorting before linkage; RNG seed values distinct.
3. E. coli 1-clade × 1-seed shakedown run and timed (§8.4).
4. `v6/catalogue_lists.tsv` written and hashed.
5. The final `lgal` commit SHA, this file's sha256 and the list file's sha256 recorded in `PLAN_v6.0.lock`, with the user's approval.

"""
block("## 10. Open decisions before lock", "## 11. Deviation log", new10)

open('PLAN_v6.0_DRAFT_r2.md','w',encoding='utf-8').write(s)
print("ok", len(s))
