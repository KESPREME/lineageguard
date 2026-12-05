from pathlib import Path
src = Path("/workspace/lineageguard/al_redesign/PLAN_v6.0_DRAFT_r2.md").read_text(encoding="utf-8")
s = src
assert s.startswith("# LineageGuard-AL: PLAN v6.0, revision r2 (DRAFT, NOT LOCKED)")

def rep(old, new, count=1):
    global s
    n = s.count(old)
    assert n == count, (n, old[:120])
    s = s.replace(old, new)

rep("# LineageGuard-AL: PLAN v6.0, revision r2 (DRAFT, NOT LOCKED)",
    "# LineageGuard-AL: PLAN v6.0, revision r3 (DRAFT, NOT LOCKED)")

rep(
"**Status: DRAFT r2.** Revision r2 (1 Dec 2026, IST) applies the round-1 review of Neon (High), `gemini_ask/gemini_response18_neon.md`. Each round-1 issue, its verdict (accept / modify / reject), the evidence and the change are listed in `PLAN_v6.0_r2_CROSSCHECK.md`. The r1 file `PLAN_v6.0_DRAFT.md` is left unchanged. This file is not locked. There is no `PLAN_v6.0.lock`, and this file has not been committed as a locked plan. Locking needs Nipun's explicit approval. Any sha256 quoted for this file is only a draft fingerprint.",
"""**Status: DRAFT r3.** Revision r3 (1 Dec 2026, IST) applies the round-2 review of Neon (High), `gemini_ask/gemini_response19_neon.md` (0 blocking, 3 should-fix, 4 minor; VERDICT: REVISE). Each round-2 issue, its verdict and the change are listed in `PLAN_v6.0_r3_CROSSCHECK.md`. The r1 file `PLAN_v6.0_DRAFT.md` and the r2 file `PLAN_v6.0_DRAFT_r2.md` are left unchanged. This file is not locked. There is no `PLAN_v6.0.lock`, and this file has not been committed as a locked plan. Locking needs Nipun's explicit approval. Any sha256 quoted for this file is only a draft fingerprint."""
)

rep(
"arithmetic in `r2_work/calc.py`, catalogue lookups in `r2_work/fams.py`.",
"arithmetic in `r2_work/calc.py`, catalogue lookups in `r2_work/fams.py`; for r3 also `gemini_response19_neon.md` (Neon, High, round 2) and the schema-only dry-run `r3_work/dryrun_schema_report.txt` (TSV columns and row counts only, no phenotype join)."
)

# ---- §3.1 header + missingness ----
rep(
"- Real output has these columns: `Element symbol`, `Scope`, `Type`, `Subtype`, `Class`, `Subclass`, `Method`, and others.\n"
"- **Valid annotation (fixed).** A genome is validly annotated if and only if (a) its assembly FASTA is non-empty, (b) its `amrfinder` log shows exit status 0, and (c) its output TSV exists and its first line is the 23-column header listed above. A valid TSV with **zero data rows** is kept and gives an all-zero catalogue feature vector. It is never treated as missing. (Snapshot check, 1 Dec 2026: 2 of 811 Kp TSVs and 0 of 1,617 Sa TSVs are header-only. These are schema counts on a partial snapshot, not dataset sizes of record.)",
"""- The parser constant `AMRFINDER_TSV_HEADER` is the exact 23-column AMRFinderPlus 4.2.7 header, in this order: `Name`, `Protein id`, `Contig id`, `Start`, `Stop`, `Strand`, `Element symbol`, `Element name`, `Scope`, `Type`, `Subtype`, `Class`, `Subclass`, `Method`, `Target length`, `Reference sequence length`, `% Coverage of reference`, `% Identity to reference`, `Alignment length`, `Closest reference accession`, `Closest reference name`, `HMM accession`, `HMM description`. The parser unit test (§10 item 2) checks this constant against a fixture TSV.
- **Valid annotation (fixed).** A genome is validly annotated if and only if (a) its assembly FASTA is non-empty, (b) its `amrfinder` log shows exit status 0, and (c) its output TSV exists and its first line equals `AMRFINDER_TSV_HEADER`. A valid TSV with **zero data rows** is kept and gives an all-zero catalogue feature vector. It is never treated as missing. (Schema-only dry-run, 1 Dec 2026 23:39 IST, Asia/Calcutta: 2 of 1,012 Kp TSVs and 0 of 1,617 Sa TSVs are header-only; all 2,629 finished TSVs match the header; 0 rows have a field count other than 23. Annotation was still running, Kp incomplete. These are not dataset sizes of record.)"""
)

rep(
"""- **Missingness caps (resolves O7).** Per pair: at most **5%** of the pair's labelled genomes excluded. Per clade: at most **10%** of the clade's labelled genomes excluded. A clade over its cap is ineligible. A pair over its cap is not screened. Both are recorded before the screen.
- After exclusions, clade eligibility (≥ 40 R, ≥ 40 S, n ≥ 215; v5.1 C3) is re-checked on the included genomes only. §1's list of 11 pairs is the candidate list; a pair that drops below 2 eligible clades is not screened.""",
"""- **Missingness caps (resolves O7; per-clade cap locked at 10%).** The denominator is labelled genomes in the Yu et al. deposit (never sealed outer labels).
  - **Pair cap (5%).** The denominator is all labelled genomes in verified `clade_<k>` clades for that pair. `training`/`val` audit rows are excluded from the denominator and are never analysed.
  - **Clade cap (10%).** The denominator is that clade's labelled genomes.
  - A clade over the 10% cap is **ineligible as a held-out clade** for the screen and the evaluation. Its validly annotated genomes are **retained in L0** when another clade of the same pair is held out. A pair over the 5% cap is not screened. Both outcomes are recorded before the screen.
- After exclusions, clade eligibility (≥ 40 R, ≥ 40 S, n ≥ 215; v5.1 C3) is re-checked on the included genomes of each remaining held-out-eligible clade. §1's list of 11 pairs is the candidate list; a pair that drops below 2 eligible held-out clades is not screened."""
)

# ---- §5.2 / §6 seeds ----
rep(
"1. Outer split: v5.1 C4 `grouped_split` of clade c with seed s gives U′(s) and T′(s). **No T′(s) row is scored, predicted or used in any way in the screen.**\n"
"2. Inner split: the same v5.1 C4 constrained grouped split applied to U′(s) alone, with seed `zlib.crc32(b\"v6-inner-%d\" % s)` (fixed-hash). Single-linkage clusters are recomputed within U′(s), with test fraction 0.27–0.33 of |U′| and |π_inner-val − π_U′| ≤ 0.05. This gives U′_a (inner pool) and U′_b (inner validation). Only pool labels enter this prevalence check.",
"1. Outer split: v5.1 C4 `grouped_split` of clade c with seed `zlib.crc32(f\"v6-split|{species}|{drug}|{clade}|{s}\".encode())` gives U′(s) and T′(s). **No T′(s) row is scored, predicted or used in any way in the screen.**\n"
"2. Inner split: the same v5.1 C4 constrained grouped split applied to U′(s) alone, with seed `zlib.crc32(f\"v6-inner|{species}|{drug}|{clade}|{s}\".encode())` (fixed-hash). Single-linkage clusters are recomputed within U′(s), with test fraction 0.27–0.33 of |U′| and |π_inner-val − π_U′| ≤ 0.05. This gives U′_a (inner pool) and U′_b (inner validation). Only pool labels enter this prevalence check."
)

rep(
"8. All split seeds are salted by pair (§6).",
"8. The split-seed formulas in items 1–2 are the same templates as §6, with s a screen seed here and an evaluation seed there."
)

rep(
"- Cells: (pair, held-out clade) for each evaluation pair, using the 3 largest eligible verified clades (2 if only 2 are eligible, e.g. Sa ciprofloxacin). L0 = all other verified clades (v5.1 §3 item 4).",
"- Cells: (pair, held-out clade) for each evaluation pair, using the 3 largest eligible verified clades (2 if only 2 are eligible, e.g. Sa ciprofloxacin). L0 = all other verified clades (v5.1 §3 item 4), including any verified clade that exceeded the 10% missingness cap, using only its validly annotated genomes (§3.1)."
)

rep(
"- **Split seed salted by cell (new in r2).** The `grouped_split` seed for (pair, clade, evaluation seed e) is `zlib.crc32(f\"v6-split|{species}|{drug}|{clade}|{e}\".encode())`, and for the inner screen split `zlib.crc32(f\"v6-inner|{species}|{drug}|{clade}|{s}\".encode())`. Kp drugs on the same clade no longer reuse the same draws. All arms in a cell still share one split per seed.",
"- **Split seed salted by cell (new in r2; formulas unified in r3).** For any seed s, which may be a screen seed or an evaluation seed, the outer `grouped_split` seed for (pair, clade, s) is `zlib.crc32(f\"v6-split|{species}|{drug}|{clade}|{s}\".encode())`. The inner screen split uses `zlib.crc32(f\"v6-inner|{species}|{drug}|{clade}|{s}\".encode())`. Kp drugs on the same clade no longer reuse the same draws. All arms in a cell still share one split per seed."
)

# ---- §7.7 ----
rep(
"  - It is defined for every genome, including c = 0 genomes, where LICA substitutes EPIG for U?. That is where PPLD would target uncatalogued resistance.",
"  - On U? genomes, PPLD uses model uncertainty 2·min(p̄_r, 1 − p̄_r) in place of LICA's substitution of EPIG for d̃. PPLD does not treat c = 0 on a U? drug as q = 0."
)

rep(
"- It is pre-registered as a separately named **exploratory** arm. It is not part of the primary or secondary confirmatory tests, because adding it to the intersection-union family (§8.1) would change the primary hypothesis.",
"- It is pre-registered as a separately named **exploratory** arm. It is not part of the primary or secondary development analyses, because adding it to the intersection-union family (§8.1) would change the primary hypothesis."
)

# ---- §8.1 claim ----
rep(
'The primary claim "LICA beats the best baseline by at least +0.02 AULC" holds if and only if, **for every b ∈ 𝔅**:',
'The primary claim is: "LICA statistically beats every baseline on these clades with an observed point-estimate gain of at least +0.02 AULC." That claim holds if and only if, **for every b ∈ 𝔅**:'
)

# ---- §8.2 ----
rep(
"1. **Per-pair tests.** For each evaluation pair, the same IUT (test part only) with D computed over that pair's cells only. Holm–Bonferroni across evaluation pairs, α = 0.05. The +0.02 bar is reported descriptively per pair.",
"1. **Per-pair tests.** For each evaluation pair, the same IUT (test part only) with D computed over that pair's cells only. The pair-level IUT p-value is p_p = max_{b ∈ 𝔅} p_{p,b}. Holm–Bonferroni is applied across the P such p_p values, α = 0.05. The +0.02 bar is reported descriptively per pair."
)

rep(
"   - Cell-seeds whose full-pool nAUPRC ≤ 0 are excluded and counted. A seed is dropped only if all its cells are excluded; the count is reported.\n"
"   - Per seed, the mean over pairs (then cells) of (L_LICA − L_b). One-sided Wilcoxon signed-rank test (LICA needs fewer labels), Holm over the 4 baselines. The percentage of censored cell-seeds per arm is reported beside the test.",
"   - Cell-seeds whose full-pool nAUPRC ≤ 0 are excluded and counted. A seed is dropped only if all its cells, across all pairs, are excluded; the count is reported.\n"
"   - Per seed, the mean is taken over pairs that have at least one non-excluded cell on that seed, and within each such pair over its non-excluded cells, of (L_LICA − L_b). A pair whose every cell is excluded on that seed is omitted from that seed's mean; this does not drop the seed. One-sided Wilcoxon signed-rank test (LICA needs fewer labels), Holm over the 4 baselines. The percentage of censored cell-seeds per arm is reported beside the test."
)

# ---- §8.4 ----
rep(
"- **Before lock:** time 1 E. coli clade × 1 seed with the full v6.0 code (all 7 arms, per-round weighted χ² refit). E. coli is shakedown-only (v5.1 C1); no Kp or Sa label is read. If the projected 12-cell time exceeds the 40 h limit, the pair cap is lowered before lock, never S.",
"- **Before lock:** time 1 E. coli clade × 1 seed with the full v6.0 code (all 7 arms, per-round weighted χ² refit). E. coli is shakedown-only (v5.1 C1); no Kp or Sa label is read. If the projected 12-cell time exceeds the 40 h limit, the pair cap is lowered before lock, never S, and **never below 3** (the §5.4 stop rule). If the projected time for 9 cells (3 pairs) still exceeds 40 h, parallelism is adjusted or the wall-clock limit is raised before lock; the cap is not lowered below 3."
)

# ---- §10 ----
rep("## 10. Resolved items O1–O9 (r2 defaults) and pre-lock checklist",
    "## 10. Resolved items O1–O9 (r3 defaults) and pre-lock checklist")

rep("| O7 | ≤ 5% excluded per pair, ≤ 10% per clade; eligibility re-checked | §3.1 |",
    "| O7 | ≤ 5% excluded per pair (denominator: labelled genomes in verified `clade_<k>` clades); ≤ 10% per clade (locked); over-cap clades ineligible as held-out only, retained in L0 | §3.1 |")

rep(
"Still open for the user (and Dr. Singh where noted): the per-clade cap value (10% chosen here; 5% is the stricter alternative); whether Dr. Singh signs the §0 status before the screen.",
"The per-clade missingness cap is **locked at 10%** in this draft. Still open: whether Dr. Singh signs the §0 development status before the screen (optional; the status is fixed either way)."
)

rep(
"""5. The final `lgal` commit SHA, this file's sha256 and the list file's sha256 recorded in `PLAN_v6.0.lock`, with the user's approval.
""",
"""5. The final `lgal` commit SHA, this file's sha256 and the list file's sha256 recorded in `PLAN_v6.0.lock`, with the user's approval.
6. Once `fetch_annotate.sh` finishes, and **before lock**, re-run the schema-only dry-run parse (`r3_work/dryrun_schema.py`; zero phenotype join) on every Kp and Sa TSV, and record the report hash in the lock record. The run must show: (i) every TSV's first line equals `AMRFINDER_TSV_HEADER` and every data row has 23 fields; (ii) zero `POINT_DISRUPT` prefix-assertion failures; (iii) every §4.3.1-unmapped core-AMR symbol inspected, with none belonging to `F_AmpC`, `F_OXA1/2/10`, `IR_TEM/SHV` or `G_rmt`. A partial run on 1 Dec 2026 23:39 IST (1,012/2,259 Kp TSVs, all 1,617 Sa TSVs; annotation still running) already met (i)–(iii): 0 bad headers, 0 POINT_DISRUPT failures, 196 unmapped symbols (7,760 rows), mostly point-mutation symbols such as `gyrA_S84L` that are not `fam.tsv` nodes (expected; they match drugs by the TSV `Subclass` token, not by the family lists), and 0 of those symbols in the locked lists. That partial result does not replace the finished-set run.
"""
)

dest = Path("/workspace/lineageguard/al_redesign/PLAN_v6.0_DRAFT_r3.md")
dest.write_text(s, encoding="utf-8")
print("ok", len(s), "bytes")
# leftover contradictions
for needle in [
    'v6-inner-%d',
    'evaluation seed e',
    'header listed above',
    'confirmatory tests',
    'where LICA substitutes EPIG',
    'open decision O2',
    'the pair cap is lowered before lock, never S.',
]:
    print("leftover", needle, s.count(needle))
