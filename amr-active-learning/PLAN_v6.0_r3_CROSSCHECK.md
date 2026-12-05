# PLAN v6.0 r3: cross-check of Neon (High) round 2

Input: `gemini_ask/gemini_response19_neon.md` (0 blocking, 3 should-fix, 4 minor; VERDICT: REVISE). The response's own minor-issue numbering is inconsistent (the body numbers them 1–4; earlier back-references say #4, #5 and #7). The table below uses SF1–SF3 and M1–M4 in the order they appear under "Remaining Issues".
Checked against: `PLAN_v6.0_DRAFT_r2.md` (unchanged, sha256 `d4af42c969ada56b8b8ae571088afecbc175a4f3066b973265f2ccbd5e377ca5`) and a schema-only dry-run of the TSVs finished at 23:39 IST on 1 Dec 2026, Asia/Calcutta (`r3_work/dryrun_schema.py`, report `r3_work/dryrun_schema_report.txt`): columns and row counts only, no phenotype join, no sealed outer label opened, `fetch_annotate.sh` not touched (PID 4704 still running). Prepared 1 Dec 2026 (IST) by Grok Bot. Nothing locked or committed.

**Tally:** 7 accepted, 0 modified, 0 rejected.

| # | Sev. | Issue (short) | Verdict | Evidence | Change in r3 |
|---|---|---|---|---|---|
| SF1 | S | §5.2 and §6 split-seed formulas contradict each other | **Accept** | r2 §5.2 item 1 still passes raw seed s; item 2 uses `zlib.crc32(b"v6-inner-%d" % s)`; item 8 says all seeds are salted by pair (§6). §6 uses `v6-split|{species}|{drug}|{clade}|{e}` and `v6-inner|{species}|{drug}|{clade}|{s}`, and names only evaluation seed e for the outer template | §5.2 items 1–2 and §6 now share one pair: `v6-split|{species}|{drug}|{clade}|{s}` (outer) and `v6-inner|{species}|{drug}|{clade}|{s}` (inner), with s a screen seed or an evaluation seed |
| SF2 | S | Pair-missingness denominator and L0 rule for >10% clades undefined; cap not locked | **Accept** (Neon's recommended L0 rule) | r2 §3.1 says "the pair's labelled genomes" and "a clade over its cap is ineligible", without saying which genomes enter the 5% denominator or whether an over-cap clade leaves L0 | §3.1: 5% denominator = all labelled Yu et al. genomes in verified `clade_<k>` clades of the pair (`training`/`val` out). 10% cap locked. A clade over the cap is ineligible as held-out only; its valid genomes stay in L0. §6 restates the L0 rule. §10 no longer lists the cap as open |
| SF3 | S | Pre-lock checklist has no schema-only dry-run of the finished TSVs | **Accept** | The r2 checks used a partial snapshot. A mid-screen parser crash or an unmapped `bla*`/`rmt*` symbol would force a post-lock deviation | §10 item 6 added. A partial dry-run was also run now (see below); it does not replace the finished-set run required before lock |
| M1 | M | Stale r1 wording in §7.7 | **Accept** | r2 §7.7 still says "primary or secondary confirmatory tests" and that PPLD "would target uncatalogued resistance" on c = 0 where LICA uses EPIG, which contradicts the r2 uncertainty rule on U? | "confirmatory tests" → "development analyses". Bullet 2 now states that PPLD uses 2·min(p̄_r, 1−p̄_r) on U? |
| M2 | M | Pair-level IUT p-value and all-excluded-pair handling | **Accept** | r2 §8.2.1 applies Holm across pairs without p_p = max_b p_{p,b}. r2 §8.2.3 drops a seed only if all cells are excluded, but does not say what happens when one pair is fully excluded on a seed | §8.2.1 states p_p = max_b p_{p,b}. §8.2.3: the per-seed mean averages over pairs with at least one non-excluded cell; a fully excluded pair is omitted from that seed's mean; the seed is dropped only if every cell of every pair is excluded |
| M3 | M | Primary-claim wording can be read as a shifted null | **Accept** | The quoted r2 claim "LICA beats the best baseline by at least +0.02 AULC" can be misread as testing H0: Δ ≤ 0.02, even though the bar is a point-estimate gate | Quote replaced with "LICA statistically beats every baseline on these clades with an observed point-estimate gain of at least +0.02 AULC." The "not a shifted null" sentence is unchanged |
| M4 | M | Pair-cap lower bound; "23-column header listed above" | **Accept** | r2 §8.4 could lower the cap with no floor, conflicting with the 3-pair stop rule. r2 §3.1 named only 7 of 23 columns | §8.4: cap may fall only to 3; if 9 cells still exceed 40 h, change parallelism or the wall-clock limit, never a cap below 3. §3.1 lists the exact 23-column `AMRFINDER_TSV_HEADER` |

Round 1 (#1–#16) was already verified by Neon in this review; no further change.

## Schema-only dry-run (1 Dec 2026, 23:39 IST, Asia/Calcutta)

Script: `r3_work/dryrun_schema.py`. Inputs: finished files in `pilot_v51/amrfinder/tsv/`, plus `fam.tsv`, `AMRProt.fa`, `AMRProt-mutation.tsv` and the assembly id lists. No phenotype table was opened. `fetch_annotate.sh` (PID 4704) was still running and was not modified.

- Completeness: Sa 1,617/1,617 TSVs (complete). Kp 1,012/2,259 TSVs (incomplete; 1,247 ids still have no TSV). 2,629 TSVs parsed.
- (i) Header: 0 bad headers, 0 rows with a field count other than 23, 0 parse exceptions. Header-only valid TSVs: 2 Kp, 0 Sa. 81,405 data rows; 28,243 core-AMR rows.
- (ii) POINT_DISRUPT prefix assertion: 0 failures (49 Kp/Sa gene prefixes in `AMRProt-mutation.tsv`).
- (iii) Unmapped core-AMR symbols under §4.3.1: 196 distinct symbols, 7,760 rows. Almost all are point-mutation symbols (for example `gyrA_S84L`, `parC_S80F`, `ompK35_G208VfsTer5`) or names that are not `fam.tsv` nodes (`blaI`, `aac(6')-Ie/aph(2'')-Ia`, `aadD1`). These match drugs by the TSV `Subclass` token, not by the family lists, so being unmapped is expected. **0 of the unmapped symbols belong to F_AmpC, F_OXA1/2/10, IR_TEM/SHV or G_rmt.**
- Extra schema counts (not a Neon item): core-AMR `PARTIAL_CONTIG_END*` coverage n = 165, min 50.0, max 89.98, none below 50. Methods seen: BLASTX, EXACTX, POINTX, ALLELEX, PARTIALX, INTERNAL_STOP, PARTIAL_CONTIG_ENDX, POINTN. No `PARTIAL_CONTIG_ENDN`, `PARTIALN` or `HMM`.

This partial result does not replace the finished-set run required by §10 item 6.

## Unverified items carried in r3

The same items as in the r2 cross-check (drug-to-family rationale, ρ_cell, SD_cell, the Nadeau–Bengio training-set heuristic, and all snapshot counts from an unfinished annotation).
