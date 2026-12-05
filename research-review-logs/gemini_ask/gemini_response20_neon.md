## Verification of Round-2 Fixes

All 7 round-2 items (3 should-fix, 4 minor) are accurately and completely implemented in `PLAN_v6.0_DRAFT_r3.md`:

| R2 # | Severity | Panel Verification |
|---|---|---|
| **#1** | Should-fix | **Verified.** §5.2 (items 1, 2, 8) and §6 now specify one unified, cell-salted template for both screen and evaluation seeds: `v6-split |
| **#2** | Should-fix | **Verified.** §3.1 and §6 lock the per-clade missingness cap at 10%, define the 5% pair denominator as all labelled Yu et al. genomes in verified `clade_<k>` clades (excluding `training`/`val`), specify that >10%-missing clades are excluded only as held-out clades while their validly annotated genomes remain in $L_0$, and re-check C3 eligibility post-exclusion. |
| **#3** | Should-fix | **Verified.** §10 item 6 gates lock on a schema-only dry-run (`r3_work/dryrun_schema.py`, zero phenotype join) over the completed Kp and Sa TSVs checking 23-column header/row integrity, zero `POINT_DISRUPT` prefix failures, and zero unmapped symbols in `F_AmpC`, `F_OXA1/2/10`, `IR_TEM/SHV`, or `G_rmt`, with the report hash recorded in `PLAN_v6.0.lock`. Recording the partial dry-run (1,012 Kp + 1,617 Sa) while explicitly requiring the finished-set run is appropriate. |
| **#4** | Minor | **Verified.** §7.7 replaces "confirmatory tests" with "development analyses" (consistent with §0) and aligns bullet 2 with the updated model-uncertainty rule on `U?` genomes. |
| **#5** | Minor | **Verified.** §8.2.1 explicitly defines each pair's IUT $p$-value as $p_p = \max_{b \in \mathcal{B}} p_{p,b}$ prior to Holm–Bonferroni across the $P$ pairs, and §8.2.3 explicitly handles seeds where one pair has all cells excluded (omitting that pair from the seed mean without dropping the seed). |
| **#6** | Minor | **Verified.** §8.1 rephrases the primary claim accurately as a point-estimate gate (*"LICA statistically beats every baseline on these clades with an observed point-estimate gain of at least +0.02 AULC"*). |
| **#7** | Minor | **Verified.** §8.4 bounds any pre-lock pair-cap reduction at $\ge 3$ (preserving §5.4's stop rule), and §3.1 lists the exact 23-column `AMRFINDER_TSV_HEADER` constant verified by unit test. |

## Remaining Issues

- **Blocking:** None.

- **Should-fix:** None.

- **Cosmetic (non-blocking, fix at lock if convenient):** The column header in §10's resolution table still reads `r2 resolution` instead of `r3 resolution`.

The biostatistics (estimand, IUT dual gate, MDE honesty, NB secondary, clade consistency, censoring), active-learning evaluation (leakage isolation, unified per-cell split salting, canonical sorting, PPLD `U?` compliance, RNG distinctness), and bacterial genomics (AMRFinderPlus 4.2.7 exact header/0-hit retention, `Method` whitelist, `PARTIAL_CONTIG_ENDX/N` policy, `POINT_DISRUPT` collapse, zero-phenotype-join family lists, `U?` class-generic guard, finished-set dry-run gate) are complete and ready to proceed through the §10 pre-lock checklist.

VERDICT: OK
