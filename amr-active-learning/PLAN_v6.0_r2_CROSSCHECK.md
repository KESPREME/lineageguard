# PLAN v6.0 r2: cross-check of Neon (High) round 1

Input: `gemini_ask/gemini_response18_neon.md` (6 blocking, 6 should-fix, 4 minor; VERDICT: REVISE).
Checked against: `PLAN_v6.0_DRAFT.md` (r1, unchanged, sha256 `4fc393e688401ffbc98efe86802a5b7e38e45af6a5cc5ad3b9acd013959a847d`), `lgal` at `f2a07e2`, AMRFinderPlus DB `2026-10-29.1` (`fam.tsv`, `AMRProt.fa`, `AMRProt-mutation.tsv`, `AMR_DNA-Staphylococcus_aureus.tsv`), and the partial AMRFinderPlus output snapshot in `pilot_v51/amrfinder/tsv/` (811 Kp + 1,617 Sa TSVs at about 22:55 IST on 1 Dec 2026; schema columns only, never joined to phenotypes; no sealed outer label opened). Arithmetic in `r2_work/calc.py`, catalogue lookups in `r2_work/fams.py`. Prepared 1 Dec 2026 (IST) by Grok Bot. Nothing locked or committed.

**Tally:** 8 accepted, 8 modified, 0 rejected in full. Four sub-points rejected with evidence (in #6, #11, #13, #14).

| # | Sev. | Issue (short) | Verdict | Evidence | Change in r2 |
|---|---|---|---|---|---|
| 1 | B | 60 seeds re-split the same clades; naive paired t overstates significance | **Modify** | Given the fixed clades, L0 and data, the seeds' D_s are i.i.d. (each seed draws an independent split and bootstrap), so the naive t-test is valid for the conditional split-average estimand. It is not valid for generalising beyond these clades. NB factor 1/S + n_test/n_train with 0.30/0.70 = 0.43 checked against Nadeau & Bengio (2003), *Mach. Learn.* 52:239–281, doi:10.1023/A:1024068626366. At S = 60 the NB test needs a true gain of about 0.03–0.27 (table in §8.3), so making it co-primary would make the study unable to succeed | §8.1 states the conditional estimand and the wording "on these clades". §8.1a adds the NB-corrected test as a pre-registered secondary (heuristic adaptation, stated). §8.1b adds the clade-consistency criterion (≥ ⌈2k/3⌉ cells, majority of pairs), reported with the primary, not a rejection gate. Split seeds salted by (species, drug, clade, seed) (§6, §5.2) |
| 2 | B | +0.02 hard bar contradicts "80% power at +0.02" | **Modify** (formula) | Correct that power at true 0.02 is ≈ 50% for one baseline. Both gates are monotone in the same D̄_b, so the exact one-baseline MDE is max(0.02, t*·SE) + 0.842·SE. Neon's 0.02 + 0.84·SE holds only while t*·SE ≤ 0.02 (SD_D ≤ 0.093 at S = 60) | §8.1 exact rule: for every b, one-sided t rejects (t_{0.95,59} = 1.671) **and** D̄_b ≥ 0.02; not a shifted null. §8.3 rewritten: "no 80% power at 0.02" stated; MDE tables (e.g. SD_D 0.0623 → MDE₁ 0.027, MDE₄ 0.033) |
| 3 | B | O1 lets development runs be upgraded later; screen overlap 1 − 0.3⁵ | **Accept** | 1 − 0.3⁵ = 0.99757 (≈ 99.8%) is right if splits are independent. Splits are cluster-constrained, so it is an approximation; the real overlap is reported per cell | New §0: development status fixed now; no upgrade; confirmatory needs a fresh pre-registration; reporting wording rule. §5.5 points to §0 |
| 4 | B | O4 gene lists not written | **Modify** | Lists built from the catalogue only. `fam.tsv`: blaCMY, blaDHA, blaFOX, blaACT, blaMIR, blaMOX, blaACC, blaLAT all sit under `bla-C` (60 descendant nodes); **blaBIL is not a node in this DB**; blaOXA-1/2/10 are `blaOXA-1_fam` etc.; blaCTX-M, blaPER, blaVEB, blaGES carry `CEPHALOSPORIN`; blaSHV, blaTEM families carry `BETA-LACTAM` but alleles differ (`AMRProt.fa` field 8, e.g. blaSHV-12 `CEFIDEROCOL/CEPHALOSPORIN`). Only inhibitor token in DB: `CEFEPIME-TANIBORBACTAM`. 60 TEM/SHV alleles have "inhibitor-resistant" in the product name; in the Kp snapshot only blaSHV-52 | §4.3 rows rewritten; new §4.3.1 with family-resolution order and lists F_AmpC, F_OXA1/2/10, IR_TEM/SHV, G_rmt; lists written to `v6/catalogue_lists.tsv` and hashed at lock. Drug rationale marked unverified (Neon's, not checked against a primary source) |
| 5 | B | §3.2 contradicts O8; Method blacklist incomplete; 0-hit TSVs | **Accept** | Snapshot core-AMR Methods: ALLELEX, BLASTX, EXACTX, INTERNAL_STOP, PARTIALX, PARTIAL_CONTIG_ENDX, POINTX, POINTN. 152 PARTIAL_CONTIG_ENDX rows, all 50–90% coverage. 2 of 811 Kp TSVs are header-only (valid 0-hit) | §3.2 whitelist; partial contig-end present with "no coverage floor" locked (O8), coverage reported. §3.1 validity rule (non-empty FASTA, exit 0, header present); header-only TSVs kept as all-zero |
| 6 | B | O3 exclusion of rmt*/armA makes c = 0 read as N | **Modify** | Real problem: §4.4 gives N on c = 0. `fam.tsv`: rmtA–rmtI under `rmt` and npmA/B/C under `npmA_gen` are `AMINOGLYCOSIDE`; armA is under `rmt` but `GENTAMICIN`. Kp snapshot: rmtC 2, rmtF 1, rmtF1 3, rmtG 1, armA 7, aac(6')-33 1 (generic). **Rejected sub-points:** mapping rmt* into c_d (user default O3 keeps them uncounted); Sa 23S macrolide concern: Sa snapshot has 0 generic-`MACROLIDE` rows, and the Sa 23S rows in `AMR_DNA-Staphylococcus_aureus.tsv` are `LINEZOLID` | §4.1 O3 resolved; §4.4 class-generic guard: c = 0 with a generic-token row (or a G_rmt row, for amikacin/tobramycin) becomes U?, not N. c_d and q_d unchanged |
| 7 | S | Lock needs the code SHA | **Accept** | No v6.0 code exists yet at `f2a07e2` | §10 pre-lock checklist: code, unit tests, E. coli shakedown, commit SHA and list hash in the lock record. No code written in this step |
| 8 | S | PPLD: q = 0 on U?; stuck disagreement; f update typo | **Modify** | (a) and (c) are correct as written. (b) is real but inherent to a frozen prior | §7.7: δ = model uncertainty 2·min(p̄, 1−p̄) on U?; correct update (decrement n_g, recompute f_h); limitation documented and measured; still exploratory (O9) |
| 9 | S | Screen clades ≠ evaluation clades; post-exclusion eligibility | **Accept** | r1 §5.2 "up to 4" vs §6 "3 largest" confirmed; `lgal/screen.py` uses `max_clades=4` | §5.2 screens exactly the evaluation clades. §3.1: caps 5% per pair and 10% per clade, retry once, eligibility re-check, excluded/included R/S audit (descriptive only) |
| 10 | S | Censoring at 51 | **Accept** | Grid step is 10, so 51 understates failure | §8.2: censor at 60; seed dropped only if all cells excluded; % censored per arm reported |
| 11 | S | B1s collapse, tie order, RNG collisions | **Modify** | (a) correct. (b) adopted as a report, not PAM, to keep the arm unchanged. (c) **rejected:** for the 7 arm names and seeds 2001–2060, all 420 values of seed·97 + crc32(arm) mod 1000 are distinct; the RNG is created once per arm before the round loop (`alloop.py` line 58), so it persists across rounds | §7.6: sort by genome_id; use the cluster count fcluster returns; report strata count and exp(H); start-up assertion of distinct seeds |
| 12 | S | Equal cell weighting; optimistic power | **Accept** | k = 12 cells could all be Kp; r1 power assumed independence | §8.1 equal weight per pair primary, per-cell sensitivity; §8.3 table at ρ_cell = 0, 0.3, 0.5 (ρ unknown); 4-way IUT bound MDE₄ |
| 13 | M | Screen learner unclear; C4 fallback unspecified | **Modify** | Learner: `lgal/screen.py` fits `Committee` (the evaluation committee). **Rejected sub-point:** the C4 fallback is already defined in `lgal/split.py` (best draw by |n_test/n − 0.30|/0.03 + |Δπ|/0.05, flagged) | §5.2 names the learner and the existing fallback; fallback counts reported for outer and inner splits. Neon's ±0.02 relaxation not adopted |
| 14 | M | π_K smoothing; scaler scope | **Modify** | `alloop._catalogue_pi`: empty tier → 0.5, else raw L0 rate. L0 is all other verified clades, so sparse tiers are unlikely; LICA kept unchanged. **Rejected sub-point:** `lgal/committee.py` has no scaler; features are binary | §4.4 documents the π_K rule and logs tier counts; §6 states no scaler and fit-on-L0 ∪ A_r only |
| 15 | M | χ² refit cost unmeasured | **Accept** | §8.4 r1 states the refit cost is unmeasured | §8.4: time 1 E. coli clade × 1 seed before lock; cut the pair cap, never S; checkpoint; complete all 60 seeds |
| 16 | M | Gene names with `_` break POINT_DISRUPT parse | **Accept** (checked) | 49 distinct Kp/Sa gene prefixes in `AMRProt-mutation.tsv`, none containing `_`; `ramR_Y59_M133del` parses to ramR | §3.3 notes the check; parser asserts the prefix is in the gene list |

## O1–O9 (r2 defaults)

| Item | Neon r1 | r2 |
|---|---|---|
| O1 | Revise | Development status fixed in advance (§0) |
| O2 | Accept with caveats | 4 pairs, S = 60; Kp-only allowed and reported as such |
| O3 | Reject | Kept: generic rows not counted; U? guard added (#6) |
| O4 | Approve, write lists | Lists written (§4.3.1) |
| O5 | Approve | Sa ciprofloxacin c = 0 → U? |
| O6 | Split | Exact dual gate + honest MDE; nAUPRC; censor 60 |
| O7 | Strengthen | 5% per pair, 10% per clade (10% is my choice; 5% is the stricter option) |
| O8 | Approve | Present; no coverage floor |
| O9 | Approve exploratory | Exploratory; fixes from #8 |

## Unverified items carried in r2

- The drug-to-family rationale in §4.3 (which β-lactamase families matter for cefepime, cefoxitin, pip-tazo) is Neon's and was not checked against a primary source. The lists themselves are exact catalogue lookups.
- ρ_cell, SD_cell for Kp/Sa, and the true screen–evaluation overlap.
- Treating U′ as the NB "training set" is a heuristic.
- All snapshot counts come from a partial, still-running annotation and are not dataset sizes of record.

---

Round 2 of Neon (High) is recorded in `PLAN_v6.0_r3_CROSSCHECK.md`. The r2 plan file was not edited after lock-fingerprint `d4af42c969ada56b8b8ae571088afecbc175a4f3066b973265f2ccbd5e377ca5`.
