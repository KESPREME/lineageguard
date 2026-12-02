# LineageGuard-AL: PLAN v6.0, revision r3 (DRAFT, NOT LOCKED)

**Status: DRAFT r3.** Revision r3 (1 Dec 2026, IST) applies the round-2 review of Neon (High), `gemini_ask/gemini_response19_neon.md` (0 blocking, 3 should-fix, 4 minor; VERDICT: REVISE). Each round-2 issue, its verdict and the change are listed in `PLAN_v6.0_r3_CROSSCHECK.md`. The r1 file `PLAN_v6.0_DRAFT.md` and the r2 file `PLAN_v6.0_DRAFT_r2.md` are left unchanged. This file is not locked. There is no `PLAN_v6.0.lock`, and this file has not been committed as a locked plan. Locking needs Nipun's explicit approval. Any sha256 quoted for this file is only a draft fingerprint.

**What this plan closes.** PLAN_v5.1 is closed as a **null result: 0 of 11 screenable pairs passed** the locked seed-11 headroom screen (`pilot_v51/REPORT_v51.md`). That screen used the pre-specified name-regex proxy catalogue, with deviations D1–D4 (plus D5, no pilot run) logged in `v51/DEVIATIONS.md`. The v5.1 result stands as reported. It is not re-screened, re-labelled or re-qualified.

**Why this is a new version.** PLAN_v5.1 §0 says that no further design change is allowed before Freeze 1 "without a new, separately logged and user-approved version". v6.0 is that new version. It takes effect only after the user approves it and it is locked.

**§0. Inferential status (fixed before lock and before any screen; resolves O1).**
- Every v6.0 source-LOCO run (screen and evaluation) is a **pre-registered internal development study**. This status is fixed now. It is not upgraded to "confirmatory" after any run, whatever the result.
- Reason: the 5-seed screen sees labels of genomes that later sit in evaluation test sets T′(e) (§5.5). With a test fraction of about 0.30, a genome is in the screen pool in at least one of 5 splits with probability 1 − 0.3⁵ = 0.9976 if the splits were independent. The splits are cluster-constrained, so this figure is an approximation and the true overlap is unverified until the splits are drawn. It is reported per cell.
- "Confirmatory" is reserved for the sealed outer labels at Freeze 1, under Dr. Singh's sign-off. A confirmatory source-LOCO study would need a fresh pre-registration on data not used by this screen.
- Wording rule for every v6.0 report: "pre-registered development result", never "confirmatory", "validated" or "clinically validated". Predictive association is never called causation.

Prepared 1 Dec 2026 (IST) by Grok Bot (research assistant). No AI is an author. Nobody was contacted, and no sign-up was made. No sealed outer label and no custodian key was touched. No lgal code was changed. No screen, AUROC, gap or AL number has been computed on the AMRFinderPlus features. The only AMRFinderPlus outputs read for this draft were schema-level counts (Type, Scope, Subtype, Method, Class, Subclass, Element symbol and, in r2, `% Coverage of reference` and file header/row counts), and they were never joined to phenotype labels.

Base document: `PLAN_v5.1.md` (sha256 `497dec2ca73d287cae868072d585460afdeca1d50dd4243df6aea6e3748cfa59`, locked 2026-11-26 02:31:47 IST, lgal commit `b8ec00b`), which in turn rests on `PLAN_v5.md`. **Every rule in PLAN_v5.1 and PLAN_v5 stays in force unless a section below replaces it.** §9 lists what is unchanged.

Evidence used: `NEON15_CROSSCHECK.md`; `/workspace/gemini_ask/gemini_response16_neon.md` (Neon, Medium); `/workspace/gemini_ask/gemini_response17_neon.md` (Neon, High); `pilot_v5/pilot_results.json` (E. coli pilot timings and per-seed AULC); `pilot_v51/screen_v51.json`; lgal source at commit `f2a07e2`; AMRFinderPlus DB `2026-10-29.1` files `fam.tsv` and `AMRProt-mutation.tsv`; for r2 also `AMRProt.fa` headers, `AMR_DNA-Staphylococcus_aureus.tsv`, `gemini_response18_neon.md` (Neon, High, round 1), `lgal/split.py`, `lgal/screen.py`, `lgal/committee.py`, `lgal/alloop.py`; arithmetic in `r2_work/calc.py`, catalogue lookups in `r2_work/fams.py`; for r3 also `gemini_response19_neon.md` (Neon, High, round 2) and the schema-only dry-run `r3_work/dryrun_schema_report.txt` (TSV columns and row counts only, no phenotype join).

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
- The parser constant `AMRFINDER_TSV_HEADER` is the exact 23-column AMRFinderPlus 4.2.7 header, in this order: `Name`, `Protein id`, `Contig id`, `Start`, `Stop`, `Strand`, `Element symbol`, `Element name`, `Scope`, `Type`, `Subtype`, `Class`, `Subclass`, `Method`, `Target length`, `Reference sequence length`, `% Coverage of reference`, `% Identity to reference`, `Alignment length`, `Closest reference accession`, `Closest reference name`, `HMM accession`, `HMM description`. The parser unit test (§10 item 2) checks this constant against a fixture TSV.
- **Valid annotation (fixed).** A genome is validly annotated if and only if (a) its assembly FASTA is non-empty, (b) its `amrfinder` log shows exit status 0, and (c) its output TSV exists and its first line equals `AMRFINDER_TSV_HEADER`. A valid TSV with **zero data rows** is kept and gives an all-zero catalogue feature vector. It is never treated as missing. (Schema-only dry-run, 1 Dec 2026 23:39 IST, Asia/Calcutta: 2 of 1,012 Kp TSVs and 0 of 1,617 Sa TSVs are header-only; all 2,629 finished TSVs match the header; 0 rows have a field count other than 23. Annotation was still running, Kp incomplete. These are not dataset sizes of record.)
- Genomes without a valid annotation when `fetch_annotate.sh` finishes are retried once with the same command and versions. Those still invalid are excluded from every analysis before any screen number is computed.
- **Missingness caps (resolves O7; per-clade cap locked at 10%).** The denominator is labelled genomes in the Yu et al. deposit (never sealed outer labels).
  - **Pair cap (5%).** The denominator is all labelled genomes in verified `clade_<k>` clades for that pair. `training`/`val` audit rows are excluded from the denominator and are never analysed.
  - **Clade cap (10%).** The denominator is that clade's labelled genomes.
  - A clade over the 10% cap is **ineligible as a held-out clade** for the screen and the evaluation. Its validly annotated genomes are **retained in L0** when another clade of the same pair is held out. A pair over the 5% cap is not screened. Both outcomes are recorded before the screen.
- After exclusions, clade eligibility (≥ 40 R, ≥ 40 S, n ≥ 215; v5.1 C3) is re-checked on the included genomes of each remaining held-out-eligible clade. §1's list of 11 pairs is the candidate list; a pair that drops below 2 eligible held-out clades is not screened.
- **Missingness audit (descriptive only).** Per clade: number excluded, and the R and S counts among excluded vs included genomes. These are pool labels from the Yu et al. deposit, never sealed outer labels. The audit is reported; it is never used to choose pairs, clades, tokens or arms.
- The v5.1 C2 qualification rule (real calls for 100% of analysed genomes) is then met by construction.

### 3.2 Row filter (fixed)

Keep a row only if every condition holds:

1. `Type == "AMR"` (drops STRESS and VIRULENCE).
2. `Scope == "core"` (drops every `plus` row, including plus-scope AMR).
3. **Method whitelist (replaces the r1 blacklist).**
   - `Subtype == "AMR"`: keep only `Method ∈ {ALLELEX, EXACTX, BLASTX, ALLELEN, EXACTN, BLASTN, PARTIAL_CONTIG_ENDX, PARTIAL_CONTIG_ENDN}`.
   - `Subtype ∈ {"POINT", "POINT_DISRUPT"}`: keep only `Method ∈ {POINTX, POINTN}`.
   - Every other Method (for example `INTERNAL_STOP`, `PARTIALX`, `PARTIALN`, `HMM`) means the row is dropped, and that element counts as **absent**.
4. **Partial contig-end hits count as present (resolves O8).** `PARTIAL_CONTIG_ENDX/N` rows are kept with **no extra coverage floor** beyond AMRFinderPlus's own reporting thresholds. Locked as "no coverage floor". The `% Coverage of reference` of every kept `PARTIAL_CONTIG_END*` row is reported per species. (Snapshot check: 152 core-AMR `PARTIAL_CONTIG_ENDX` rows across Kp and Sa, all with coverage between 50% and 90%; no `PARTIAL_CONTIG_ENDN`, `PARTIALN` or `HMM` rows seen. Partial snapshot, not of record.)

Methods seen in the 1 Dec snapshot for core AMR rows: ALLELEX, BLASTX, EXACTX, INTERNAL_STOP, PARTIALX, PARTIAL_CONTIG_ENDX, POINTX, POINTN. The whitelist is fixed regardless of what the finished run contains.

### 3.3 Feature units (protected block (i), fixed, never filtered)

- **Acquired gene or exact point mutation** (`Subtype` AMR or POINT): one binary feature per exact `Element symbol` (for example `blaKPC-2`, `gyrA_S84L`, `parC_S80F`).
- **POINT_DISRUPT rule** (loss of function in porins and regulators): one binary feature per **gene**, `<gene>_DISRUPT`. Here `<gene>` is the text of `Element symbol` before the first `_` (checked: no Kp or Sa gene symbol in `AMRProt-mutation.tsv` contains `_`; the 49 distinct gene prefixes are plain names such as `ompK35`, `ramR`, `gyrA`; the multi-underscore symbol `ramR_Y59_M133del` still parses to `ramR`. The parser asserts that `<gene>` is in that gene list and fails loudly otherwise), and the feature is 1 if any POINT_DISRUPT row is reported in that gene. For example, `ompK35_E42RfsTer47` and `ompK35_G208VfsTer5` both set `ompK35_DISRUPT = 1`. The exact frameshift or stop symbols are not separate features.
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
- **Class-generic Subclass tokens are not mapped by default.** These are tokens equal to the class name: `BETA-LACTAM`, `AMINOGLYCOSIDE`, `MACROLIDE`, `LINCOSAMIDE`, `PHENICOL`, `EFFLUX`. In particular, generic `BETA-LACTAM` is never mapped to carbapenems or cephalosporins. **Resolves O3:** the generic `AMINOGLYCOSIDE` token (in this DB: the fam.tsv `rmt` family rmtA–rmtI, the `npmA_gen` family npmA/npmB/npmC, and some aac alleles such as aac(6')-33) is **not counted** in c_d for any drug. armA keeps its own `GENTAMICIN` token, so it counts for gentamicin only, as the schema says. To stop these genomes being read as expected-susceptible, §4.4 adds a U? guard.
- c_d(x) = number of **distinct feature units** (§3.3) in genome x that match d.

### 4.2 Monotone map (fixed, not fitted)

**q_d(x) = 1 − 2^(−c_d(x))**, so c = 0, 1, 2, 3 gives q = 0, 0.5, 0.75, 0.875.

Justification, stated before any number:
- It is strictly increasing, bounded in [0, 1), and has no free parameter. Nothing is fitted on any label.
- One determinant gives 0.5, not near 1, because a single catalogued element is not always expressed or sufficient, and many elements here are regulators or low-level mechanisms. Each further independent determinant halves the remaining distance to 1.
- It is used only in rank-based or absolute-difference forms (§7.7). A different monotone map would change the PPLD scores but would not change the R+ tier.

### 4.3 Drug-to-Subclass table (fixed)

These tokens exist in DB 2026-10-29.1 (`fam.tsv` subclass field, `AMRProt.fa` header field 8 = allele Subclass, and `AMRProt-mutation.tsv` for Kp and Sa). The DB has **no `CEPHAMYCIN` and no `PIPERACILLIN`/inhibitor token** (checked: the only inhibitor-combination token in `AMRProt.fa` is `CEFEPIME-TANIBORBACTAM`). AmpC enzymes and ESBLs both carry `CEPHALOSPORIN`, so the three β-lactam rows below use **catalogue family lists** (§4.3.1) in addition to tokens (resolves O4).

| Pair | Token set T(d) | Status | Notes (Subclass values seen in the partial snapshot; no phenotype join) |
|---|---|---|---|
| Kp amikacin | `AMIKACIN` | verified (schema) | Hits: `AMIKACIN/KANAMYCIN/TOBRAMYCIN` (aac(6')-Ib), `AMIKACIN/KANAMYCIN/QUINOLONE/TOBRAMYCIN` (aac(6')-Ib-cr5), `AMIKACIN/KANAMYCIN` (aph(3')-VI), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. Generic `AMINOGLYCOSIDE` (rmt*) not counted (O3); §4.4 guard applies. AMRFinderPlus labels armA as `GENTAMICIN` in this output, so armA does not count for amikacin. The schema is followed, not overridden. |
| Kp gentamicin | `GENTAMICIN` | verified (schema) | Hits: `GENTAMICIN` (aac(3)-II*, armA), `APRAMYCIN/GENTAMICIN/TOBRAMYCIN` (aac(3)-IVa), `GENTAMICIN/KANAMYCIN/TOBRAMYCIN` (ant(2'')-Ia), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. Generic `AMINOGLYCOSIDE` per O3. |
| Kp tobramycin | `TOBRAMYCIN` | verified (schema) | Hits: every Subclass containing `TOBRAMYCIN` above. Generic `AMINOGLYCOSIDE` per O3. |
| Kp cefepime | match = token `CARBAPENEM` ∪ (token `CEPHALOSPORIN` **and not** in F_AmpC ∪ F_OXA1) | **unverified mapping** (catalogue-only lookup; drug rationale from Neon round 1, not checked against a primary source) | Excludes AmpC families and the OXA-1 family. `CEFIDEROCOL`-only (cirA) and generic `BETA-LACTAM` are excluded. Allele-level Subclass decides SHV/TEM: e.g. blaSHV-12 (`CEFIDEROCOL/CEPHALOSPORIN`) matches; blaSHV-1, blaTEM-1 (`BETA-LACTAM`) do not. |
| Kp cefoxitin | match = token `CARBAPENEM` ∪ F_AmpC | **unverified mapping** (as above) | No `CEPHAMYCIN` token. Class A ESBLs (`CEPHALOSPORIN` without AmpC family) are not matched. Kp symbols in F_AmpC seen in the snapshot: blaCMY-2, blaCMY-4, blaCMY-6, blaDHA, blaFOX-5. |
| Kp imipenem | `CARBAPENEM` | verified (schema) | Includes porin ompK35/ompK36 POINT and POINT_DISRUPT rows, which AMRFinderPlus itself assigns `CARBAPENEM`. |
| Kp meropenem | `CARBAPENEM` | verified (schema) | As imipenem. |
| Kp piperacillin-tazobactam | match = token `CARBAPENEM` ∪ F_AmpC ∪ F_OXA1 ∪ F_OXA2 ∪ F_OXA10 ∪ IR_TEM/SHV | **unverified mapping** (as above) | No piperacillin or inhibitor token. blaCTX-M family is not matched unless another rule matches the same genome. TEM-1/SHV-1 are not matched. Snapshot Kp symbols in these lists: OXA-1/2/10 family 1 symbol each; IR_TEM/SHV: blaSHV-52 only. |
| Kp tetracycline | `TETRACYCLINE` | verified (schema) | Hits: tet(A), tet(B), tet(D); ramR loss-of-function (`CHLORAMPHENICOL/FLUOROQUINOLONE/TEMOCILLIN/TETRACYCLINE/TIGECYCLINE`). Exact token only: `TIGECYCLINE`-only rows (ramR_A19V, rpsJ, oqxAB) are excluded. `DOXYCYCLINE` and `MINOCYCLINE` tokens exist in the DB but were not seen in Kp output, and are excluded. |
| Sa ciprofloxacin | `QUINOLONE`, `FLUOROQUINOLONE` | verified (schema) | Hits: QRDR POINT rows gyrA_S84L/A, parC_S80F/Y, parC_E84K/G, parE_P451S/D432N, etc. gyrB_R143I is `AMINOCOUMARIN` and is excluded. Efflux (norA) is not in core output, so absence is not evidence of susceptibility (§4.4). |
| Sa erythromycin | `ERYTHROMYCIN` | verified (schema) | Hits: erm(A), erm(B), erm(C), msr(A), mph(C). Excluded: lnu(*), vga(A), lsa(E) (`LINCOSAMIDE`, `LINCOSAMIDE/STREPTOGRAMIN`). `PARTIAL_CONTIG_ENDX` erm(C) rows count as present (§3.2 rule 4, O8). Generic `MACROLIDE` rows trigger the §4.4 U? guard; none seen in the Sa snapshot (the DB's generic-`MACROLIDE` families are erm(F), erm(U), erm(Z), mef(J) and others; the Sa 23S rows in `AMR_DNA-Staphylococcus_aureus.tsv` are `LINEZOLID`, not macrolide). |

#### 4.3.1 Catalogue family lists (fixed; zero phenotype join)

Family of a kept row, resolved in this order: (1) `Element symbol` equals an allele (field 4) in `AMRProt.fa` → that header's family node (field 5); (2) `Element symbol` is a `fam.tsv` `node_id`; (3) the text before the first `_` is a `fam.tsv` `node_id` (e.g. `blaSHV_C-112A` → `blaSHV`); otherwise the row is unmapped, logged, and belongs to no list. A row is in list F if F's root node is the row's family node or any `fam.tsv` ancestor of it (walk `parent_node_id`).

| List | Definition (DB 2026-10-29.1) |
|---|---|
| F_AmpC | `fam.tsv` subtree rooted at `bla-C` (class C β-lactamases; 60 descendant nodes, incl. blaCMY, blaDHA, blaFOX, blaACT, blaMIR, blaMOX, blaACC, blaLAT, blaCMY-FOX, CMY2-MIR-ACT-EC, blaPDC, blaCMH). `blaBIL`, which Neon listed, is not a node in this DB. |
| F_OXA1, F_OXA2, F_OXA10 | subtrees rooted at `blaOXA-1_fam`, `blaOXA-2_fam`, `blaOXA-10_fam` |
| IR_TEM/SHV | alleles in `AMRProt.fa` whose family chain contains `blaTEM` or `blaSHV` and whose product name (field 10) contains `inhibitor-resistant` (60 alleles in this DB) |
| G_rmt | subtrees rooted at `rmt` (rmtA–rmtI and armA) and `npmA_gen` (npmA, npmB, npmC); used only by the §4.4 guard |

The exact node and allele lists are written to `v6/catalogue_lists.tsv` by a script that reads only `fam.tsv` and `AMRProt.fa`. That file and its sha256 go in the lock record.

The table and the lists must not be edited after any screen number on AMRFinderPlus features exists. If an unverified row is changed before lock, the change is logged in the lock record.

### 4.4 Three-state catalogue K(x) for LICA (v5.1 C2 main rule, operationalised)

- **R+** if c_d(x) ≥ 1.
- **N** if c_d(x) = 0 **and** d is in the N-eligible set. This is v5.1 C2's "the run screened the drug's known loci", set to the gene-acquisition-dominated drugs that v5.1 already named, intersected with the screenable pairs: **Kp amikacin, gentamicin, tobramycin, tetracycline; Sa erythromycin.**
- **Class-generic guard (new in r2).** For an N-eligible drug, a genome with c_d(x) = 0 is **U?, not N**, if it has any kept row (i) whose Subclass tokens include the drug's class-generic token (`AMINOGLYCOSIDE` for the three Kp aminoglycosides, `MACROLIDE` for Sa erythromycin), or (ii) for Kp amikacin and tobramycin, in list G_rmt (this catches armA, whose token is `GENTAMICIN`). For Kp gentamicin, armA already gives c ≥ 1. The guard uses catalogue fields only and never changes c_d or q_d.
- **U?** otherwise. That covers every Kp β-lactam and carbapenem, and Sa ciprofloxacin, where porin, expression or efflux changes are not fully covered by the core catalogue. U? is never treated as neutral.
- **Sa ciprofloxacin (resolves O5):** c = 0 is **U?** (unknown), never N.
- LICA's π_K (source P(R | tier), `alloop._catalogue_pi`) and its handling of U? are unchanged. The existing rule, now written down: π_K = the unweighted R fraction among L0 genomes in tier K; an empty tier gets π_K = 0.5; no other smoothing. The L0 count per tier is logged per cell.

### 4.5 Reported, not gated

The catalogue-only AUROC of q_d on T′ is reported descriptively per cell after the evaluation. It is never used to choose pairs, tokens or arms.

## 5. Headroom screen (replaces v5.1 §3 items 2–3; gate thresholds unchanged)

### 5.1 Seeds

- Screen seeds: **101, 103, 107, 109, 113**.
- **Permanently retired: 11, 23, 37, 53, 71.** They are never used again in v6.0 for any screen, evaluation or tuning.
- Not used, to avoid confusion with `config.CONFIRMATORY_SEEDS`: 97, 131, 151, 173. Seed 113 is in that list but was never run there, so it is used here as a screen seed only.

### 5.2 Split inside the pool only (never T′)

For screen seed s, pair p and held-out clade c, where c ranges over **exactly the clades that §6 would evaluate** (the 3 largest eligible verified clades, or 2 if only 2 are eligible). This replaces v5.1's "up to 4", so a pair cannot pass on a clade that is never evaluated:

1. Outer split: v5.1 C4 `grouped_split` of clade c with seed `zlib.crc32(f"v6-split|{species}|{drug}|{clade}|{s}".encode())` gives U′(s) and T′(s). **No T′(s) row is scored, predicted or used in any way in the screen.**
2. Inner split: the same v5.1 C4 constrained grouped split applied to U′(s) alone, with seed `zlib.crc32(f"v6-inner|{species}|{drug}|{clade}|{s}".encode())` (fixed-hash). Single-linkage clusters are recomputed within U′(s), with test fraction 0.27–0.33 of |U′| and |π_inner-val − π_U′| ≤ 0.05. This gives U′_a (inner pool) and U′_b (inner validation). Only pool labels enter this prevalence check.
3. Zero-shot: the v5.1 learner, i.e. the full evaluation committee `lgal.committee.Committee` (5 stratified-bootstrap LightGBMs + 1 L2-logit, as `lgal/screen.py`), fitted on L0, scored on U′_b, giving AUROC and nAUPRC.
4. Augmented oracle: the v5.1 learner fitted on L0 ∪ U′_a, with U′_a weighted as target (W = min(n_S/100, 10)) and weighted χ² refit, scored on U′_b.
5. Augmented gap = augmented nAUPRC − zero-shot nAUPRC, on U′_b.
6. The within-clade oracle (U′_a → U′_b) is reported, not gated (as v5.1).
7. C4 fallback (unchanged, as `lgal/split.py`): if none of the 500 draws meets both constraints, the draw minimising |n_test/n − 0.30|/0.03 + |Δπ|/0.05 is used and flagged. Fallback counts are reported per (pair, clade, seed), for outer and inner splits separately.
8. The split-seed formulas in items 1–2 are the same templates as §6, with s a screen seed here and an evaluation seed there.

### 5.3 Gate (thresholds unchanged)

- Per seed: the median over clades of zero-shot AUROC, zero-shot nAUPRC and augmented gap.
- Per pair: the median of each across the 5 screen seeds.
- **Pass** if the 5-seed median zero-shot AUROC is in **[0.58, 0.88]**, the 5-seed median zero-shot nAUPRC is in **[0.15, 0.85]**, and the 5-seed median augmented gap is **≥ 0.10**.
- **The 0.88 cap is not raised.**

### 5.4 Stop rule

- **If fewer than 3 pairs pass, v6.0 closes as a null. No AL evaluation is run, and that is the reported result.**
- If 3 or more pass, the evaluation pairs are the passing pairs ranked by 5-seed median augmented gap (ties go to larger labelled n), **up to 4 pairs** in total. This replaces v5.1's "at most 2 per species", which could not satisfy a 3-pair stop rule when most candidates are Kp. The cap of 4 is set by compute (§8.4; resolves O2). A 4-Kp / 0-Sa selection is allowed; with equal weight per pair (§8.1) it is reported as a Kp-only result.

### 5.5 Disclosure

Screen pools U′(s) overlap genomes that will later be in evaluation test sets T′(e), because each clade is reused. The screen never scores T′(s), but it does see labels of genomes that become evaluation test genomes. This is the v5.1 §4 development/confirmatory overlap. It is resolved by §0: all v6.0 source-LOCO runs are development runs, fixed in advance.

## 6. Evaluation design (replaces the v5.1 5-seed pilot)

- Cells: (pair, held-out clade) for each evaluation pair, using the 3 largest eligible verified clades (2 if only 2 are eligible, e.g. Sa ciprofloxacin). L0 = all other verified clades (v5.1 §3 item 4), including any verified clade that exceeded the 10% missingness cap, using only its validly annotated genomes (§3.1).
- Split, learner, filter refit, w_cap, committee and LightGBM settings: v5.1, unchanged, except the split seed.
- **Split seed salted by cell (new in r2; formulas unified in r3).** For any seed s, which may be a screen seed or an evaluation seed, the outer `grouped_split` seed for (pair, clade, s) is `zlib.crc32(f"v6-split|{species}|{drug}|{clade}|{s}".encode())`. The inner screen split uses `zlib.crc32(f"v6-inner|{species}|{drug}|{clade}|{s}".encode())`. Kp drugs on the same clade no longer reuse the same draws. All arms in a cell still share one split per seed.
- Preprocessing: catalogue, pangenome and SNP features are binary and are not scaled. `lgal/committee.py` has no scaler; the L2-logit and LightGBMs are fitted on L0 ∪ A_r only. Any preprocessor added later must be fitted on L0 ∪ A_r only, never on U′ \ A_r or T′.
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

- Pool genomes are sorted by `genome_id` before D and the linkage are computed, so ties do not depend on row order.
- Strata: average-linkage hierarchical clustering of the **round-0 pool-only distance matrix D** (`distances.pool_distance` on the round-0 L0-fitted SNP selection; T′ excluded; the same D as LICA and TypiClust-Phylo), cut into **k = 10** clusters (`fcluster(..., t=10, criterion="maxclust")`). If ties make `fcluster` return fewer than 10 clusters, the returned clusters are used as they are. Strata are fixed for all rounds. Reported per cell-seed: the number of strata and the effective number exp(H) of the stratum-size distribution, so a collapse of B1s towards B1 is visible.
- Why this choice: the pool is a single held-out clade, so a clade-level stratum would be trivial. The v5.1 split clusters at the 5th-percentile cutoff are mostly tiny, and a batch of 10 spread over them is near-uniform random. k = 10 equals the batch size, so one round can touch every stratum. It uses no labels.
- Allocation per round: let n_g be the unlabelled count in stratum g. The quota for the batch of b = 10 is proportional to n_g, by the largest-remainder (Hamilton) method, with remainder ties broken by the arm RNG. Draw uniformly without replacement within each stratum. If a stratum runs out, its shortfall is reallocated by the same rule over the non-empty strata.
- RNG: `default_rng(seed*97 + zlib.crc32(b"B1s_stratrandom") % 1000)` (v5.1 C7 scheme), created once per (cell, seed, arm) and persistent across rounds 1–5 (as `alloop.py` line 58). Checked: for the 7 arm names (`B0_source`, `B1_random`, `B3_margin`, `B6_typiclust`, `LICA_v5`, `B1s_stratrandom`, `PPLD`) and seeds 2001–2060, the 420 seed values are all distinct. The code asserts this at start-up.

### 7.7 PPLD (novelty candidate) and its overlap with LICA

**How LICA's existing catalogue term works (`lgal/alloop.py::_lica_select`):**
- The node weight is a = (1 − γ)·ũ + γ·d̃ + ε0, with γ = 0.5 and ε0 = 0.05.
- ũ is EPIG, rank-normalised (zero in round 0).
- For graded genomes (K ∈ {R+, N}), d̃ is the rank-normalised |p̄(x) − π_K|. π_K is the source-label rate P(R | tier). For U? genomes, d̃ = ũ.
- a feeds a facility-location objective Σ_j a_j max_{i∈S∪A} sim_ij over the pool, maximised by CELF. That objective already favours representative points in dense, uncovered regions of the pool.

**What PPLD would be:**
- Score: s(x) = δ(x) × f_{g(x)}, with δ(x) = |p̄_r(x) − q_d(x)| if K(x) ∈ {R+, N}, and δ(x) = 2·min(p̄_r(x), 1 − p̄_r(x)) (model uncertainty) if K(x) = U?. So PPLD never reads c = 0 on a U? drug as q = 0 (expected susceptible); U? is never neutral.
- p̄_r is the 6-member committee mean at round r. q_d is the frozen §4.2 prior. f_g = n_g / Σ_h n_h is the unlabelled fraction of x's B1s stratum.
- Select the batch greedily by s: after each pick x*, decrement n_{g(x*)} by 1 and recompute f_h = n_h / Σ_j n_j for every stratum h; ties are broken by the arm RNG. Round 0 uses the round-0 committee.
- Known limitation, not fixed: q_d is frozen, so on R+ or N genomes where the model confidently disagrees with the prior, δ stays high across rounds. This is reported (fraction of PPLD picks with p̄_r ∉ [0.1, 0.9]); PPLD is exploratory only (O9).

**Overlap verdict: substantial.**
- PPLD's core signal, disagreement between the model and a catalogue prior, is already LICA's d̃ term. LICA's facility location already does the job of the clade/stratum-frequency multiplier.
- PPLD differs in these ways:
  - The prior is a count-graded, label-free q instead of a source-calibrated 2-tier π_K.
  - On U? genomes, PPLD uses model uncertainty 2·min(p̄_r, 1 − p̄_r) in place of LICA's substitution of EPIG for d̃. PPLD does not treat c = 0 on a U? drug as q = 0.
  - It has no EPIG.
  - It uses an explicit stratum-frequency weight instead of facility location.
- PPLD is best described as a **simplified variant or ablation of LICA's catalogue-disagreement term, not a new method in kind**. Literature novelty of this variant has not been checked and is **unverified**.
- It is pre-registered as a separately named **exploratory** arm. It is not part of the primary or secondary development analyses, because adding it to the intersection-union family (§8.1) would change the primary hypothesis.

## 8. Statistics

### 8.1 Primary hypothesis (replaces v5.1's 2-hypothesis Holm family as primary)

- Baseline set 𝔅 = {B1, B1s, B3, B6}. B0 is excluded, because it is not an acquisition strategy. LICA vs B0 is reported descriptively.
- **Weighting (changed in r2): equal weight per pair.** For each evaluation seed s and baseline b: D_{s,b} = mean over evaluation pairs of [mean over that pair's cells of (AULC_LICA − AULC_b)] on the shared split. Equal weight per cell is a pre-registered sensitivity analysis.
- **Estimand (stated in r2).** The primary estimand is the **conditional split-average** Δ_b = E[D_b | the fixed clades, L0 and data], where the expectation is over the split, bootstrap and arm randomness indexed by the seed. Given the fixed data, D_{1,b}, …, D_{60,b} are independent and identically distributed, so the paired t-test across seeds is valid for this estimand. It does **not** support a claim about new clades, new genomes or other datasets. Reports must say "on these clades".
- **Primary success rule (exact; resolves O6).** Let D̄_b and SE_b = s_{D,b}/√60 be the mean and standard error of D_{s,b} over the 60 seeds, and t* = t_{0.95, 59} = 1.671. The primary claim is: "LICA statistically beats every baseline on these clades with an observed point-estimate gain of at least +0.02 AULC." That claim holds if and only if, **for every b ∈ 𝔅**:
  1. H0_b: Δ_b ≤ 0 is rejected by the one-sided paired t-test at α = 0.05, i.e. D̄_b / SE_b > t*; **and**
  2. D̄_b ≥ +0.02 (hard bar on the point estimate).
  Equivalently, min_b [D̄_b − max(0.02, t*·SE_b)] ≥ 0. This is an intersection–union test (IUT): level α without multiplicity adjustment, and the same as testing against whichever baseline is strongest without choosing it from data. The +0.02 bar is a point-estimate gate, not a shifted null (H0: Δ ≤ 0.02 is **not** tested). Outcome categories: "met" (all 8 conditions), "significant but below bar" (all four tests reject, some D̄_b < 0.02), "not met".
- Reported for every b: D̄_b, one-sided 95% CI lower bound, and both gate results.
- Sensitivity: one-sided Wilcoxon signed-rank test on the same D_{s,b}; and equal weight per cell.

### 8.1a Generalisation-corrected test (pre-registered secondary)

- Because the 60 seeds re-split the same finite clades, a claim beyond these clades needs a variance correction. Reported for every b: the **Nadeau–Bengio corrected resampled t-test** (Nadeau & Bengio, 2003, *Machine Learning* 52:239–281, doi:10.1023/A:1024068626366; checked 1 Dec 2026), variance factor (1/S + n_test/n_train) with n_test/n_train taken as the mean ratio |T′|/|U′| over cells (≈ 0.30/0.70 = 0.43 by design). Treating U′ as the "training" part is a heuristic adaptation, because the learner also trains on L0 and only up to 50 pool labels; this is stated in every report.
- It does not change the primary decision. Its power is low (§8.3): an honest failure here means "no evidence beyond these clades".

### 8.1b Clade consistency (pre-registered, reported with the primary)

- For each b, the number of cells with mean over seeds of (AULC_LICA − AULC_b) > 0, and the number of pairs with D̄_{pair,b} > 0.
- "Consistent" means positive in at least ⌈2k/3⌉ of the k cells and in a majority of pairs, for every b. The primary result is always reported together with this criterion. If it fails, the report says the pooled result may be driven by a minority of clades.

### 8.2 Secondary analyses

1. **Per-pair tests.** For each evaluation pair, the same IUT (test part only) with D computed over that pair's cells only. The pair-level IUT p-value is p_p = max_{b ∈ 𝔅} p_{p,b}. Holm–Bonferroni is applied across the P such p_p values, α = 0.05. The +0.02 bar is reported descriptively per pair.
2. v5.1's H1 (LICA vs random) and H2 (LICA vs margin) on the pooled D, Holm over the 2, reported for continuity.
3. **Label-efficiency endpoint.**
   - L = the smallest B ∈ {0, 10, …, 50} at which LICA's (or arm b's) nAUPRC on T′ reaches **90% of the full-pool nAUPRC** (nAUPRC, not raw AUPRC; resolves O6). Full-pool nAUPRC is the v5.1 augmented oracle trained on L0 ∪ all of U′(e), scored on T′(e), for the same cell and seed.
   - **Censored at 60** (one grid step above 50) if the target is not reached by B = 50. The per-seed mean difference is then a restricted mean on [0, 60].
   - Cell-seeds whose full-pool nAUPRC ≤ 0 are excluded and counted. A seed is dropped only if all its cells, across all pairs, are excluded; the count is reported.
   - Per seed, the mean is taken over pairs that have at least one non-excluded cell on that seed, and within each such pair over its non-excluded cells, of (L_LICA − L_b). A pair whose every cell is excluded on that seed is omitted from that seed's mean; this does not drop the seed. One-sided Wilcoxon signed-rank test (LICA needs fewer labels), Holm over the 4 baselines. The percentage of censored cell-seeds per arm is reported beside the test.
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
- **Before lock:** time 1 E. coli clade × 1 seed with the full v6.0 code (all 7 arms, per-round weighted χ² refit). E. coli is shakedown-only (v5.1 C1); no Kp or Sa label is read. If the projected 12-cell time exceeds the 40 h limit, the pair cap is lowered before lock, never S, and **never below 3** (the §5.4 stop rule). If the projected time for 9 cells (3 pairs) still exceeds 40 h, parallelism is adjusted or the wall-clock limit is raised before lock; the cap is not lowered below 3.
- Per-seed checkpointing. All 60 seeds are completed; the run is never stopped early at fewer seeds or after looking at results.

## 9. Unchanged from v5.1 (restated)

- Clades: only `clade_<k>` values are clades. `training`/`val` rows go to the audit table only. The clade verification rule (C3) is unchanged.
- Eligibility: ≥ 40 R, ≥ 40 S, n ≥ 215 (C3). This already covers Neon's "pool ≥ 100".
- Split: within-clade single-linkage at the 5th-percentile Hamming cutoff, whole clusters, n_test ∈ [0.27n, 0.33n], |π_test − π_clade| ≤ 0.05, 500 draws, fallback flagged (C4). One split per (cell, seed), shared by all arms.
- Filter: weighted χ² refit on L0 ∪ A_r every round; the pool distance kernel and σ are fixed at round 0 (C5).
- Weights: W = min(n_S/m0, w_cap), m0 = 100, **w_cap = 10.0** (C6).
- Committee: 5 stratified-bootstrap LightGBMs + 1 L2-logit, n_estimators 200, no early stopping. LightGBM defaults as PLAN_v5 §2.5.
- Fixed-hash seeding with `zlib.crc32`, never Python `hash()` (C7). r2 adds the per-cell split-seed salt (§6).
- LICA: γ = 0.50, ε0 = 0.05, EPIG on 5 LightGBM members (x* ≤ 300 from the unlabelled pool), facility location with CELF.
- U? is never neutral. Lineage-associated features are not suppressed. Predictive association is not called causation. No clinical-validation claim.
- Sealed outer labels stay closed until Freeze 1 and Dr. Singh's sign-off. The v5.1 §4 confirmatory-unit decision for the outer labels stays open; source-LOCO status is fixed by §0.

## 10. Resolved items O1–O9 (r3 defaults) and pre-lock checklist

| Item | r3 resolution | Where |
|---|---|---|
| O1 | Development status fixed in advance; no retroactive upgrade; confirmatory needs a fresh pre-registration | §0 |
| O2 | Cap of 4 evaluation pairs; S = 60 | §5.4, §8.3 |
| O3 | Generic `AMINOGLYCOSIDE` (rmt*, npm*) not counted in c_d; U? guard instead | §4.1, §4.4 |
| O4 | Catalogue-only family lists from `fam.tsv`/`AMRProt.fa`, written out | §4.3, §4.3.1 |
| O5 | Sa ciprofloxacin c = 0 is U? | §4.4 |
| O6 | +0.02 hard bar on the point estimate, plus one-sided test; honest MDE; nAUPRC for the 90% target | §8.1, §8.3 |
| O7 | ≤ 5% excluded per pair (denominator: labelled genomes in verified `clade_<k>` clades); ≤ 10% per clade (locked); over-cap clades ineligible as held-out only, retained in L0 | §3.1 |
| O8 | Partial contig-end hits count as present; no coverage floor | §3.2 |
| O9 | PPLD stays exploratory | §7.7 |

The per-clade missingness cap is **locked at 10%** in this draft. Still open: whether Dr. Singh signs the §0 development status before the screen (optional; the status is fixed either way).

**Pre-lock checklist (lock is blocked until all hold):**
1. All v6.0 code written in `lgal`: AMRFinderPlus parser with the §3.1 validity rule and §3.2 whitelist, POINT_DISRUPT collapse, §4.3.1 list builder, §4.4 guard, inner screen split, per-cell split salt, B1s, PPLD, IUT and §8.1a statistics.
2. Unit tests pass: no T′ index reaches feature selection, distances, σ, strata, π_K, EPIG, PPLD or facility location; header-only TSVs give all-zero vectors; POINT_DISRUPT collapse; genome_id sorting before linkage; RNG seed values distinct.
3. E. coli 1-clade × 1-seed shakedown run and timed (§8.4).
4. `v6/catalogue_lists.tsv` written and hashed.
5. The final `lgal` commit SHA, this file's sha256 and the list file's sha256 recorded in `PLAN_v6.0.lock`, with the user's approval.
6. Once `fetch_annotate.sh` finishes, and **before lock**, re-run the schema-only dry-run parse (`r3_work/dryrun_schema.py`; zero phenotype join) on every Kp and Sa TSV, and record the report hash in the lock record. The run must show: (i) every TSV's first line equals `AMRFINDER_TSV_HEADER` and every data row has 23 fields; (ii) zero `POINT_DISRUPT` prefix-assertion failures; (iii) every §4.3.1-unmapped core-AMR symbol inspected, with none belonging to `F_AmpC`, `F_OXA1/2/10`, `IR_TEM/SHV` or `G_rmt`. A partial run on 1 Dec 2026 23:39 IST (1,012/2,259 Kp TSVs, all 1,617 Sa TSVs; annotation still running) already met (i)–(iii): 0 bad headers, 0 POINT_DISRUPT failures, 196 unmapped symbols (7,760 rows), mostly point-mutation symbols such as `gyrA_S84L` that are not `fam.tsv` nodes (expected; they match drugs by the TSV `Subclass` token, not by the family lists), and 0 of those symbols in the locked lists. That partial result does not replace the finished-set run.

## 11. Deviation log

After lock, deviations go to `v6/DEVIATIONS.md` and are never edited into this file.
