## 4. Zero-shot catalogue prior (new; written from schema and catalogue only)

### 4.1 Matching rule [r2]

- For each kept row, split `Subclass` on `/` and trim whitespace. A row **matches** drug d if any resulting token is in d's token set T(d), or if its catalogue family is in d's family set F(d) (§4.3). Token comparison is exact, whole-token and case-sensitive.
- **Catalogue family of a row [r2].** For a `Subtype == "AMR"` row, the family is field 5 of the `AMRProt.fa` header whose accession equals the row's `Closest reference accession`, followed up the `fam.tsv` `parent_node_id` chain. Snapshot check: this resolves 1,646 of 1,646 Kp core β-lactam rows that pass §3.2, with 0 unresolved. If an accession is not found, the row matches by tokens only and the miss is logged.
- Hyphenated combination tokens such as `CEFEPIME-TANIBORBACTAM` or `CEFTAZIDIME-AVIBACTAM` are not equal to `CEFEPIME` and do not match.
- The `Class` column is **never** used. For example, oqxAB has Class `NITROFURAN/PHENICOL/QUINOLONE/TETRACYCLINE` but Subclass `NITROFURANTOIN/PHENICOL/QUINOLONE/TIGECYCLINE`, so it does not match tetracycline.
- **Class-generic Subclass tokens are not counted [O3].** These are tokens equal to the class name: `BETA-LACTAM`, `AMINOGLYCOSIDE`, `MACROLIDE`, `LINCOSAMIDE`, `PHENICOL`, `EFFLUX`. Generic `BETA-LACTAM` is never mapped to carbapenems or cephalosporins. Generic `AMINOGLYCOSIDE` rows (for example rmtC, rmtF1, rmtG, the 16S rRNA methyltransferases) do **not** add to c_d. They are **not** treated as absent either: §4.4 rule G sends such genomes to U?, never to N.
- c_d(x) = number of **distinct feature units** (§3.3) in genome x that match d.

### 4.2 Monotone map (fixed, not fitted)

**q_d(x) = 1 − 2^(−c_d(x))**, so c = 0, 1, 2, 3 gives q = 0, 0.5, 0.75, 0.875.

Justification, stated before any number:
- It is strictly increasing, bounded in [0, 1), and has no free parameter. Nothing is fitted on any label.
- One determinant gives 0.5, not near 1, because a single catalogued element is not always expressed or sufficient, and many elements here are regulators or low-level mechanisms. Each further independent determinant halves the remaining distance to 1.
- It is used only in rank-based or absolute-difference forms (§7.7). A different monotone map would change the PPLD scores but would not change the R+ tier.


### 4.3 Drug-to-catalogue table (fixed) [r2: O4 family lists written out]

These tokens exist in DB 2026-10-29.1 (`fam.tsv` subclass field, `AMRProt.fa` headers, and `AMRProt-mutation.tsv` for Kp and Sa). The DB has **no `CEPHAMYCIN` and no `PIPERACILLIN`/inhibitor token**. In `fam.tsv`, class C (AmpC) families and ESBL families both carry `CEPHALOSPORIN`, so tokens alone cannot separate them. For the three Kp β-lactams without a drug token, r2 uses **catalogue-only family sets** (O4). They are built from `fam.tsv` hierarchy and `AMRProt.fa` header text only, with no phenotype join.

**Family sets (DB 2026-10-29.1).** "Under node N" means N is in the row's `fam.tsv` ancestor chain (§4.1).

- **C (class C β-lactamases):** every row whose family is under `bla-C`. In this DB that is 60 nodes: CMY2-MIR-ACT-EC, ampC_Asob, ampC_Ecan, ampC_Kaer, ampC_Sliq, ampC_Sliq-1, ampC_Yent, blaACC, blaACES, blaACT, blaADC, blaADC-8_fam, blaAKO, blaAMZ, blaAQU, blaASDC, blaAVDC, blaBUT, blaCDA, blaCFE, blaCHC, blaCMA, blaCMH, blaCMY, blaCMY-FOX, blaCSA, blaCrA, blaDHA, blaE, blaEC, blaELC, blaFOX, blaIDC, blaLAQ, blaLAT, blaLHK, blaLRA-10_fam, blaLRA-13, blaLRA-18_fam, blaMCA, blaMIR, blaMOX, blaOCH, blaPAC, blaPAVC, blaPDC, blaPDC_gen, blaPDC_var, blaPNC, blaPRC, blaPSZ, blaRHO, blaRSC1, blaSFDC, blaSRT, blaTRU, blaYOC, blaYRC, cepH, cepS. (`blaBIL`, named in the round-1 review, is not a node in this DB.) Snapshot Kp hits passing §3.2: blaCMY 8 rows, blaFOX 1 row; one blaDHA row is `PARTIALX` and is dropped.
- **A-CEPH (class A with a cephalosporin token):** every row whose family is under `bla-A` **and** whose Subclass has the token `CEPHALOSPORIN`. This includes blaCTX-M, and the blaSHV, blaTEM, blaGES, blaPER and blaVEB alleles whose own Subclass carries `CEPHALOSPORIN` (for example blaSHV-12 has `CEFIDEROCOL/CEPHALOSPORIN`). Allele-level Subclass comes from the output row, which matches the `AMRProt.fa` header.
- **D-OXA (named class D families):** rows whose family is `blaOXA-1_fam`, `blaOXA-2_fam` or `blaOXA-10_fam`.
- **IR (inhibitor-resistant TEM/SHV alleles):** rows whose `Element symbol` is one of the 60 blaTEM/blaSHV alleles whose `AMRProt.fa` protein name contains `inhibitor-resistant`: blaSHV-49, -52, -56, -72, -73, -84, -92, -97, -107, -132, -203, -231, -233, -234, -238, -239, -240, -241, -242; blaTEM-30, -31, -32, -33, -34, -35, -36, -37, -39, -40, -45, -51, -54, -67, -68, -76, -77, -78, -79, -80, -81, -82, -83, -84, -103, -109, -121, -122, -125, -129, -145, -151, -152, -154, -158, -159, -160, -178, -182, -185, -263. (`fam.tsv` itself has no inhibitor annotation; this text exists only in `AMRProt.fa` headers.)

**Biological rationale: unverified.** Which family class goes with which drug follows the author's and the round-1 reviewer's understanding (AmpC for cefoxitin; ESBLs and not AmpC or OXA-1 for cefepime; AmpC, OXA-1/2/10 and inhibitor-resistant TEM/SHV, and not classic ESBLs, for piperacillin-tazobactam). It has **not** been checked against a source in this plan and is marked **unverified**. These sets only form the zero-shot prior and the K tiers. All three drugs stay U? at c = 0 (§4.4), so an unlisted determinant is never read as susceptibility.

| Pair | Token set T(d) | Family set F(d) | Status | Notes (schema only; no phenotype join) |
|---|---|---|---|---|
| Kp amikacin | `AMIKACIN` | — | verified (schema) | Hits: `AMIKACIN/KANAMYCIN/TOBRAMYCIN` (aac(6')-Ib), `AMIKACIN/KANAMYCIN/QUINOLONE/TOBRAMYCIN` (aac(6')-Ib-cr5), `AMIKACIN/KANAMYCIN` (aph(3')-VI), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. armA carries `GENTAMICIN` in `fam.tsv`, so it does not count for amikacin, but rule G (§4.4) sends armA carriers with c = 0 to U?. |
| Kp gentamicin | `GENTAMICIN` | — | verified (schema) | Hits: `GENTAMICIN` (aac(3)-II*, armA), `APRAMYCIN/GENTAMICIN/TOBRAMYCIN` (aac(3)-IVa), `GENTAMICIN/KANAMYCIN/TOBRAMYCIN` (ant(2'')-Ia), `AMIKACIN/GENTAMICIN/KANAMYCIN/TOBRAMYCIN`. Generic `AMINOGLYCOSIDE`: rule G. |
| Kp tobramycin | `TOBRAMYCIN` | — | verified (schema) | Hits: every Subclass containing `TOBRAMYCIN` above. Generic `AMINOGLYCOSIDE` and armA: rule G. |
| Kp cefepime | `CARBAPENEM` | A-CEPH | catalogue-only, **rationale unverified** | Excludes C, D-OXA and generic `BETA-LACTAM`. `CEFIDEROCOL`-only (cirA) rows are excluded. |
| Kp cefoxitin | `CARBAPENEM` | C | catalogue-only, **rationale unverified** | Excludes A-CEPH (ESBLs) and D-OXA. |
| Kp imipenem | `CARBAPENEM` | — | verified (schema) | Includes porin ompK35/ompK36 POINT and POINT_DISRUPT rows, which AMRFinderPlus itself assigns `CARBAPENEM`. |
| Kp meropenem | `CARBAPENEM` | — | verified (schema) | As imipenem. |
| Kp piperacillin-tazobactam | `CARBAPENEM` | C ∪ D-OXA ∪ IR | catalogue-only, **rationale unverified** | Excludes A-CEPH rows that are not IR (for example blaCTX-M) and generic `BETA-LACTAM` rows that are not IR (TEM-1, SHV-1). |
| Kp tetracycline | `TETRACYCLINE` | — | verified (schema) | Hits: tet(A), tet(B), tet(D); ramR loss-of-function (`CHLORAMPHENICOL/FLUOROQUINOLONE/TEMOCILLIN/TETRACYCLINE/TIGECYCLINE`). Exact token only: `TIGECYCLINE`-only rows (ramR_A19V, rpsJ, oqxAB) are excluded. `DOXYCYCLINE` and `MINOCYCLINE` tokens exist in the DB but were not seen in Kp output, and are excluded. |
| Sa ciprofloxacin | `QUINOLONE`, `FLUOROQUINOLONE` | — | verified (schema) | Hits: QRDR POINT rows gyrA_S84L/A, parC_S80F/Y, parC_E84K/G, parE_P451S/D432N, etc. gyrB_R143I is `AMINOCOUMARIN` and is excluded. Efflux (norA) is not in core output, so absence is not evidence of susceptibility (§4.4, O5). |
| Sa erythromycin | `ERYTHROMYCIN` | — | verified (schema) | Hits: erm(A), erm(B), erm(C), msr(A), mph(C); erm(T) and mef(A) also carry `ERYTHROMYCIN` in `fam.tsv`. Excluded: lnu(*), vga(A), lsa(E) (`LINCOSAMIDE`, `LINCOSAMIDE/STREPTOGRAMIN`). erm(C) `PARTIAL_CONTIG_ENDX` rows now count as present (§3.2, O8). Snapshot: no Sa core row has a generic `MACROLIDE` Subclass, and the Sa 23S point mutations in this DB are all `LINEZOLID`. Rule G still covers generic `MACROLIDE`. |

Snapshot genomes with c ≥ 1 under these rules (no labels, partial snapshot of about 650 Kp files at 18:10 IST): cefoxitin 420, cefepime 541, piperacillin-tazobactam 507. These are schema counts, not results.

The table and the family sets must not be edited after any screen number on AMRFinderPlus features exists. Any change before lock is logged in the lock record.

### 4.4 Three-state catalogue K(x) for LICA (v5.1 C2 main rule, operationalised) [r2]

- **R+** if c_d(x) ≥ 1.
- **N** if c_d(x) = 0, d is in the N-eligible set, **and rule G does not apply**. The N-eligible set is the gene-acquisition-dominated drugs that v5.1 already named, intersected with the screenable pairs: **Kp amikacin, gentamicin, tobramycin, tetracycline; Sa erythromycin.**
- **Rule G (generic-guard) [r2, O3].** For an N-eligible drug with c_d(x) = 0, K(x) = **U?** (not N) if genome x has any kept row that is either (a) a generic class token of that drug's class (`AMINOGLYCOSIDE` for Kp amikacin/gentamicin/tobramycin; `MACROLIDE` for Sa erythromycin), or (b) for the Kp aminoglycosides, a family under the `fam.tsv` nodes `rmt` (armA, fmrO, grm, kmr, rmtA–rmtI, sgm) or `npmA_gen` (kamB, kamC, npmA, npmB, npmC, warA). Snapshot effect (650–685 Kp files as the snapshot grew, no labels; same result with and without the armA clause): rule G moves 4 genomes for amikacin, 2 for tobramycin and 1 for gentamicin from N to U?.
- **U?** otherwise. That covers every Kp β-lactam and carbapenem, and Sa ciprofloxacin [O5: U?, not N, because norA/norB/norC/mepA efflux changes are not in core output]. U? is never treated as neutral.
- LICA's π_K (source P(R | tier), `alloop._catalogue_pi`) and its handling of U? are unchanged, except for the sparse-tier rule in §9.

### 4.5 Reported, not gated

The catalogue-only AUROC of q_d on T′ is reported descriptively per cell after the evaluation. It is never used to choose pairs, tokens or arms.

## 5. Headroom screen (replaces v5.1 §3 items 2–3; gate thresholds unchanged)

### 5.1 Seeds

- Screen seeds: **101, 103, 107, 109, 113**.
- **Permanently retired: 11, 23, 37, 53, 71.** They are never used again in v6.0 for any screen, evaluation or tuning.
- Not used, to avoid confusion with `config.CONFIRMATORY_SEEDS`: 97, 131, 151, 173. Seed 113 is in that list but was never run there, so it is used here as a screen seed only.

