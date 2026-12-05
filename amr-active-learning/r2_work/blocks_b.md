## 3. Features and catalogue from AMRFinderPlus (replaces v5.1 C2 fallback proxy and the protected block)

### 3.1 Source and valid annotation [r2]

- AMRFinderPlus **4.2.7**, database **2026-10-29.1** (`amrfinder_db/latest` → `2026-10-29.1`; the logs read "Software version: 4.2.7, Database version: 2026-10-29.1").
- Run as `amrfinder -n <assembly> --organism {Klebsiella_pneumoniae|Staphylococcus_aureus} --plus` (`v51/fetch_annotate.sh`). Outputs go to `pilot_v51/amrfinder/tsv/{kp|sa}_<genome_id>.tsv`.
- Real output has these columns: `Element symbol`, `Scope`, `Type`, `Subtype`, `Class`, `Subclass`, `Method`, `% Coverage of reference`, `Closest reference accession`, and others.
- **Valid annotation.** A genome is annotated if and only if (1) its assembly FASTA is non-empty, (2) `amrfinder` exited with status 0, and (3) the final `.tsv` (not `.tsv.tmp`) exists and its first line is the standard AMRFinderPlus header. A valid TSV with **zero data rows**, or with no row that passes §3.2, is **kept** as an all-zero feature vector. It is never treated as missing. (Snapshot check: `kp_1328385.3.tsv` is header-only, and 19 Sa files have rows but no core AMR row.)
- **Missing annotation.** Any genome that fails (1)–(3) when annotation finishes. Before any screen number is computed:
  1. Failed genomes may be re-annotated **once** with the same command and DB. No label is read to decide this.
  2. Caps [O7]: missing ≤ **5%** of the pair's genomes **and** ≤ **5%** of each clade's genomes (held-out candidates and L0 clades alike).
  3. If a clade exceeds its cap, that clade is removed from the pair (as an L0 clade or held-out candidate) and logged. If the pair exceeds its cap, the pair is dropped before the screen and logged.
  4. Remaining missing genomes are excluded from every analysis. C3 eligibility (≥ 40 R, ≥ 40 S, n ≥ 215) is then re-checked per clade, and the 3 largest eligible verified clades are re-determined (§5.2, §6).
  5. Informative-missingness audit (reported, not gated): per clade, the counts of R and S among excluded and included genomes. Source-LOCO labels only; sealed outer labels are never read.
- The v5.1 C2 qualification rule (real calls for 100% of analysed genomes) is then met by construction.

### 3.2 Row filter (fixed) [r2: Method whitelist; O8]

Keep a row only if every condition holds:

1. `Type == "AMR"` (drops STRESS and VIRULENCE).
2. `Scope == "core"` (drops every `plus` row, including plus-scope AMR).
3. **Method whitelist** by `Subtype`:
   - `Subtype == "AMR"`: `Method ∈ {ALLELEX, EXACTX, BLASTX, ALLELEN, EXACTN, BLASTN, PARTIAL_CONTIG_ENDX, PARTIAL_CONTIG_ENDN}`.
   - `Subtype ∈ {"POINT", "POINT_DISRUPT"}`: `Method ∈ {POINTX, POINTN}`.
   - Every other Method (including `INTERNAL_STOP`, `PARTIALX`, `PARTIALN`, `HMM`) is **dropped**. Such rows count as **absent**.
4. `PARTIAL_CONTIG_END*` rows count as **present [O8]** only if `% Coverage of reference ≥ 50`. Snapshot check: all 144 such rows (77 Kp, 67 Sa) have coverage ≥ 50 (minimum 50.00 Kp, 50.43 Sa), so this floor removes no row in the snapshot. It is fixed now so that it cannot be tuned later.

Snapshot check of the Methods actually present in core AMR rows (no labels): Kp and Sa show only `ALLELEX`, `EXACTX`, `BLASTX`, `INTERNAL_STOP`, `PARTIALX`, `PARTIAL_CONTIG_ENDX`, `POINTX` and `POINTN`. The `*N` acquired-gene methods are listed for completeness and did not occur.

### 3.3 Feature units (protected block (i), fixed, never filtered)

- **Acquired gene or exact point mutation** (`Subtype` AMR or POINT): one binary feature per exact `Element symbol` (for example `blaKPC-2`, `gyrA_S84L`, `parC_S80F`).
- **POINT_DISRUPT rule** (loss of function in porins and regulators): one binary feature per **gene**, `<gene>_DISRUPT`. Here `<gene>` is the text of `Element symbol` before the first `_`, and the feature is 1 if any POINT_DISRUPT row is reported in that gene. For example, `ompK35_E42RfsTer47` and `ompK35_G208VfsTer5` both set `ompK35_DISRUPT = 1`. The exact frameshift or stop symbols are not separate features.
- **[r2] Parsing check, done.** In `AMRProt-mutation.tsv` (DB 2026-10-29.1), no Kp or Sa gene name contains `_` (Kp genes: acrR, arnC, baeS, cirA, crrB, envZ, ftsI, gyrA, lamB, lapB, lpxM, mgrB, mrdA, nfsB, ompK35, ompK36, oqxR, parC, phoP, phoQ, pmrA, pmrB, ramR, rpsJ, rseA; Sa genes: acrB, cls, dfrB, fexA, folP, fusA, fusE, gdpP, glpT, gyrA, gyrB, ileS, mepR, mprF, murA, parC, parE, pbp2, pbp4, pgsA, rplC, rpoB, rpoC, rpsJ, uhpT, vraS, walK). One snapshot symbol has two underscores (`ramR_Y59_M133del`); the first-`_` rule still gives `ramR`. The implementation must assert that every parsed gene is in this list and fail otherwise.
- POINT_DISRUPT is live, not empty: it appears in Kp core-AMR rows (ompK35, ompK36, ramR, nfsB, oqxR, cirA, mgrB) and in 2 Sa rows (uhpT). It is a `Subtype` value; its `Method` is `POINTX`. A count that filters `Method == POINT_DISRUPT` returns 0, which probably explains the earlier "0 rows".
- Vocabulary: every feature unit seen in at least one annotated genome of the species. This uses no labels, so it may use all annotated genomes. There is no frequency filter. The vocabulary is not fitted to anything; χ² selection is fitted on L0 ∪ A_r only, and lgal fits no feature scaler (§6).

