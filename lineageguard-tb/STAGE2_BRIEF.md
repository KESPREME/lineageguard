## Stage 2 brief for the coding agent (LineageGuard-AMR; repo nipun-gupta/tmp-7983f18cbb93bd4d)

**Hard boundaries.** These are non-negotiable. Any violation stops the run.
1. **No sealed reads.** Do not call `unseal`, `read_sealed`, or the outer runner. Do not decrypt anything under the sealed stores.
2. **Which labels you may use.** Analyses that use phenotype labels may read **only the source side of fold_L4** (L1–L3). Developers have already seen it in Stage 1.
   - Do **not** run label-using analyses on the source tables of fold_L1, fold_L2 or fold_L3. Those contain L4 labels.
   - The one exception is if `config/open_decisions.yaml` records the user's explicit approval (decision U3).
3. **Label-free work on all isolates is allowed.** This covers genotype-only work: SNP distances, blocks, WHO mapping and pack building.
   - Do not join block IDs to labels for any lineage other than L1–L3 within fold_L4.
   - Write the resistant-block feasibility counts script under `data_build/custodian/`, but do not run it (U4).
4. **No external LLM.** Use the stub backend only. Do not open any LLM network client. Do not add API keys.
5. **No changes to the primary endpoint, the δ value, the margins, or H1/H2.** Clarifications are allowed. Every config or protocol-facing change goes into `AMENDMENTS.md` with:
   - date and time (IST and UTC);
   - what changed;
   - the reason;
   - "informed by dev pilot (fold_L4 source): yes/no";
   - an effect on sealed data of "none".
6. **Do not invent.** Hash every downloaded file. Report UNKNOWN wherever a value is not observed.

**Tasks, in order.**

- **T0. Amendment log.** Create `AMENDMENTS.md`. Entry A1 states that the Stage 1 dev pilot (10 Nov 2026, 23:18 IST) ran before Freeze 1, on fold_L4 source only, and that no sealed label was read. List what was seen, by referencing the Stage 1 tables.

- **T1. WHO provenance and pack whitelist.**
  - Record the manifest entries:
    - Annex B = https://iris.who.int/bitstreams/c4bc1c9f-4f59-481d-aec3-bc1ee911499c/download (`B09960-eng.xlsx`, 40,327,701 bytes);
    - Annex C = https://iris.who.int/bitstreams/2a68c6ec-3d79-4698-ae19-3b9165d2ef80/download (`B09961-eng.xlsx`, 6,104,070 bytes);
    - licence CC BY-NC-SA 3.0 IGO, from the publication page https://www.who.int/publications/i/item/9789240124653.
  - Re-download both files and confirm the SHA-256 matches the local files (`2d3348e9…1860`, `74f83b80…f82e9a`).
  - Add a pack-builder **column whitelist** (`drug`, `Gene`, `variant`, `effect`, `tier`, `genomic position`, `FINAL CONFIDENCE GRADING`, plus the additional-rule outputs).
  - Add a test that fails if any `lineage_*`, `SOLO_*`, `Sens*`, `Spec*`, `PPV*`, `OR_SOLO*`, `present_*`, `absent_*`, `count`, `*Den` or `Frequency` column reaches the pack or the prompt.
  - Report whether the Stage 1 pack contained any of these columns.

- **T2. Position-based WHO↔CRyPTIC mapping.**
  - Replace the string join with:
    1. SNVs joined on (genome position, ref, alt) against H37Rv NC_000962.3.
    2. Indels left-normalised on both sides, then joined on (pos, ref, alt).
    3. Multi-position rows (e.g. `2155167;2155168;2155166`) resolved to codon-level matches.
    4. Feature-level rows (`*_LoF`, `*_deletion`, `RRDR`, `p.Met1?`, `p.0?`) mapped to the aggregate rules.
    5. The string join kept as a cross-check.
  - Explicitly test the inhA-upstream/fabG1 frame and the katG-upstream/furA frame:
    - `inhA_c.-154G>A` at 1674048 must map to the fabG1 c.609G>A (L203L) token;
    - `inhA_c.-777C>T` at 1673425 must map to fabG1 c.-15C>T;
    - also `inhA_c.-770T>A/C/G`, `-778A>G`, `-779G>T`, and `katG_c.-10A>C` at 2156121.
  - Confirm that `inhA_promoter_any` and `katG_LoF_any` capture these tokens and the Group 1/2 katG frameshifts and rpoB RRDR in-frame indels.
  - Output `outputs/stage2/who_mapping_report.json` with, per drug × grade:
    - rows;
    - rows mapped;
    - rows observed in the CRyPTIC genotype tables (all isolates; genotype only);
    - rows unmapped, with a list.
  - The target is 0 unmapped Group 1/2 rows that are observed in the data.

- **T3. Comparator parity and grid.**
  - Add the identity edit to the grid of every deterministic editor (E1–E5, R2 scaffold), selected by the same inner-fold argmin.
  - Search the full protocol grid (B ∈ {5, 10, 20} × κ ∈ {0.1, 0.25, 0.5} × thresholds × multipliers) plus the identity.
  - Report the edited-block Jaccard index across grid points.
  - Run R1 with 200 seeds.
  - Add the L vs B0 contrast to the S1 outputs.
  - Log the change as amendment A2: a parity correction, informed by the dev pilot.

- **T4. Headroom diagnostics, fold_L4 source only (pseudo-targets L1, L2, L3).**
  - Per drug and pseudo-target, report:
    1. The fraction of R isolates with no WHO Group 1/2 variant after the rules (post-T2), at AF ≥ 0.75 and ≥ 0.25. Do the same for the "no protected feature" definition.
    2. The decomposition of B0's Brier loss into R/S × {carries a protected feature, does not}.
    3. Sign-aware editable mass: for each stratum, the sum of positive-β and negative-β non-protected contributions.
    4. The oracle (greedy, after P, capped at each B in the grid, κ enforced, identity included).
  - Print the WHO public priors (protocol §0) beside the results, labelled as not like-for-like.

- **T5. INH E3 diagnosis (fold_L4 source).**
  - For the selected E3 and each grid point, list the edited blocks with:
    - gene, variant, consequence, WHO grade (post-T2), β, carriers and R fraction per stratum;
    - per-block leave-one-edit-out ΔBrier per pseudo-target.
  - Give the Murphy decomposition and calibration-in-the-large for B0, E3, E4, E5 and C1 per pseudo-target.
  - Repeat E3 under the three P variants (ML intercept, Platt, mean-logit).
  - Rerun the whole pilot after T2 and T3, and state whether the INH harm persists.

- **T6. Genomic relatedness (label-free, all L1–L4 isolates).**
  - Download `FASTA_FILES.encoded.gz` from Zenodo record 22128395 and verify MD5 `98a05d93a0aa1e7cd855e5de27c79613` (341,081,287 bytes).
  - Write a streaming parser for the cryptic-tools format (https://github.com/fowler-lab/cryptic-tools FORMAT.md):
    - header `CRYPTIC\1`, version 2;
    - per sample: LEB128 name, record count, SHA-256;
    - records: type 0 = substitution, type 1 = N-run, delta-coded.
  - Do not write decoded FASTAs to disk.
  - Validate:
    - by reconstructing at least 20 samples and matching the embedded SHA-256;
    - by cross-checking 5 samples with the official `cryptic decode`.
  - Map sample names to UNIQUEID and report the join rate.
  - Mask: implement both the Marin 2022 RLC BED and PE/PPE + repeats, plus drug-resistance loci. Leave the primary mask as `UNSET` (U5) and compute with both.
  - Compute within-lineage, N-aware pairwise SNP distances using a sparse intersection prefilter, with an exact recount for d ≤ 40.
  - Make single-linkage blocks at 5, 12 and 25 SNPs.
  - Also emit sub-lineage blocks from `GENOMES.SUBLINEAGE` as an interim/sensitivity scheme.
  - Report runtime, memory, block-size distributions per lineage (genotype-only), and pseudo-target eligibility within fold_L4 only.
  - Fallback if the parser fails: `VCF_FILES.tar.gz` (MD5 `e42c81cc8d9b245b15635baec241494a`), with an explicit rule for absent positions.
  - Also download `VARIANTS.parquet`, verify its MD5 (`45dcd2628e147f90391fb37cdebb845b`) and report its gene/position scope.

- **T7. Uncertainty (fold_L4 source).**
  - Paired block bootstrap (2,000 replicates) of ΔE3, ΔC1 and H_oracle per pseudo-target, under three block schemes: singleton, sub-lineage and 12-SNP.
  - Report the SEs.
  - Re-check the ≥100-independent-resistant pseudo-target rule for L1, and log the result (protocol §12.2 inconsistency).

- **T8. Site diagnostics (fold_L4 source).** Report H_E3, H_oracle and B0 Brier per pseudo-target with the dominant site removed. Use the site id from the data, and report which site was dropped. These statistics are descriptive only.

- **T9. Custodian tooling (no real key).**
  - Implement `age` (X25519) recipient-based sealing: developers hold only the public recipient.
  - Implement salted SHA-256 plaintext commitments (`commit.json`, salt held by the custodian).
  - Make the outer runner check the registered commit hash and require the private key path.
  - Add a deletion log for the old symmetric key.
  - Test with throwaway keys only. Do **not** re-seal real folds or delete `data/custodian/seal.key` until the user names the custodian (U1).

- **T10. Offline LLM sizing.**
  - Render the Stage 1 prompts for each fold and drug. Report characters, block counts and chunk counts at chunk sizes of 20, 40 and 60.
  - If available, give an approximate token count from a local tokenizer, labelled "approximate; provider tokenizer differs".
  - Compute the call-count table from protocol §14 (see the panel §4.4) as a function of F, R and v. Do not look up prices.

- **T11. Hygiene.** Log elastic-net convergence warnings, and rerun B0 with max_iter = 2,000 as a check. Add tests for T1, T2, T3 and T6.

**Deliverable.** `STAGE2_REPORT.md`, written in the Stage 1 style:
- DEV-ONLY labels;
- every number traced to an output JSON;
- the amendment log;
- a list of anything not done and why.

Stop after T11. Do not compute δ-veto conclusions across folds.
