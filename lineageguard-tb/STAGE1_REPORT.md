# Stage 1 report

LineageGuard-AMR. Draft protocol v2. Run completed 2026-11-10 17:48:43 UTC (23:18:43 IST).

This report describes the pipeline that was built and the numbers that pipeline computed. It is not an evaluation of a sealed lineage. Pilot figures are marked DEV-ONLY. Nothing here is a clinical claim, a causal claim, or a statement that one editor is better on held-out data.

Config bundle SHA-256: `24ed55ffce6ae3ff4688e07b5aa52e37402eb7f84a1e268ee68ae17a85f896b2`.

Open items in `config/open_decisions.yaml` are still unset: LLM provider and snapshot, budget, custodian identity, registry, margin sign-off, leakage option B, SNP-mask list, and whether Tier 2 or Tier 3 will be run. The leakage default remains option A. The numeric margin defaults remain 0.02 and 0.01, pending the sign-off the protocol asks for.

## What was built

- Public-file manifest with SHA-256, MD5, and a live check against the Zenodo record for CRyPTIC v3.4.1.
- Label builder for RIF (ECOFF 0.5 mg/L) and INH (ECOFF 0.1 mg/L), with an exclusion count at each filter. MIC intervals that straddle the ECOFF are dropped. Midpoints are not imputed.
- Accession and subject de-duplication. Missing subject ids are not treated as one patient. This extract had no missing subject ids.
- Single-linkage SNP blocking (`data_build/distance.py`), tested on synthetic VCFs at a 12-SNP threshold. Not run on the cohort.
- Per-lineage sealed stores. The ciphertext nonce is derived from the key and the plaintext, so the same key and the same labels produce the same SHA-256. The Stage 1 runner calls `read_sealed` without `unseal` and records the refusal. No Stage 1 path calls `unseal`.
- Source-fold feature matrix: WHO grade after the additional rules, Group 1/2 protection, rule aggregates (`rpoB_RRDR_nonsilent_any`, `katG_LoF_any`, `inhA_promoter_any`, `ahpC_comp_with_katG_G3`), missingness indicators, rare-variant pools, linkage blocks at |r| ≥ 0.9, BLOSUM62, RRDR codon distance, and PDB 5UHC heavy-atom distance for rpoB. Unlisted missense variants stay unlisted. They are not coded as neutral.
- Tier-1 scaffold on development rows: B0, B1, B2, E1, E2, E3, E4, E5, C1, R1, L, and the O1 no-op offset check. Every coefficient-changing arm uses `postprocess.apply.apply_p`. The LLM backend is `StubBackend`. It does not open a network connection.
- Metrics and tests: equal-lineage macro-Brier, log loss, AUROC, PR-AUC, sensitivity and specificity at a source-specificity target, paired block bootstrap, Holm, and the five-way outcome label. A planted-confounder test checks that E3 can attenuate a synonymous lineage proxy while leaving an unlisted lineage-specific missense in place, and that E1 does not.

`python3 -m pytest` — 24 passed.

## Data manifest

Hashed 2026-11-10. The Zenodo API returned DOI `10.5281/zenodo.22128395`, version `v3.4.1`, publication date `2026-09-12`, licence `cc-by-4.0`. Every local CRyPTIC file in the manifest matched that record's MD5. Full hashes are in `manifests/data_manifest.json`.

| File | Bytes | MD5 matches Zenodo |
|---|---:|---|
| UKMYC_PHENOTYPES.parquet | 1,559,813 | yes |
| UKMYC_PLATES.parquet | 2,388,028 | yes |
| GENOMES.parquet | 2,604,147 | yes |
| MUTATIONS.parquet | 1,062,006,199 | yes |
| WGS_SAMPLES.parquet | 9,410,557 | yes |
| DST_SAMPLES.parquet | 820,473 | yes |
| DST_MEASUREMENTS.parquet | 2,723,899 | yes |
| PLATE_LAYOUT.parquet | 5,916 | yes |
| SITES.csv.gz | 1,325 | yes |
| DRUG_CODES.csv.gz | 385 | yes |
| NC_000962.3.fasta | 4,474,618 | yes |
| RELEASE_NOTES.md | 21,958 | yes |
| DATA_SCHEMA.pdf | 102,519 | yes |

WHO files are not on that Zenodo record.

| File | Bytes | SHA-256 | What the file says it is |
|---|---:|---|---|
| who/web_annex_b.bin | 40,327,701 | `2d3348e95f61b5752971690f2d9f113a7055c405bb1b9056ebc8e73092861860` | Workbook README sheet: third-edition Web Annex B. Related handle printed in the sheet: `https://iris.who.int/handle/10665/387952` |
| who/web_annex_c.bin | 6,104,070 | `74f83b80fda50c41c7889e08612770cd080823822d6dc2b17ba91c9feff82e9a` | Companion workbook stored beside Annex B |
| who/who3_main.pdf | 4,675,785 | `a889eebcd469a839c15f1c2d08e3d5d814f885042dce59aa111bcccf9c7af195` | Main document file |
| pdb/5uhc.cif | 2,938,346 | `d449cd7a34f3caa84ad54093224dc89c22d03f3f498d5f5920a534edfa6c0aed` | mmCIF used for rpoB–rifampicin distances |
| reference/AL123456.3.ft | 4,055,508 | `33f9941de45d0dd2f30e69839d16043c4dfc9744ad6ee7c55da63aee1c6b0543` | GenBank feature table. Configured CDS coordinates for rpoB, rpoC, rpoA, katG, fabG1, inhA, ahpC, and furA match this table |
| reference/NC_000962.3.gb | 3,510 | `fbaa7714f5fda00cc427d5c9cc6b32a52be78d24d047c1de8303de9aba41462d` | Not a full GenBank record. Not used for translation |

The graded list parser read 19,070 RIF or INH rows from Web Annex B. Column 68 is `FINAL CONFIDENCE GRADING`. 1,197 rows did not map onto a CRyPTIC `GENE` + `MUTATION` token (mostly indels and other strings the canonicaliser does not claim). Those variants are not assigned a grade through the lookup. If the same change appears in CRyPTIC under a different string, it is treated as unlisted, not as neutral.

Publication page recorded for the catalogue: `https://www.who.int/publications/i/item/9789240124653`. The bitstream URL of the local workbook and the licence text are UNKNOWN. The Copyright sheet in the workbook is empty. PDB and GenBank licence strings were not re-fetched; the manifest leaves the PDB licence as UNKNOWN.

Not downloaded, and not invented: per-isolate VCFs, and a separate VARIANTS table. Features use MUTATIONS.

`GENOMES.ANTIBIOGRAM` is dropped on read. `PREDICTIONS` and `EFFECTS` are refused by name.

## Cohort counts

The pre-dedup Role 1 check matches `checks/role1_current_filtered_endpoint_counts.csv` for RIF and INH on L1–L4. Observed equals expected in every cell of that check (RIF L1 121/471, L2 1939/2353, L3 379/473, L4 1956/3825; INH L1 175/430, L2 2473/1869, L3 411/464, L4 2664/3361; resistant/susceptible).

The ECOFF re-check removed no further rows for either drug: `excluded_mic_straddle` = 0, `excluded_mic_unparsed` = 0, `excluded_binary_disagrees_with_ecoff` = 0. Labelled N therefore equals the Role 1 N. That is a property of this extract, not a reason to skip the ECOFF rule.

Exclusion counts are sequential. `excluded_no_genome` is the drop at the genome join, after the day-14 and quality filters. Many phenotype rows have no GENOMES record. The Role 1 inner join removes those same rows.

### RIF, ECOFF 0.5 mg/L

Phenotype rows for the drug: 21,681. Then, in order: not day 14, 1,548; not UKMYC5/UKMYC6, 0; quality not HIGH, 3,321; binary not R or S, 121; no day-14 plate, 0; untrusted, 0; duplicated image, 0; no genome, 4,975; not *M. tuberculosis*, 23; `N_LINEAGES` ≥ 2, 176; mixed call, 0; not L1–L4, 0. Labelled rows: 11,517.

De-duplication: duplicate run accession 0, sample accession 0, BioSample token inside UNIQUEID 0 (this UNIQUEID scheme is `site.*.subj.*` and does not contain `SAMEA`). Subject pairs: 11,203, of which 27 had discordant R/S. The rule keeps the earliest isolate in a pair, including those 27. Subject rows removed: 314. Rows after subject de-duplication: 11,203. Every kept row had a run accession and a sample accession.

| Lineage | R | S |
|---|---:|---:|
| L1 | 119 | 443 |
| L2 | 1,847 | 2,222 |
| L3 | 370 | 473 |
| L4 | 1,939 | 3,790 |

After de-duplication, 256 of 370 L3 RIF-resistant isolates are site 06 (256/370). 1,101 of 1,939 L4 RIF-resistant isolates are site 05 (1101/1939). These are counts, not an estimate of a site effect. The full lineage × site × phenotype table is in `outputs/stage1/stage1_summary.json`.

### INH, ECOFF 0.1 mg/L

Phenotype rows: 21,682. Not day 14, 1,548; quality not HIGH, 3,000; binary not R or S, 187; no genome, 4,890; not *M. tuberculosis*, 27; `N_LINEAGES` ≥ 2, 183. Other listed filters were 0. Labelled rows: 11,847.

Subject rows removed: 330. Discordant subject pairs: 13. Rows after de-duplication: 11,517.

| Lineage | R | S |
|---|---:|---:|
| L1 | 163 | 409 |
| L2 | 2,289 | 1,814 |
| L3 | 405 | 463 |
| L4 | 2,635 | 3,339 |

### Confirmatory block counts

UNKNOWN for every lineage. Blocks are still one isolate each (`singleton_pending_vcf_distance`). Resistant-isolate counts are an upper bound on resistant blocks only while that remains true.

L1 cannot meet the protocol's 203 resistant-block confirmatory bar: RIF has 119 resistant isolates and INH has 163, and the protocol already excludes L1 as a confirmatory target. L2, L3, and L4 have more than 203 resistant isolates for both drugs. Their resistant-block counts can only fall once 12-SNP clustering is run, so confirmatory eligibility stays UNKNOWN.

## Sealing

Four outer folds for each drug. Source tables omit the held-out lineage. The runner checks that the L4 source used for the pilot contains no L4 row. Ciphertext SHA-256 (stable for this local key and these plaintexts):

| Drug | Held-out | Source rows | Sealed rows | Ciphertext SHA-256 |
|---|---|---:|---:|---|
| RIF | L1 | 10,641 | 562 | `05db192ab337cd5ad6986db3a597769c77fc143ed112d4cb60e0bb4b935449dd` |
| RIF | L2 | 7,134 | 4,069 | `5c0e65b834bbd6455730310d85b954f7607a6a4438b81791f3c9a004676f8d77` |
| RIF | L3 | 10,360 | 843 | `6e84530f61c7c1fa27d358382cddab3e361491bf22fd3b8f3dc2db3c07a35256` |
| RIF | L4 | 5,474 | 5,729 | `d1c3b003bfd3cd053a3ddd0d4de1919ae3ca4e61b972389ee6c179c09179213a` |
| INH | L1 | 10,945 | 572 | `e654ff8a5ae0efa72a1fdceb6187b4074620b523020068e75745fb3a73afca9f` |
| INH | L2 | 7,414 | 4,103 | `f17e557a03b7b06a409d47ab00b8384dcd388bcaaf7788e170943a725b82d28c` |
| INH | L3 | 10,649 | 868 | `1b49b6dde920d8570303f817ce2c78ee87b4129c61e68e09ffe4473f8eeeaa45` |
| INH | L4 | 5,543 | 5,974 | `6b6a75cfe2e877608bf76e914240d7b59078f33138e55c76e06180e93ef85108` |

`read_sealed` on `fold_L4` for both drugs raised `UnsealRequired`. `unseal` was not called. The seal key is in `data/custodian/seal.key` and is not in git. A fresh clone can verify the hashes only after rebuilding with the same key. Development modules (`models`, `editors`, `features`, `postprocess`, `pilot`) contain no `unseal(` or `read_sealed(` call. The outer runner raises `Stage1Boundary` before any sealed read.

## DEV-ONLY pilot

Source of the L4-held-out fold. L4 labels were not loaded. Inner splits are leave-one-source-lineage-out (L1, L2, L3). Stratum codes in the pack are S1, S2, S3. A check rejects the pack if it contains `"L1"` or `lineage1` as a JSON string.

These numbers are out-of-fold on source lineages. They are not a θ estimate and they are not a reason to change the protocol from a sealed outcome.

Stage-1 editor grid, fixed in `config/study.yaml` before this run: thresholds 2 and 3, multipliers 0.5 and 0.0, budget B = 10, κ = 0.25. Grid order is threshold, then multiplier. When two points tie, the earlier point is kept.

Logistic settings used: elastic net, `l1_ratio` 0.5, `C` 1, saga, at most 200 iterations. The wider protocol grid is configured and was not searched.

### RIF source (5,474 rows, 125 features, 26 protected, 120 linkage blocks)

Catalogue keys joined for RIF: 9,240. rpoB pocket distances: 1,126 codons. Alignment offset of H37Rv codon 1 on the 5UHC beta sequence: 7.

Pack SHA-256: `ca0603d7a149604bcf7296e38f1eb29338d5e4b9742c61a799f9b9cbd90bf74c`.

Equal-weight mean of the three pseudo-target Briers for the E3 grid: 0.039290 (threshold 2, scale 0.5), 0.039132 (threshold 2, scale 0), and the same pair again at threshold 3. Selected point: threshold 2, multiplier 0. Threshold 2 and 3 tied; the earlier point was kept. E4 zeros the blocks E3 edits. Because the selected multiplier is already 0, E4 matches E3 on this run.

Out-of-fold scores (macro-Brier is the unweighted mean of L1, L2, and L3):

| Arm | Brier | Macro-Brier | AUROC | Log loss | PR-AUC |
|---|---:|---:|---:|---:|---:|
| B0 unedited | 0.035558 | 0.039509 | 0.976323 | 0.1550 | 0.959471 |
| E3 | 0.034910 | 0.039132 | 0.977395 | 0.1494 | 0.960083 |
| E1 | 0.035206 | 0.039378 | 0.976591 | 0.1519 | 0.959540 |
| E2 | 0.035183 | 0.039290 | 0.976619 | 0.1520 | 0.959652 |
| E4 | 0.034910 | 0.039132 | 0.977395 | 0.1494 | 0.960083 |
| E5 refit without E3 blocks | 0.034831 | 0.039203 | 0.977267 | 0.1481 | 0.959817 |
| R1, one seed | 0.038498 | 0.043456 | 0.972201 | 0.1672 | 0.956525 |
| L stub, no edits | 0.035558 | 0.039509 | 0.976323 | 0.1550 | 0.959471 |
| B1 training prevalence | 0.253575 | 0.243293 | 0.451372 | 0.7013 | 0.403326 |
| B2 catalogue rule, source rates | 0.042839 | 0.048460 | 0.958999 | 0.1765 | 0.921569 |
| C1 Platt on B0 decisions | 0.035369 | 0.040611 | 0.976708 | 0.1474 | 0.959644 |

B1's AUROC is not a ranking of a fitted risk score. Each validation lineage is scored with the prevalence of the other source lineages, so the constant differs by fold.

Per-lineage B0 Brier: L1 0.043178, L2 0.033124, L3 0.042225. E3 minus that gap (positive means E3's Brier is lower): L1 −0.000298, L2 +0.000777, L3 +0.000653.

Greedy oracle ΔBrier versus B0, intercept refit on the training side, edits scored on the pseudo-target: L1 0.001009, L2 0.000929, L3 0.000997. The search was not capped (30, 17, and 35 candidate blocks). Fraction of pseudo-target resistant isolates with no protected feature: L1 0.1176, L2 0.0146, L3 0.0432.

The δ rule in the config is max(0.005, 5% of the unedited source Brier). Five percent of the RIF B0 Brier is about 0.0018, so the floor is 0.005. The oracle deltas on these three pseudo-targets are below 0.005. That is an input to the protocol's veto discussion. It is not itself a decision to stop, and option A versus B is still open.

### INH source (5,543 rows, 63 features, 11 protected, 63 blocks)

Catalogue keys joined: 8,633. Pack SHA-256: `360717728c13d25fd83383d36ff06775780f805c74b27126da1eafa4b5c021e9`.

E3 grid means: 0.052232 at multiplier 0.5 and 0.062769 at multiplier 0, for both thresholds. Selected point: threshold 2, multiplier 0.5. The threshold tie was broken by grid order.

| Arm | Brier | Macro-Brier | AUROC | Log loss | PR-AUC |
|---|---:|---:|---:|---:|---:|
| B0 | 0.036452 | 0.046431 | 0.976208 | 0.1602 | 0.971297 |
| E3 | 0.038688 | 0.052232 | 0.975693 | 0.1661 | 0.970590 |
| E1 | 0.036471 | 0.046300 | 0.976208 | 0.1602 | 0.971296 |
| E2 | 0.038688 | 0.052232 | 0.975693 | 0.1661 | 0.970590 |
| E4 | 0.042798 | 0.062769 | 0.971565 | 0.1797 | 0.967594 |
| E5 | 0.042276 | 0.061181 | 0.971308 | 0.1778 | 0.967360 |
| R1, one seed | 0.042435 | 0.053922 | 0.973428 | 0.1772 | 0.969431 |
| L stub | 0.036452 | 0.046431 | 0.976208 | 0.1602 | 0.971297 |
| B1 | 0.269686 | 0.265132 | 0.431206 | 0.7332 | 0.485127 |
| B2 | 0.064041 | 0.098532 | 0.952277 | 0.2290 | 0.951664 |
| C1 | 0.036963 | 0.045505 | 0.975932 | 0.1614 | 0.971063 |

E3's Brier was higher than B0 on every INH pseudo-target in this source fold (ΔBrier L1 −0.013897, L2 −0.000434, L3 −0.003072). Oracle ΔBrier was positive and still below 0.005: L1 0.007306, L2 0.000377, L3 0.002326. The L1 oracle figure is the one INH number above the 0.005 floor; the equal-lineage picture is not a sealed result. Unexplained resistant fraction: L1 0.2638, L2 0.0419, L3 0.0049.

### Stub language model

Backend `stub`. External API called: no. Five runs, zero repairs, zero edits after aggregation, on the real source packs above. Prompt SHA-256: RIF `7b712352eb5b23bb54137cd97123ebc79297e823bbc51d2284a8745a3b964c27`, INH `af1cfa8b42e401120b8fef68d413682f0ecf4ba6c62a3c3edc0fcd617d204009`. Because the stub returns no edits, L matches B0. That is a property of the stub, not evidence about a frontier model. The O1 check on a zero edit is a zero logit offset.

R1 used 1 seed. The protocol asks for 200. This run does not estimate that distribution.

## Gaps and blockers

1. **Language-model API.** Not called. To run it, Section 18 still needs a provider, a dated snapshot id, a stated training cut-off, a token cap, and a budget. The credential must stay outside the repository. No client for a live API is implemented. If the cut-off is after 30 Oct 2026, the protocol marks the temporal-regrading check contaminated; if it is unstated, that check is "contamination unknown".
2. **Genomic blocking.** Not run. Needs per-isolate VCFs and a pinned mask list (open decision). The protocol's own note that the largest lineage is on the order of 10^4 isolates, and about 5×10^7 pairs, still stands. Confirmatory lineage membership is UNKNOWN until those blocks exist. Until then, inner splits cannot enforce relatedness beyond the subject de-duplication.
3. **WHO distribution.** The machine-readable graded list is present and identifies itself as third-edition Web Annex B. The official bitstream URL and the licence text are UNKNOWN. 1,197 graded rows are unmapped onto CRyPTIC tokens.
4. **PDB and the short GenBank file.** Distances were computed from the local 5UHC mmCIF and the Zenodo-matched H37Rv FASTA. The 3.5 KB `NC_000962.3.gb` file was not used. The PDB file was not re-downloaded in this run, so its match to `https://files.rcsb.org/download/5UHC.cif` is unverified here.
5. **Stage-1 grid.** Penalty, E3 threshold, multiplier, and R1 seeds are the execution subset in the config, not the full protocol grid. R1 is one seed.
6. **Seal key.** Local only. Ciphertext hashes are commitments for this key. They are not a public plaintext hash.
7. **Circularity.** Unchanged from the protocol: WHO grades are partly learned from data that overlap this cohort. Absolute performance of any grade-using arm would be optimistic. Stage 1 does not estimate that bias.

Stage 1 stops here. Sealed lineages were not scored.
