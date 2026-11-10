# Stage 2 report

LineageGuard-AMR. Draft protocol v2. Development work only.

This report records what Stage 2 measured. It is not an evaluation of a sealed lineage. Every pilot figure below is DEV-ONLY: it was computed on `data/derived/folds/fold_L4/source/` (lineages L1, L2, and L3). L4 phenotypes were not loaded. No sealed file was decrypted. `unseal` and `read_sealed` were not called. `scripts/run_stage1.py` was not run. `data/custodian/seal.key` is still present and was not deleted.

Nothing here is a clinical claim, a causal claim, or a cross-fold δ decision. The primary endpoint, the value of δ, the margins, and H1/H2 were not changed.

Numbers come from these files, and from nowhere else:

- `outputs/stage2/who_mapping_report.json`
- `outputs/stage2/who_token_grades.json`
- `outputs/stage2/pilot_fold_L4.json` (stamp 2026-11-10T18:53:16Z / 2026-11-11T00:23:16+05:30)
- `outputs/stage2/distance_report.json` (stamp 2026-11-10T19:08:10Z / 2026-11-11T00:38:10+05:30)
- `outputs/stage2/bootstrap_fold_L4.json` (stamp 2026-11-10T19:10:46Z / 2026-11-11T00:40:46+05:30)
- `AMENDMENTS.md`

## Amendment log

| Id | What | Informed by the fold_L4 source pilot | Effect on sealed data |
|---|---|---|---|
| A1 | Records that the Stage 1 pilot ran before Freeze 1. No protocol number changed. | yes | none |
| A2 | E1–E5 and the R2 scaffold include an identity (no-edit) point, eligible for the same inner argmin. Budgets B ∈ {5, 10, 20}, κ ∈ {0.1, 0.25, 0.5}. Thresholds stay {2, 3}. Multipliers stay {0.5, 0}. R1 is 200 seeds at the selected E3 budget. S1 reports L minus B0. | yes | none |
| A3 | An X25519 recipient-sealing tool was added. The outer runner now requires a private-key path as well as a matching commitment. The real folds were not re-sealed. | no | none |

## T0. The Stage 1 pilot sat before Freeze 1

Recorded as amendment A1. The Stage 1 summary stamp is 2026-11-10T17:48:43Z (23:18:43 IST). On that run the fold_L4 source gave RIF E3 macro-Brier 0.039132 against B0 0.039509, and INH E3 macro-Brier 0.052232 against B0 0.046431. The Stage 1 E3 grid had no identity point. Those two sentences are the Stage 1 result, copied into A1 from `outputs/stage1/stage1_summary.json`. They are not recomputed here.

## T1. WHO annex provenance and the pack whitelist

Annex B (`B09960-eng.xlsx`, 40,327,701 bytes, SHA-256 `2d3348e95f61b5752971690f2d9f113a7055c405bb1b9056ebc8e73092861860`) and Annex C (`B09961-eng.xlsx`, 6,104,070 bytes, SHA-256 `74f83b80fda50c41c7889e08612770cd080823822d6dc2b17ba91c9feff82e9a`) were re-downloaded on 2026-11-10 and matched the local files byte for byte. The publication page states CC BY-NC-SA 3.0 IGO. The workbook Copyright sheet is empty, so the licence is taken from the page, not from the xlsx. The hashes are in `manifests/data_manifest.json`.

The pack copy keeps drug, Gene, variant, effect, tier, genomic position, and FINAL CONFIDENCE GRADING. `Changes vs 2nd Edition` is not copied in. A name matching `lineage_`, `SOLO_`, `Sens`, `Spec`, `PPV`, `OR_SOLO`, `present_`, `absent_`, `count`, `Den`, or `Frequency` is rejected before a pack or a prompt is built. The Stage 1 pack and the INH feature table did not contain those columns. `tests/test_stage2_t1_t2.py` checks the rejection.

## T2. Position join of WHO rows to CRyPTIC tokens

The panel's coordinate-frame hypothesis was checked against the tables, and it holds.

CRyPTIC stores REF and ALT for minus-strand genes in coding orientation. The join key is genomic position, genomic reference base, and genomic alternate base, after reverse-complementing a minus-strand allele. On the plus strand, c.N>0 maps to `cds_start + N − 1` and a negative c. position maps to `cds_start + c.position`. On the minus strand the higher coordinate is the coding start. `fabG1` is 1673440–1674183 on the plus strand. `inhA` is 1674202–1675011 on the plus strand. `katG` is 2153889–2156111 on the minus strand, so codon 1 starts at 2156111. The string join is kept only as a cross-check. It is not the grade source.

The eight named upstream alleles each have `string_join_rows: 0` and a position match (`who_mapping_report.json`, `named_inhA_katG_checks`):

| WHO variant | Genomic position | CRyPTIC token | Grade | Calls in the token |
|---|---:|---|---:|---:|
| inhA_c.-154G>A | 1674048 | fabG1 L203L | 1 | 705 |
| inhA_c.-777C>T | 1673425 | fabG1 c-15t | 1 | 4865 |
| inhA_c.-770T>C | 1673432 | fabG1 t-8c | 1 | 355 |
| inhA_c.-770T>A | 1673432 | fabG1 t-8a | 2 | 249 |
| inhA_c.-770T>G | 1673432 | fabG1 t-8g | 2 | 26 |
| inhA_c.-778A>G | 1673424 | fabG1 a-16g | 2 | 2 |
| inhA_c.-779G>T | 1673423 | fabG1 g-17t | 2 | 691 |
| katG_c.-10A>C | 2156121 | katG a-10c | 2 | 9 |

The reference base at 2156121 is T. Coding A>C on the minus strand is genomic T>G. The old string key for `inhA_c.-154G>A` was `(inhA, c-154a)`, which is the wrong gene and the wrong reference base.

A second parser bug was real and is separate from the coordinate frame. The promoter pattern required a leading `c`, so `g-17t`, `t-8c`, and `t-8a` were not read as promoter alleles. It now accepts any reference base. Ambiguous `x` and `z` stay non-confident. The indel pattern accepts a negative start.

WHO position lists are not always exactly the substituted bases. Protein rows match when the changed positions and the WHO positions agree after allowing the extra base immediately below the codon. Forty-three rows still disagree on position and are mapped only because the reference codon translates to the named amino acid and the token is in the table (`position_disagreement_amino_acid_fallback`, 43 rows). They are not described as position matches. Seven of them are Group 1 or 2, all in rpoB: K446Q, G442E, D435Y (grade 1), T444P, N437Y, Q436N, S431G.

One CRyPTIC name can mix nucleotide alleles. `fabG1 L203L` is grade 1 from `inhA_c.-154G>A` and grade 3 from `inhA_c.-156C>T`. The lookup keeps the lower group number and records the conflict, so L203L is protected. That over-protects the grade-3 call. Four other conflicts are grades 4 and 5 (`katG P241P`, `katG P29P`, `rpoB T229T`, `rpoC G1071G`); the lower number is used and neither grade is protected. `tokens_graded` is 3803. Conflicts are 5.

Mapping coverage, all isolates, study genes, non-null calls including minor calls, phenotype not read:

| Drug | Catalogue rows | Group 1 mapped / observed / unmapped-and-observed | Group 2 mapped / observed / unmapped-and-observed |
|---|---:|---|---|
| RIF | 9681 | 24 / 24 / 0 (28 catalogue rows) | 76 / 76 / 0 (121 catalogue rows) |
| INH | 9389 | 10 / 10 / 0 (10 catalogue rows) | 137 / 137 / 0 (254 catalogue rows) |

`group12_unmapped_and_observed` is empty. Unmapped rows that are not observed in this extract remain unmapped. Feature-level catalogue rows map to aggregate rule names (`rpoB_RRDR_nonsilent_any`, `katG_LoF_any`, and the named LoF and deletion rules). `inhA_promoter_any` includes promoter-class calls and any allele whose genome position falls in the 812 bp upstream of `inhA` (1673390–1674201), so L203L is inside that window.

## T3. The identity edit

Amendment A2. Each of E1, E2, and E3 is the old grid plus the identity point: E1 and E2 have 19 points, E3 has 37. R2 has no distilled rubric, so its only point is identity. E4 and E5 are chosen by comparing their candidate with identity. A tie keeps the earlier point, and identity is first, so a point that merely equals identity does not replace it.

R1 draws 200 seeds at the selected E3 budget. If that point is identity, the matched budget is zero edits.

## T4 and T5. Fold_L4 source pilot after the mapping fix

Source: `outputs/stage2/pilot_fold_L4.json`. RIF source rows 5474 (L1, L2, L3). INH source rows 5543. No L4 rows. Sklearn convergence warnings: 0 for both drugs. Refitting the same model at `max_iter` 2000 instead of 200 changed no coefficient (max absolute difference 0). RIF Brier 0.029798786471586486 at both settings. INH Brier 0.02823038157919328 at both settings. Those two Briers are the training-fold check stored under `max_iter_2000`, not the pseudo-target Briers.

WHO miss fractions printed beside the results are 100 minus the published Group 1+2 sensitivity at allele fraction 25%. They are not like-for-like with the fractions below. RIF: L1 0.138, L2 0.040, L3 0.074, L4 0.088. INH: L1 0.109, L2 0.045, L3 0.095, L4 0.098.

### What the matrix contains

RIF: 132 features, 26 protected, 126 with a catalogue grade. INH: 74 features, 15 protected, 72 with a catalogue grade.

On the fold_L4 source, at allele fraction 0.75 and at 0.25, the resistant fraction with no Group 1 or 2 feature is the same at both thresholds:

| Drug | Lineage | Resistant | No Group 1/2 | Fraction | No protected feature | Fraction |
|---|---|---:|---:|---:|---:|---:|
| RIF | L1 | 119 | 13 | 0.10924 | 11 | 0.09244 |
| RIF | L2 | 1847 | 57 | 0.03086 | 20 | 0.01083 |
| RIF | L3 | 370 | 23 | 0.06216 | 11 | 0.02973 |
| INH | L1 | 163 | 17 | 0.10429 | 13 | 0.07975 |
| INH | L2 | 2289 | 127 | 0.05548 | 80 | 0.03495 |
| INH | L3 | 405 | 38 | 0.09383 | 22 | 0.05432 |

Stage 1's "no protected feature" fractions on this same source were INH L1 0.2638, L2 0.0419, L3 0.0049. L1 fell. L3 rose. A mechanism consistent with the parser fix, and not separately proven, is that `g-17t` and `t-8c` used to be dropped, which turned the protected missingness indicator on, and now the rare calls fall into unprotected pools. The Group 1/2 fraction is the cleaner gap measure. It does not move between allele fraction 0.75 and 0.25.

Watched INH columns on this source, carriers at the matrix rule (minimum 5 carriers): `fabG1 L203L` grade 1, 90 carriers; `c-15t` grade 1, 430; `g-17t` grade 2, 156; `t-8c` grade 1, 52. A direct count of non-null calls on the same source ids gives the same four numbers, and gives `fabG1 t-8a` 3 calls and `katG a-10c` 1 call. Both are below the minimum of 5, so they are not feature columns. `FRS` is null on these rows; the matrix is not applying a numeric allele-fraction cut to them.

### Selected points

Mean validation Brier. Identity is the no-edit model.

| Drug | Family | Points | Selected | Mean Brier | Identity Brier | Edited blocks |
|---|---|---:|---|---:|---:|---:|
| RIF | E1 | 19 | B5, κ 0.5, multiplier 0.5 | 0.038094 | 0.038313 | 3 |
| RIF | E2 | 19 | B10, κ 0.5, multiplier 0.5 | 0.037980 | 0.038313 | 10 |
| RIF | E3 | 37 | B10, κ 0.5, threshold 2, multiplier 0.5 | 0.037979 | 0.038313 | 10 |
| RIF | R2 | 1 | identity | 0.038313 | 0.038313 | 0 |
| INH | E1, E2, E3, R2 | 19, 19, 37, 1 | identity | 0.039136 | 0.039136 | 0 |

RIF E3 edited blocks: B0023, B0029, B0037, B0039, B0040, B0048, B0071, B0074, B0079, B0082. Of the 36 non-identity RIF E3 points, 28 have a lower mean Brier than identity and 8 have a higher one. The worst is `B20_k0.1_t3_m0.0` at 0.038445.

INH: all 36 non-identity E3 points are worse than identity. The closest is `B5_k0.1_t3_m0.5` at 0.039161 (blocks B0002, B0005, B0017, B0028, B0036). The worst is `B20_k0.5_t2_m0.0` at 0.039296, 9 blocks. The Stage 1 selected-arm harm (INH E3 0.052232 against B0 0.046431) does not persist, because the selected point is now identity. A small positive gap remains on every attenuation point. The selected arm is not the same object as "every attenuation is harmless."

RIF E4 candidate mean Brier 0.037991, selected `mask_or_refit`. RIF E5 candidate 0.037846, selected `mask_or_refit`. INH E4 and E5 select identity, and their candidate Brier equals identity.

R1, 200 seeds. RIF mean 0.038123, sd 0.000151, min 0.037761, max 0.038504. INH mean 0.039136, sd 0, because the matched budget is zero edits.

S1, stub backend, 0 edits. L minus B0 is 0 on both drugs. Prompt hashes from this pilot, not from Stage 1: RIF `d2f93fe550beeb9848635f86bafb1d2a7f83fec8858f1e45ed50ae0215b40c7c`, INH `3ea60bb65cafcf1aaa09605ace638d94c58a2eb52640a5cf2b018eac687bf469`.

### Pseudo-targets under the selected E3

| Drug | Target | n | Resistant | B0 Brier | E3 Brier | E3 minus B0 |
|---|---|---:|---:|---:|---:|---:|
| RIF | L1 | 562 | 119 | 0.042553 | 0.042527 | −0.000026 |
| RIF | L2 | 4069 | 1847 | 0.032344 | 0.031904 | −0.000440 |
| RIF | L3 | 843 | 370 | 0.040041 | 0.039506 | −0.000535 |
| INH | L1 | 572 | 163 | 0.053397 | 0.053397 | 0 |
| INH | L2 | 4103 | 2289 | 0.029746 | 0.029746 | 0 |
| INH | L3 | 868 | 405 | 0.034266 | 0.034266 | 0 |

Shared P, mean of the three pseudo-target Briers. Arms do not recalibrate themselves. Platt is fit on the training rows of the split.

| Drug | P | B0 | E3 |
|---|---|---:|---:|
| RIF | source-intercept MLE | 0.038313 | 0.037979 |
| RIF | mean logit | 0.038313 | 0.037980 |
| RIF | Platt | 0.038349 | 0.038001 |
| INH | source-intercept MLE | 0.039136 | 0.039136 |
| INH | mean logit | 0.039136 | 0.039136 |
| INH | Platt | 0.038523 | 0.038523 |

On INH the three P modes do not separate E3 from B0, because E3 is identity. Platt lowers both.

### Oracle headroom

Greedy edits, scale applied to the original coefficient, intercept refit on the train rows, Brier on the pseudo-target. Identity is step 0, so the minimum delta is 0 and H_oracle is at least 0. The path depends on κ. The table is κ = 0.5. The κ = 0.1 and κ = 0.25 paths are in the same JSON under `pseudo_targets[].oracle`.

| Drug | Target | B=5 delta (edits) | B=10 | B=20 |
|---|---|---|---|---|
| RIF | L1 | 0.000962 (5) | 0.001114 (10) | 0.001135 (18) |
| RIF | L2 | 0.001059 (5) | 0.001061 (7) | 0.001061 (7) |
| RIF | L3 | 0.001014 (5) | 0.001092 (10) | 0.001139 (20) |
| INH | L1 | 0.006667 (5) | 0.006691 (8) | 0.006691 (8) |
| INH | L2 | 0.000462 (5) | 0.000510 (7) | 0.000510 (7) |
| INH | L3 | 0.000270 (5) | 0.000304 (10) | 0.000321 (17) |

INH L1 still has about 0.0067 of Brier headroom at κ = 0.5. Beneficial edits exist. The E3 score does not propose them: every attenuation point is slightly worse than no edit, so the argmin stays at identity.

### Leave-one-edit-out

INH selected no edits, so the leave-one-edit-out list is empty.

On RIF the quantity is Brier(all selected edits) minus Brier(those edits without this block). A negative value means the block helped.

- L1, `rpoB A1075A` (block B0029, synonymous, grade 4, beta sum −0.875, 560 carriers): −0.000196. Block B0040 (`G876G`, `c-61t`) is +0.000169.
- L2, block B0040: −0.000477. `A1075A` has beta 0 on this split, so its delta is 0.
- L3, block B0079 (`A172V`, `R173R`): −0.000287. `A1075A` (beta sum −0.963): −0.000232.

`A1075A` is a grade-4 synonymous change. E3 is allowed to attenuate it. On L1 and L3 the attenuation improved the pseudo-target Brier. That is a description of this source fold, not a claim that the variant is causal.

Murphy decomposition (10 equal-width bins) for B0 and for the selected E3 is under `pseudo_targets[].murphy`. On INH, E3 equals B0, so the decomposition matches. Calibration-in-the-large for B0 is L1 −0.00225 (RIF) and +0.01883 (INH), L2 +0.03566 (RIF) and −0.00409 (INH), L3 −0.02095 (RIF) and −0.00417 (INH).

## T6. SNP distances

The pairwise job finished. The memory fallback was not used. High-water mark was 873,836 KB for the Marin mask and 877,804 KB for the PE/PPE mask (`distance_report.json`, `tool`). CPU time was 45.9 s and 50.1 s. Those figures are `clock()` CPU time, not wall time.

Archive `FASTA_FILES.encoded.gz` MD5 `98a05d93a0aa1e7cd855e5de27c79613`, 53,975 samples, reference length 4,411,532, reference SHA-256 `72cab373ca5626cda25fae724432fd4da863ebeac9462f18b151c7a889be8284`, matching the FASTA with headers stripped. Twenty reconstructed samples matched the hash stored in the archive, including `51/ERR025833.fasta`. The official `cryptic verify` decoder accepted the first 5 samples and reported no error. It was stopped there. The other 53,970 samples were not decoded to FASTA, and no decoded FASTA was written into the repo.

Distance: a site counts when both samples are not N and the bases differ. The search stops after 40 differences, so every pair at or below 25 SNPs was counted exactly. Treating N as the reference overstates the distance and was not used as a prefilter.

Cohort runs: 12,240. Matched to an archive sample: 12,204. The other 36 runs are absent from the archive and are not given a distance-0 block. An isolate with no sub-lineage would have been its own block; this cohort has 0 such isolates (`missing_sublineage_isolates_each_its_own_block`).

Two masks were computed. Neither is the study mask. Open decision U5 stays null.

- `marin_rlc_plus_drug_loci`: Marin RLC intervals from `masks/marin-rlc.bed` (SHA-256 `bf6005f9c7798c489414e676fa1f0bec869cd711bf473a2034c09324e25cb4b6`), copied from the `mbhall88/MTB_masks` repository, which cites doi 10.1093/bioinformatics/btac023 additional file 13. The journal file itself was not downloaded. Drug loci are the study CDS intervals plus the documented 812 bp upstream of `inhA` only. 780 intervals after the union.
- `pe_ppe_repeats_plus_drug_loci`: genes whose names start with PE or PPE, products that are transposases, insertion sequences, or repeats, and `repeat_region` or `mobile_element` features, plus the same drug loci. 466 intervals. Parsed from `AL123456.3.ft`.

Genotype-only block counts at 12 SNPs, Marin mask: L1 609 isolates, 558 blocks, 533 singletons, max 24. L2 4349 isolates, 2203 blocks, max 771. L3 937 isolates, 826 blocks, max 11. L4 6309 isolates, 3818 blocks, max 563. The PE/PPE mask is within a few dozen blocks of those counts. Full size histograms are in the JSON.

`VARIANTS.parquet` MD5 `45dcd2628e147f90391fb37cdebb845b`, 83,581,726 rows, 80 row groups. Columns are GENE_POSITION, CODON_IDX, NUCLEOTIDE_INDEX, INDEL_LENGTH, INDEL_NUCLEOTIDES, VCF_IDX, IS_NULL, IS_MINOR, MINOR_VARIANT, MINOR_READS, COVERAGE, UNIQUEID, GENE, VARIANT. There is no genome-position column. The first 5,000 rows contain 1,751 distinct genes, including PE and PPE names (`first_batch_gene_sample`). That sample is not a census of the file. The hypothesis that this table is restricted to the catalogue genes is not supported. The VCF archive was not downloaded. The cryptic parser did not fail, so the VCF fallback was not used.

The resistant-block feasibility script is `data_build/custodian/resistant_block_feasibility.py`. It was not run. The test expects it to exit before reading a seal.

## T7. Block bootstrap, and the 100-block rule

Source: `outputs/stage2/bootstrap_fold_L4.json`. Two thousand paired resamples. The statistic is Brier(B0) minus Brier(comparator), so a positive number means the comparator has the lower Brier. E3 is the selected point from T5. C1 is Platt fit on the pooled inner-fold decisions. H_oracle is the κ = 0.25 greedy path, replayed and scored with the same intercept rule. Standard errors are the sample sd of the 2000 draws.

SNP blocks are the Marin-plus-drug-loci 12-SNP ids. Rows whose run was not in the archive are dropped from that scheme only. Sub-lineage blocks come from the source table. Singleton blocks are one isolate each.

| Drug | Target | Scheme | Rows | ΔE3 (SE) | ΔC1 (SE) | H_oracle (SE) |
|---|---|---|---:|---|---|---|
| RIF | L1 | singleton | 562 | 0.000026 (0.000236) | 0.000073 (0.000209) | 0.000973 (0.000645) |
| RIF | L1 | sub-lineage | 562 | 0.000026 (0.000424) | 0.000073 (0.000457) | 0.000973 (0.000519) |
| RIF | L1 | 12-SNP | 562 | 0.000026 (0.000248) | 0.000073 (0.000211) | 0.000973 (0.000666) |
| RIF | L2 | singleton | 4069 | 0.000440 (0.000090) | 0.001043 (0.000486) | 0.000838 (0.000201) |
| RIF | L2 | sub-lineage | 4069 | 0.000440 (0.000153) | 0.001043 (0.000707) | 0.000838 (0.000339) |
| RIF | L2 | 12-SNP | 4061 | 0.000440 (0.000105) | 0.001040 (0.000548) | 0.000838 (0.000246) |
| RIF | L3 | singleton | 843 | 0.000535 (0.000262) | −0.002306 (0.000651) | 0.000906 (0.000355) |
| RIF | L3 | sub-lineage | 843 | 0.000535 (0.000732) | −0.002306 (0.001086) | 0.000906 (0.000486) |
| RIF | L3 | 12-SNP | 843 | 0.000535 (0.000267) | −0.002306 (0.000720) | 0.000906 (0.000352) |
| INH | L1 | singleton | 572 | 0 (0) | 0.001286 (0.000527) | 0.006638 (0.001919) |
| INH | L1 | sub-lineage | 572 | 0 (0) | 0.001286 (0.001117) | 0.006638 (0.002614) |
| INH | L1 | 12-SNP | 572 | 0 (0) | 0.001286 (0.000527) | 0.006638 (0.002011) |
| INH | L2 | singleton | 4103 | 0 (0) | 0.001053 (0.000114) | 0.000510 (0.000242) |
| INH | L2 | sub-lineage | 4103 | 0 (0) | 0.001053 (0.000120) | 0.000510 (0.000159) |
| INH | L2 | 12-SNP | 4095 | 0 (0) | 0.001052 (0.000177) | 0.000514 (0.000283) |
| INH | L3 | singleton | 868 | 0 (0) | 0.000919 (0.000597) | 0.000321 (0.000210) |
| INH | L3 | sub-lineage | 868 | 0 (0) | 0.000919 (0.001220) | 0.000321 (0.000236) |
| INH | L3 | 12-SNP | 868 | 0 (0) | 0.000919 (0.000615) | 0.000321 (0.000211) |

INH ΔE3 is exactly 0 because the selected point is identity. RIF L1's ΔE3 is smaller than its standard error under every scheme. RIF L2's ΔE3 is larger than its singleton standard error. RIF L3's C1 Brier is worse than B0 by about 0.0023. These are one-fold development figures.

### The 100 resistant-block rule was not changed

Counts are resistant blocks on the fold_L4 source, joined to blocks that were built without phenotypes.

Marin mask, 12 SNPs. RIF L1 has 87 resistant blocks and does not meet 100. RIF L2 has 850 and meets it (1846 of 1847 resistant isolates have a block). RIF L3 has 310. INH L1 has 131, L2 has 1049, L3 has 349. All three INH targets meet 100.

The same RIF L1 failure appears at 25 SNPs (84 blocks on both masks) and on the PE/PPE mask at 12 SNPs (88 blocks). At 5 SNPs, RIF L1 has 100 blocks on the Marin mask and 107 on the PE/PPE mask, so it meets the rule at that threshold.

Sub-lineage blocks meet the rule for nobody. Resistant sub-lineage blocks: RIF and INH L1 have 6, L2 has 13, L3 has 4.

The protocol text used as the Stage 1 example treats L1 as train-only inside the L4 fold, with L2 and L3 as the pseudo-targets. The ≥100 rule, and the Stage 1 pilot, included L1 when the count cleared 100. Both statements are now in the record. The rule was not edited, and L1 was not dropped from this report. Under the 12-SNP Marin mask, RIF L1 would fail the rule and INH L1 would pass it. That split is a result, not a decision.

## T8. Dominant site removed

Descriptive rescore of the probabilities already computed for T7. The oracle was not refit after the drop. The site is the SITEID with the most resistant isolates in that pseudo-target, read from the fold_L4 source.

| Drug | Target | Site dropped | Resistant at that site | Rows left | B0 Brier | E3 Brier | H_E3 | H_oracle |
|---|---|---|---:|---:|---:|---:|---:|---:|
| RIF | L1 | 10 | 35 / 119 | 510 | 0.046548 | 0.046550 | −0.000002 | 0.001056 |
| RIF | L2 | 04 | 448 / 1847 | 3579 | 0.032322 | 0.031752 | 0.000570 | 0.001118 |
| RIF | L3 | 06 | 256 / 370 | 530 | 0.029577 | 0.029107 | 0.000471 | 0.000261 |
| INH | L1 | 04 | 43 / 163 | 397 | 0.044842 | 0.044842 | 0 | 0.007763 |
| INH | L2 | 04 | 449 / 2289 | 3617 | 0.029644 | 0.029644 | 0 | 0.000564 |
| INH | L3 | 06 | 271 / 405 | 545 | 0.030023 | 0.030023 | 0 | −0.000082 |

RIF L3's dominant site on this source is site 06, 256 of 370 resistant isolates. INH L3's is also site 06, 271 of 405. After dropping site 06 from INH L3, the full-target oracle probabilities score slightly worse than B0 on the remainder. The oracle was chosen to improve the full target, including site 06.

The Stage 1 note that L4 RIF-resistant site 05 was 1101/1939 was not recomputed. L4 labels were not read.

## T9. Recipient sealing, throwaway keys only

`core/age_seal.py` encrypts to an X25519 public key. Opening checks an HMAC and then decrypts. A salted SHA-256 commitment can be written without the salt. The salt is not in `commit.json`. The outer runner refuses a missing custodian flag, a commitment mismatch, or a missing private-key path, and then raises `Stage1Boundary` before any sealed read.

Tests in `tests/test_stage2_t9.py` use keys created in a temporary directory. A wrong private key fails authentication. The real key was not used as a test key.

`logs/key_retirement.jsonl` records `data/custodian/seal.key` with `deleted: false` and `existed: true` at 2026-11-10T19:10:53Z. The file is still there. The real folds were not re-sealed. The custodian is still unnamed (U1). Amendment A3.

## T10. Prompt size and call counts

Rendered from the fold_L4 source pack only, one pack per drug, budget 10 and κ 0.25. Fold_L1, fold_L2, and fold_L3 source tables contain L4 labels, so their prompts were not rendered.

No tokenizer is installed. The token figure is characters divided by 4, and a provider tokenizer will differ.

| Drug | Characters | Blocks | Chunks of 20 | Chunks of 40 | Chunks of 60 | Characters / 4 |
|---|---:|---:|---:|---:|---:|---:|
| RIF | 64257 | 127 | 7 | 4 | 3 | 16065 |
| INH | 38359 | 74 | 4 | 2 | 2 | 9590 |

Call counts below are the gap panel's reading of protocol §14, with R = 5. They are not prices. The noise term is the panel's reading of "2 extra," not a quotation presented as exact protocol text. The pilot term is F′ = 4 and p = 2 or 3, written as a range in v.

| | F = 3 | F = 4 |
|---|---:|---:|
| Tier 1 (L, X1, X4) = 2 × F × 3 × R | 90 | 120 |
| Tier 2 (X2, X3, X5, X6, E7) = 2 × F × 5 × R | 150 | 200 |
| Study B, L_k = 50 × 2n × F × 2 drugs | 600 | 800 |
| Study B noise, panel reading | 240 | 320 |
| Pilot = F′ × p × 2 × v × R | 80v–120v | 80v–120v |

No external model was called. The stub made no edits.

## T11. What was tested, and what was not done

Convergence is in T4: zero `ConvergenceWarning`s, and `max_iter` 2000 matches `max_iter` 200.

`python3 -m pytest` covers the Stage 1 suite plus `tests/test_stage2_t1_t2.py`, `tests/test_stage2_t3.py`, `tests/test_stage2_t4.py`, `tests/test_stage2_t6.py`, and `tests/test_stage2_t9.py`. Development packages `models`, `editors`, `features`, `postprocess`, and `pilot` do not call `unseal` or `read_sealed`.

Not done, and why:

- No δ-veto across folds. That calculation was out of scope, and the other folds' source tables contain L4 labels.
- Real folds were not re-sealed, and the symmetric key was not deleted. U1, the custodian, is unset.
- The resistant-block feasibility script was not run. U4 is unset.
- The primary SNP mask was not chosen. U5 stays null. Both masks are in the distance report.
- Prompts for folds L1, L2, and L3 were not rendered.
- The official decoder was stopped after 5 samples.
- No provider tokenizer was available, so the token counts are characters/4.
- The Marin BED came from the GitHub repository that cites the paper. The journal supplement was not downloaded directly.
- Open decisions U1–U11 stay open, including whether δ should change (it was not changed), which mask is primary, which extra secondaries to add, the LLM provider, and what happens if Family A is vetoed.
