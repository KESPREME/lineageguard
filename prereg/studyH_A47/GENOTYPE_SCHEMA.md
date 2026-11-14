# Study H external genotype tables: schema (pipeline tg-v2.1-A47)

Produced by `prod/build_genotype_table.py OUTDIR MANIFEST` after `run_batch.py`. **These tables contain no phenotype or label.** A scorer joins labels only at the single unblinding step.

Reference: H37Rv NC_000962.3. Mutation names follow CRyPTIC v3.4.1 / gumpy conventions, so the frozen Study H feature code (built on CRyPTIC MUTATIONS) can consume them unchanged.

## 1. `genotypes_isolates.tsv`: one row per manifest sample

| Column | Type | Meaning |
|---|---|---|
| sample_id | str | BioSample accession (NCBI cohorts, most BV-BRC) or `bvbrc_<genome_id>` |
| cohort | str | FIND_XDR, SeqTreat, Mexico, Israel, BVBRC_indep |
| kind | str | `reads` (capped ENA FASTQ) or `assembly` (BV-BRC FASTA; only the 5 BV-BRC samples with no ENA FASTQ) |
| status | str | `done`, `failed` or `missing`. Only `done` rows have genotypes; the rest are reported as not genotyped |
| coll_lineage | str | Deepest Coll 2014 lineage with its derived allele present, e.g. `lineage4.3.4.1`. `lineage4.9` = no L4 marker. Descriptive only (banned as a model feature) |
| genome_median_depth | int | Median per-base depth over the whole genome (reads only) |
| genome_breadth_pct | float | % of genome with ≥ 1 read (samtools coverage) |
| genome_frac_ge5x | float | Fraction of genome at ≥ 5× |
| pct_primary_mapped | float | % of primary reads mapped to H37Rv (MTBC proxy; the plan's species check is ≥ 90%) |
| ethA_cov … mshA_cov | float | Fraction of gene + promoter window at ≥ 5× (reads) or covered by exactly one alignment (assemblies). **Positions inside a called deletion are exempt** |
| ethA_min_depth | int | Minimum depth over ethA + promoter, exempt positions excluded |
| mixed_target_sites | int | Target-region sites with minor-allele fraction 0.1–0.9 at depth ≥ 5 (mixed-infection flag) |
| genome_variant_sites | int | Variant records in `genome_sites.vcf.gz` |
| mixed_genome_variant_sites | int | Genome variant records with allele fraction 0.1–0.9. These include PE/PPE and repeat noise, so the scorer must pick a fixed definition before unblinding if it uses this for the plan's het-rate QC |
| n_target_mutations, n_large_deletions | int | Counts of rows in the variants table |
| bytes_downloaded | int | Bytes transferred for this sample |
| pipeline_version | str | `tg-v2.1-A47` |
| qc_pass | bool | A47(c), on the final (full-file if retried) data: Q1 genome ≥5× breadth ≥ 0.90, Q2 target-region ≥5× breadth ≥ 0.98 (large-deletion positions explained), Q3 genome median depth ≥ 15×. False = excluded |
| qc_reasons | str | failing QC rules, `;`-separated |
| target_median_depth | int | median depth over the 5 genes plus promoters, excluding called-deletion positions |
| full_file_retry | bool | A47(b): capped pass failed QC, whole file downloaded and redone |
| whole_mode_genome_ordered | bool | A47(a): genome-ordered FASTQ detected up front, whole file used with no cap |
| pairing_fallback | bool | A47(e): R1/R2 out of lockstep, reads mapped unpaired |
| genome_mixed_sites_015_085 | int | A47(f) REPORT-ONLY: genome-wide sites with 0.15 ≤ FRS ≤ 0.85 at DP ≥ 10. Not an exclusion |

The `qc_pass` column is A47(c): Q1, Q2 and Q3. `scripts/score_external.py` does not apply QC. It scores the genotype rows it is given. The mixed-site count is report-only and is not an exclusion. Assembly rows have no depth fields, so depth QC is not applicable to them and must be reported separately.

## 2. `genotypes_variants.tsv`: long format, one row per isolate × mutation (target genes only)

| Column | Meaning |
|---|---|
| sample_id | joins to the isolates table |
| gene | ethA, ethR, fabG1, inhA, mshA |
| mutation | CRyPTIC-style name: `S266R` (amino-acid change; `!` = stop), `L203L` (synonymous), `c-15t` (promoter, gene-strand bases, negative position), `1292_del_tc` / `837_ins_ga` (indel; gene nucleotide position, gene-strand sequence), large deletion (A47): read-resolved breakpoints give an explicit gumpy token clipped to the gene+promoter window plus `del_<coding fraction>` when ≥ 0.5 (CRyPTIC encoding); unresolved depth calls give `del_<coding fraction>` only. Depth-rule calls are also listed with class `large_deletion_depth_call` (not scorer input) |
| class | missense, synonymous, stop, promoter_snv, indel_coding, indel_promoter, large_deletion |
| source | `small_variant` (bcftools haploid call, QUAL ≥ 20, depth ≥ 3, FRS ≥ 0.75, and ≥ 5 supporting reads) or `depth_rule:<start>-<end>` (large deletion) |

**Absence of a row means reference**, but only where coverage is adequate. Check the per-gene coverage columns: a gene with cov < 1 has uncalled positions, and those are null (CRyPTIC `X`), never wild-type.

Promoter windows: ethA −38, ethR −38, fabG1 −100, inhA −18, mshA −100. Minor alleles (CRyPTIC `Z`/`z`) are not emitted; mixed sites are counted only.

**Large-deletion rule** (pre-specified): ≥ 50 contiguous bases at depth ≤ 1 inside gene + promoter, with genome median depth ≥ 15. For assemblies: ≥ 50 contiguous unaligned bases.

## 3. Per-sample files (OUTDIR/<sample_id>/)

| File | Content |
|---|---|
| `genotype.json` | Source of the tables. Also holds `panel_mutations`: coding variants in 23 other AMR genes, used **only** for bridge validation, never for scoring |
| `regions_all.vcf.gz` | All-sites calls in the 65 target regions (BED `ref/regions.bed`) |
| `genome_sites.vcf.gz` | Genome-wide variant sites, for the tree/mask/dedup in plan §3.2/§4.1 |
| `regions.bam(.bai)`, `regions_depth.tsv.gz` | Target reads and per-base depth |
| `genome_cov.txt`, `depth_summary.txt`, `flagstat.txt` | Genome-wide stats |
| `metrics.json`, `status.json` | Timings, bytes, read-count check, attempts, errors |

`genotypes.sha256` holds the hashes of both tables. It is committed with `ext_predictions.csv` before unblinding (plan §8).

## 4. How a scorer consumes it

1. Filter isolates: `status == done` and `qc_pass` under A47 Q1–Q3. `scripts/score_external.py` does not apply a QC filter.
2. Stage 1: the locked scorer column `stage1` (`R` or `rule_negative`). An ethA stop or frameshift can set `R`. An ethA whole-gene `del_x` sets the LoF feature and does not set `R`. That is the locked rule in `features/studyg.py:170`, not a pipeline error. The WHO catalogue does call that deletion resistant.
3. Stage 2: build the frozen features from Stage-1-negative isolates' ethA/inhA/fabG1 rows (the clade flag uses `genome_sites.vcf.gz` on the pooled tree).
4. Write `ext_predictions.csv` without labels.

## 5. Scorer input: `scorer_input_long.tsv` (matches repo `scripts/score_external.py`, amendment A46, LONG layout)

| Column | Meaning |
|---|---|
| isolate_id | text. BioSample accession; BV-BRC isolates with no FASTQ use their genome_id as text: 1773.40750, 1773.40780, 1773.40720, 1773.40850, 1773.40742 |
| gene | ethA, inhA, fabG1, ethR, mshA only |
| mutation | CRyPTIC grammar (e.g. `S266R`, `c-15t`, `a-11g`, `837_ins_ga`, `1292_del_tc`). Large deletion (A47): explicit clipped token(s) when read-resolved, plus `del_<coding fraction>` when ≥ 0.5; unresolved: `del_<coding fraction>` only. Only QC-passing isolates are written (A47 c). |
| frs | fraction of reads supporting the call (reads, single-record calls); blank for assemblies, large deletions and multi-record codons |
| is_null | always `False`. Uncovered positions are not emitted as rows; the scorer must take coverage from `genotypes_isolates.tsv` |
| is_minor | always `False` (minor alleles are not emitted) |
| source | `reads` or `assembly` |

- An isolate with no calls gets one row with blank gene, mutation, frs, is_null and is_minor.
- Isolates with status ≠ done are omitted here and listed in `genotypes_isolates.tsv`.
- No phenotype column exists. Its sha256 is appended to `genotypes.sha256`.


## Variant filter (A47 d)
Reads: FRS ≥ 0.75 (trained convention, features/matrix.py) and ≥ 5 supporting reads (QC guard), DP ≥ 3, QUAL ≥ 20, for SNPs and indels. Assemblies: unchanged (paftools calls).
