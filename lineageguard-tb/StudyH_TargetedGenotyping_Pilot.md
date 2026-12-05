# Study H: low-storage targeted genotyping, feasibility pilot

**Date:** 14 Nov 2026, run 19:12–21:05 IST on the box (8 cores, 15 GB RAM). Status: feasibility only, not frozen, not pre-registered.
**Artifacts:** `studyH_targeted/` (scripts, BED, mini-reference, per-sample summaries). Peak box use: 1.8 GB including 1.6 GB of tools; per-sample outputs are about 1.3 MB.

**Rules kept:**
- No external phenotype was opened or linked. Pilot isolates were picked by accession with seed 20261114, using the cohort and PMID only. `ext_accessions.csv` holds accessions and cohort, with no phenotype column. The phenotype column was used only to keep the binary-labelled rows, which is the rule that defined the known 1,046.
- No sealed file was touched.
- Public ENA, BV-BRC and NCBI only, with no accounts.
- CRyPTIC bridge isolates were picked by genotype (carrier of a non-synonymous, promoter or indel variant in ethA/fabG1/inhA/ethR), with seed 20261114. No phenotype was used.

## 1. Assembly availability (1,047 accession rows = 1,046 Illumina-labelled + 1 BV-BRC record with no Illumina run)

| Cohort | Rows | Public assembly | Source |
|---|---|---|---|
| FIND XDR (PRJNA1087582) | 506 | **0** | NCBI Assembly esearch by BioSample and elink biosample→assembly: 0 links. BV-BRC genome by BioSample or SRA run: 0 |
| Seq&Treat (PRJNA1160005) | 378 | **0** | same |
| Mexico (PRJNA1260069) | 21 | **0** | same |
| Israel (PRJNA957554) | 8 | **0** | same |
| BV-BRC independent | 134 | **134** (BV-BRC FASTA via `api/genome_sequence`); 6 also have an NCBI GCA | BV-BRC genome API |

BV-BRC detail:
- 118 have status WGS and 16 Deprecated. The Deprecated FASTA still downloads.
- 128 pass a size and contig sanity check (4.2–4.6 Mb, ≤ 500 contigs). 6 fail, at 6.0–10.4 Mb, which suggests mixed or contaminated samples.
- Median 111.5 contigs, median N50 about 101 kb.
- 5 BV-BRC samples have **no FASTQ in ENA** (read_count 0): genome IDs 1773.40750, 1773.40780, 1773.40720, 1773.40850 and 1773.40742. For these, the assembly is the only public genotype source.

**Data bug found:** `postg_sources/ext/bvbrc_binary_nonCRyPTIC.csv` stores BV-BRC genome IDs as floats, so trailing zeros were lost (1773.40750 → 1773.4075).
- 23 of 134 IDs were affected.
- 21 of them pointed at a *different existing genome*.
- All 23 were re-resolved by SRA/BioSample (`fixids.py`). After the fix, 134/134 match by accession.
- The Study H cloud brief must read this column as a string.

**So assemblies cover only 134 of 1,047 rows (13%).** For the 913 NCBI-cohort isolates, reads are the only route.

## 2. Target region set (`studyH_targeted/ref/regions.bed`, 65 regions, 27,371 bp)

| Block | H37Rv NC_000962.3 (0-based BED) | Why |
|---|---|---|
| ethA–ethR, ±1,000 bp | 4,325,003–4,329,199 | Stage 1 (ethA LoF expert rule, ethA promoter) and Stage 2 (ethA alleles, structure features, ethR) |
| fabG1 promoter–fabG1–inhA, ±300 bp | 1,672,840–1,675,311 | Stage 1 (fabG1 c-15t etc., inhA coding) and Stage 2 (uncatalogued inhA/fabG1) |
| mshA, ±300 bp | 575,048–577,090 | Stage 2 candidate locus |
| Coll 2014 barcode, 62 SNPs ±150 bp | (from `fast-lineage-caller/snp_schemes/coll.tsv`; all 62 reference alleles checked against H37Rv) | Lineage assignment |

- In CRyPTIC v3.4.1 EFFECTS, the WHO v2 ETH catalogue (WHO-UCN-GTB-PCI-2023.5) touches only ethA, fabG1 and inhA, so the set covers Stage 1 fully.
- The gene-plus-promoter positions compared with CRyPTIC total 5,412 bp. Promoter windows: ethA and ethR −38, fabG1 −100, inhA −18, mshA −100.
- Mini-reference: `ref/mini_ref_regions.fa`, extracted with samtools faidx. **Reads are mapped to the full genome**, not the mini-reference, so off-target reads cannot pile into the targets.

**Important design point found while reading the plan:** Study H needs more than the targets.
- The tree, mask and dedup (§3.2, §4.1) need the 10,337 core SNP sites genome-wide.
- QC needs genome-wide depth and breadth.
- So the pipeline maps each read set to the full genome **transiently**. It keeps:
  1. the reads in the target regions (BAM);
  2. a genome-wide variant-sites VCF (about 50–60 KB);
  3. per-base target depth;
  4. genome-wide coverage stats.

  It then deletes the full BAM. Storage stays at about 1.3 MB per sample.

## 3. Pilot: external isolates

### 3a. Assemblies (5 BV-BRC; one per PMID group, seeded)

minimap2 `-cx asm5 --cs` against full H37Rv, then `paftools.js call -l1000 -L1000`.

| Genome | Bytes | Contigs | Download s | Align+call s | Target bp covered exactly once |
|---|---|---|---|---|---|
| 1773.23416 | 4.40 MB | 99 | 1.4 | 0.6 | 100% |
| 1773.18430 | 4.41 MB | 170 | 0.9 | 0.6 | 100% |
| 1773.50669 | 4.37 MB | 103 | 1.0 | 0.6 | 100% |
| 1773.42173 | 4.39 MB | 148 | 1.0 | 0.6 | 100% |
| 1773.202 | 4.49 MB | 18 | 0.7 | 0.8 | 100% |

**Assembly vs reads, same isolate:**
- 1773.42173 vs ERR4797852: target calls are identical (ethA a-11g, fabG1 c-15t, mshA A187V).
- 1773.18430 vs ERR1035204: identical (no target variants, both L4.3.4.1).
- Genome-wide SNPs in single-copy aligned regions (reads: depth ≥ 3, allele fraction ≥ 0.9): 1,347/1,402 and 815/864 of the assembly SNPs were recovered by reads (96.1% and 94.3%), with 8 and 14 read-only SNPs.
- I spot-checked 6 assembly-only SNPs from the first pair. 5 were present in the read calls at depth 4–9, and one site had only a read-called indel. The other 49–55 were not checked one by one.

**Implication:** assembly and read genotypes are not interchangeable for SNP-distance dedup. Use one source per analysis, or mask.

### 3b. Streamed reads (5 external + 2 BV-BRC used for the assembly cross-check)

**Method (final version, `stream_one.frozen.sh`):**
1. From ENA `fastq_bytes`, `read_count` and `base_count`, compute N read pairs for about 60× depth, plus the leading byte range needed (+4% + 2 MB).
2. Download only that byte range over HTTPS: `curl -f`, resumable `-r` ranges, stall abort below 100 KB/s for 20 s, up to 8 retries. It is held as a transient temp file.
3. `gzip -dc | head`, then `bwa mem` against full H37Rv, then `samtools sort`.
4. Keep the regions BAM and summaries (§2).
5. `bcftools mpileup -q20 -Q20 | call -m --ploidy 1 | norm`, genome-wide sites and all target sites.
6. Delete the temp file and the full BAM.

**Why the first version was replaced:** v1 piped `curl` straight into `bwa`.
- 2 of 7 streams were silently truncated by dropped connections. SRR28351289 got 148,202 of 876,464 pairs (8× median depth), and ERR1035204 got 507,712 of 1,310,357.
- One v2 attempt without `-f` got a corrupt file start and produced 0 pairs.

A production pipeline **must** check pairs obtained against the cap and the gzip integrity. v1 outputs are kept in `/workspace/tg/pilot_v1` for the record.

**Measured per sample** (all 12 read runs: 7 external + 5 bridge):

| Metric | Min | Median | Mean | Max |
|---|---|---|---|---|
| Bytes downloaded | 102 MB | 160 MB | 158 MB | 247 MB |
| Share of the full FASTQ downloaded | 0.22 | — | — | 1.0 (ERR4828229 had only 49× in total) |
| Download throughput per stream | 0.36 MB/s | 1.36 MB/s | 1.22 MB/s | 1.84 MB/s |
| CPU (user+sys, all steps) | 109 s | 121 s | 124 s | 165 s |
| Wall per sample | 121 s | 172 s | 236 s | 422 s (network-bound) |
| Max RSS | — | about 0.75 GB | — | — |
| Stored per sample | 0.92 MB | 1.29 MB | 1.27 MB | 2.08 MB |

**External read pilot detail:**

| Run | Cohort | MB | Genome median depth | ≥ 5× genome | Primary mapped | Min target depth | ethA ≥ 5× | Target calls | Coll |
|---|---|---|---|---|---|---|---|---|---|
| SRR24222947 | Israel (MiSeq) | 102.0 | 58 | 98.3% | 99.00% | 13 | 100% | ethA S266R | L2.2.1 |
| SRR28351289 | FIND XDR | 156.7 | 47 | 98.5% | 99.28% | 4 | 100% | ethA Y276H, fabG1 c-15t, mshA A187V | L2.2.1 |
| SRR28351297 | FIND XDR | 163.4 | 53 | 99.0% | 99.85% | 9 | 100% | mshA A187V | L2.2.1 |
| SRR30673514 | Seq&Treat | 163.1 | 56 | 99.2% | 98.59% | 27 | 100% | ethA 837_ins_ga | L2.2.1 |
| SRR33542748 | Mexico (NovaSeq) | 133.9 | 59 | 99.4% | 99.50% | 34 | 100% | none | L4.4.1.1 |
| ERR4797852 | BV-BRC (NextSeq) | 163.0 | 57 | 98.6% | 98.96% | 12 | 100% | ethA a-11g, fabG1 c-15t, mshA A187V | L2.2.1.1 (assembly) |
| ERR1035204 | BV-BRC (MiSeq) | 247.4 | 53 | 98.5% | 95.36% | 25 | 100% | none | L4.3.4.1 |

- The mixed-site count (target sites with an allele fraction of 0.1–0.9 at depth ≥ 5) was 0 in every sample.
- Genotypes only. No external label was linked.

## 4. Bridge mini-run (5 CRyPTIC isolates, same method)

| Run | CRyPTIC sublineage | CRyPTIC target mutations (non-null) | Ours | WHO-v2 ETH prediction (CRyPTIC PREDICTIONS vs ours) | Coll call |
|---|---|---|---|---|---|
| ERR5918094 | 4.3.2.1 | ethA 1292_del_tc | identical | R / R | 4.3.2.1 |
| ERR4828229 | 2.2.3 | ethA S266R | identical | U / U | 2.2.1 (Coll 2014 has no 2.2.3) |
| ERR9029373 | 4.1.1.3 | fabG1 c-15t | identical | R / R | 4.1.1.3 |
| ERR4797551 | 2.2.7 | fabG1 c-15t, mshA A187V | identical | R / R | 2.2.1 (Coll 2014 has no 2.2.7) |
| ERR13261679 | 4.3.3 | none | none | S / S | 4.3.3 |

**Result:**
- Per variant: 6/6 exact, including a strand-correct 2-bp frameshift deletion. No extra calls and no missed calls over 27,060 gene+promoter positions (5 × 5,412). No CRyPTIC null or minor rows were present in these isolates.
- Per isolate: 5/5 agree on the WHO ETH prediction.
- Our prediction uses the R/S/U map read from CRyPTIC's own EFFECTS (3,345 ETH mutations, none ambiguous), plus the ethA stop/frameshift expert rule for unseen alleles.

**This is too small to prove ≥ 99%.** With 0/5 discordant, the 95% upper bound (rule of three) is 60% per isolate. It shows the method works, not that it meets the gate.

**One QC finding:** ERR5918094's real 2-bp ethA deletion gives depth 0 at 2 positions, so ethA ≥ 5× covers only 99.86% of the gene. The plan's "ethA fully covered at ≥ 5×" QC rule would fail a true deletion carrier. The rule should exempt positions inside a called deletion.

## 5. Extrapolation to the labelled external set

The model uses each run's ENA metadata: bytes needed = fastq_bytes × min(1, depth × 4.41 Mb / base_count) × 1.04 + 4 MB (`results/extrapolation_per_sample.csv`). 1,041 runs have ENA FASTQ; the 5 BV-BRC samples without FASTQ are assembly-only.

| Cohort | n with FASTQ | Full FASTQ GB | Need at 60× | Need at 40× | Median full depth |
|---|---|---|---|---|---|
| FIND XDR | 506 | 436.7 | 81.9 | 55.3 | 329× |
| Seq&Treat | 378 | 256.8 | 58.8 | 39.7 | 269× |
| Mexico | 21 | 16.7 | 2.8 | 1.9 | 405× |
| Israel | 8 | 1.2 | 0.8 | 0.6 | 101× |
| BV-BRC | 128 | 131.1 | 27.1 | 18.3 | 184× |
| **Total** | **1,041** | **842.5** | **171.4** | **115.7** | |

Check: 913 NCBI-cohort runs × the measured mean of 158 MB ≈ 144 GB, close to the 144.3 GB modelled for them.

**Recommended route (assembly first, then reads):**

| Item | Estimate | Basis |
|---|---|---|
| BV-BRC 134 by assembly | about 0.6 GB transfer, under 1 CPU-min | measured 4.4 MB and about 1.6 s each |
| Reads for the 6 BV-BRC assemblies that fail sanity | ≤ 0.2 GB extra | model |
| 913 NCBI-cohort isolates by capped reads at 60× | **about 144 GB transfer** (97 GB at 40×), against 711 GB of full FASTQ | model, matches measured mean |
| CPU | about 913 × 124 s ≈ **31 CPU-h** | measured; the plan assumed 800–2,400 CPU-h for clockwork |
| Bridge, 100 isolates | about 16 GB transfer, about 3.5 CPU-h | measured mean |
| Kept storage | about 1.3 MB × 1,150 ≈ **1.5 GB** total | measured |
| Transient disk | ≤ 0.25 GB per concurrent sample | measured temp file ≤ 247 MB + BAM ≈ 0.1 GB |
| Wall time | network-bound. One stream at the measured 1.36 MB/s median takes about 31 h for 160 GB. With 4 parallel streams, about 8 h **if** bandwidth scales (not measured) | measured per-stream rate |

So it fits a 5 GB box: 1.6 GB tools + 1.5 GB results + 1 GB transient at 4-way parallel. The tree, UShER placement and SNP distances are not costed here.

## 6. Recommendation

1. **Use the assembly first for BV-BRC (134)**, with reads for the 6 that fail sanity. Then use **capped, range-limited reads for all 913 NCBI-cohort isolates**, because none has an assembly. Cap at 60×: the 40× option saves 55 GB, but the target depth minimum was already 4–13× in some 60× samples.
2. **Use one genotype source per isolate for dedup and tree work.** Assembly vs reads genome-wide SNP agreement was only 94–96%. Assemblies for the 128 BV-BRC isolates with FASTQ could also be replaced by reads (27 GB more) to keep the whole external set on one pipeline. I lean that way for the confirmatory set, and assemblies only for the 5 with no FASTQ.
3. **Bridge size: 100, not 50.** At about 160 MB each it is cheap. Pick it by genotype with seed 20261114:
   - ≥ 60 isolates carrying a non-synonymous, indel or promoter variant in ethA/fabG1/inhA;
   - ≥ 10 ethA indels;
   - ≥ 5 large ethA deletions (CRyPTIC `del_0.x`);
   - 20 random.

   With 0 discordances among 100, the per-isolate upper bound is 3%. To show per-variant ≥ 99% with 95% confidence you need ≥ 299 concordant variants with no errors, so count every variant: synonymous, mshA, the Coll positions, and the core SNP sites as a secondary.

   **Proposed gate:** (a) per-variant concordance ≥ 99% across ≥ 300 compared target variants; (b) WHO ETH prediction agreement ≥ 99/100; (c) every large ethA deletion detected. If a bridge on assemblies is wanted, also run ≥ 25 CRyPTIC isolates that have BV-BRC assemblies.
4. **Mandatory pipeline checks:**
   - pairs obtained = cap;
   - gzip integrity;
   - `curl -f` with resume;
   - stall abort;
   - the deletion-aware ethA QC exemption;
   - read BV-BRC genome_id as a string.

## 7. Limits

- **Assemblies:**
  - no depth or allele fraction, so no mixed-infection or minor-allele detection, and the het QC (< 1%) cannot be applied;
  - indels in homopolymers or GC-rich repeats are less reliable;
  - a large ethA deletion shows up as unaligned sequence, not as a call. Unaligned target bases must be treated as "not callable or deleted", never as reference;
  - genome-wide QC (≥ 95% covered, ≥ 15× depth) is not defined.
- **ethA deletions from reads:** small deletions were called correctly (1 bridge case). Large `del_0.x` deletions were not tested. Detection would rest on target depth (the region depth file is kept), and needs a rule fixed before the run.
- **Mixed infections:** haploid calling with a ≥ 0.9 allele-fraction requirement drops mixed sites. Mixed sites are counted separately, but none of the 12 samples had any, so the flag is untested. CRyPTIC encodes minors as Z/z; our minor encoding is not yet mapped to theirs.
- **Pipeline not clockwork:** bwa-mem + bcftools, not cortex/minos. Indel representation can differ from CRyPTIC/gumpy (indels were matched exactly here, with a ±10 nt fallback that was not needed). The plan's §4.2 bridge clause applies.
- **Leading reads only:** read order in a FASTQ is by flowcell tile, not genome position, so a leading subset is effectively random by position. Early tiles can have slightly lower quality. Not measured.
- **ENA metadata quirk:** for some runs, ENA `read_count` counts reads rather than pairs, so the cap was nominally 2×. Achieved depth was still 47–63× because the byte range was sized from bytes per read. Production should size by base_count and check the achieved median depth.
- **Small pilot:** 7 external + 5 bridge read runs and 5 assemblies. CPU times are from one 8-core box, with some overlap between runs, and RUSAGE_CHILDREN may slightly undercount piped children.
- **Plan coverage gap:** the WHO v2 training-set overlap and the DST methods (A47) are untouched by this pilot.

## 8. Proposed amendment text (draft A48; to be committed before any external download, after the user's OK, as plan §8 step 3 requires)

> **A48: Low-storage genotyping pipeline (replaces the clockwork-primary route in §4.2 for the external set).** External genotypes come from: (i) BV-BRC assemblies only for the 5 BV-BRC isolates with no public FASTQ (genome_id read as a string; IDs listed in the pilot report), mapped with minimap2 `-cx asm5` and called with paftools (-l1000 -L1000), with unaligned target bases treated as not callable; (ii) for all other external isolates, ENA FASTQ restricted to the leading byte range that yields about 60× of H37Rv (NC_000962.3), mapped with bwa-mem 0.7.19 to the full genome and called with bcftools 1.x (`mpileup -q20 -Q20 -a AD,DP | call -m --ploidy 1 | norm`; a variant needs FRS ≥ 0.9). Raw FASTQ and full BAMs are deleted after each sample. Kept per sample: target-region BAM (BED `regions.bed`, sha256 recorded), genome-wide variant-sites VCF, per-base target depth and genome coverage stats. A sample is valid only if pairs obtained = cap (or the whole file) and the gzip stream is intact. QC (§4.2) is unchanged, except that "ethA/ethR/inhA promoter ≥ 5×" exempts positions inside a called deletion, and a large-deletion rule (≥ 50 contiguous ethA bases at 0× while flanks are ≥ 15×, called as an ethA deletion) is fixed now. The bridge (§4.2/C3) is 100 CRyPTIC isolates selected by genotype (≥ 60 target-variant carriers, ≥ 10 ethA indels, ≥ 5 large ethA deletions, 20 random; seed 20261114). Pass if per-variant target concordance is ≥ 99% over ≥ 300 variants, WHO-v2 ETH prediction agreement is ≥ 99/100, and every large deletion is detected; otherwise fix the pipeline or stop, with no unblinding. Tool versions and conda environment hashes are recorded at the tag. This amendment changes no model, threshold, mask or endpoint.

## Files

- `studyH_targeted/scripts/`: `make_acc.py`, `ncbi_asm.py`, `fixids.py`, `stream_one.frozen.sh`, `run_stream.py`, `annotate.py`, `compare_bridge.py`, `summarize.py`, `asm_cov.py`, `batch3.sh`
- `studyH_targeted/ref/`: `regions.bed`, `mini_ref_regions.fa`, `coll.tsv`
- `studyH_targeted/results/`:
  - `ext_accessions.csv` (no phenotype), `bvbrc_assembly_status.csv`, `ncbi_assemblies.csv`, `bvbrc_ena.tsv`;
  - `pilot_summary.json`, `bridge_summary.json`, `bridge_compare.json`;
  - `asm_*.txt/tsv`, `extrapolation_per_sample.csv`.
- Per-sample outputs (BAM/VCF): `/workspace/tg/pilot`, `/workspace/tg/bridge`, `/workspace/tg/pilot_asm`. Tools: `/workspace/tg/mamba`.
