# Cloud brief: Study H (ETH), for the Grok coding agent

**Spec:** `/workspace/lineageguard/StudyH_Plan_v1.md`. Copy it into the repo as `prereg/StudyH_Plan_v1.md`. Where this brief and the plan differ, the plan wins.

**Context:**
- `Gemini7_CrossCheck.md` (what was accepted and rejected);
- `PostG_GapResearch.md` (corrected; §0 Errata);
- `postg_sources/` (diag scripts, `genotype_pcs20.csv`, `ext/` metadata);
- `studyH_sources/` (power).

**Data:**
- CRyPTIC v3.4.1, box copies in `data_g/`, same MD5s as `StudyG_CloudBrief.md`.
- `MUTATIONS.parquet` is genome-wide: 3,909 genes, 53,984 isolates.

## Hard rules (stop immediately if any would be broken)

- **Sealed INH/RIF outer labels stay closed.** Never decrypt, list or load any `*.lgseal.age2` file or the custodian bundle.
- **External labels stay closed until step D.**
  - Files with external phenotypes (`ncbi_eth_table.csv`, `bvbrc_binary_nonCRyPTIC.csv`, `bvbrc_eth_lab*.{csv,json}`, `ncbi_bs_eth.xml`) may be used **only for accession lists** in step C. Read only the accession columns.
  - Before step D, write a helper `ext_accessions.csv` that holds accessions and cohort only, no phenotype. Do it with a script that never prints or stores the phenotype columns.
- **No external read download without the user's explicit OK.** Steps A and B need no download.
  - Step C requires a line in AMENDMENTS (A46) quoting the user's approval message and its date and time in IST.
  - Public ENA/SRA only. No accounts, no sign-ups, no contact with data owners or anyone else.
- **No tuning on external data.** τ, s, C, features, mask thresholds, QC thresholds and the tree software are fixed at the tag.
- **Unlisted variants are never treated as neutral.** Clade-restricted alleles get their own learned term, never weight 0.
- **Banned features:** katG, rpoB, other drug phenotypes, lineage/sublineage labels, PCs (PCs are allowed in FC4 only).
- **No causal or clinical wording.** Part-2 CRyPTIC numbers are labelled "post-hoc-informed development (after Studies F and G)".
- **Never edit a pre-registered number after a tag.** Changes need a new dated amendment (A48, …) committed before the affected code runs.
- **No numbers without evidence.** Every number traces to an output file in the repo.

## Step A. O0 housekeeping (CRyPTIC only; no external data)

Write outputs to `outputs/studyH/O0/`.

**A1. Missing Study G sensitivity analyses** (plan §6.5), using the frozen Study G code and seeds:
- s = 0.01 and s = 0.02;
- C13 target-quantile variant;
- expected-value tie credit (instead of the seeded random draw).

Output `G_sensitivity.csv` per fold: rung, τ, tie probability, rescued R/S, Δsens, Δspec, CIs. Label it "pre-registered sensitivity, reported late".

**A2. Per-isolate L2 audit dump** (outer fold L2, frozen B2 model, no refit). Write `L2_isolate_audit.csv` with these columns:
- isolate_id, site, lineage, sublineage, y_ETH, stage1_call;
- each B2 feature (LoF weighted, promoter class, rare non-synonymous count);
- the list of ethA alleles, a clade-marker flag for S266R / N345K / A381P / P334A, and the marker id;
- the outer score, τ, tier (ABOVE / TIED / BELOW), the tie probability (0.5734), the RNG draw, and the rescued call.

Then cross-tabulate rescued R/S by stratum:

| Stratum | Content |
|---|---|
| 1 | marker only |
| 2 | marker + other allele |
| 3 | non-marker missense only |
| 4 | LoF or promoter |
| 5 | other |

Report whether the hypothesis holds that τ sat on the single-rare-missense tier. If the CSV cannot reproduce 92 R / 366 S rescued, stop and report.

**A3. FC4** (plan §3.5), on the 9,281 rule-negatives, from `MUTATIONS.parquet`:
- **Kinship:** the core SNPs at 0.5–99.5% (reproduce the 10,337 from `postg_sources/pcs_postG.py`), excluding AMR loci. pyseer `--lmm` with a similarity matrix from those SNPs.
- **Firth logit:** PC1–20 (`genotype_pcs20.csv`) plus collapsed site indicators (sites with < 30 rule-negatives merged into "other").
- **Exposures:** (i) any convergent rare ethA non-synonymous variant, (ii) the continuous score without clade terms. Run each with and without the mask; the mask comes from step B's tree.
- **Order:** step B's tree and mask code must be written first, but FC4 must not use the Stage-2 locked model.

Write `FC4.csv` and `FC4_report.md`.
- **Pass:** β > 0 with one-sided p < 0.025 in both models for exposure (i) masked, and positive slopes in L2 and L4.
- **On failure:** stop after writing the Part 1 report. Do not run steps C or D.

## Step B. Freeze Study H and tag (CRyPTIC only)

1. **Tree and mask** (plan §3.2):
   - Core SNP alignment for all CRyPTIC L1–L4 isolates in the cohort. Build the tree with IQ-TREE 2 `-fast` or FastTree. Record the version.
   - If more than 12,000 isolates, subsample 5,000 stratified by sublineage (seed 20261114) and place the rest with UShER.
   - Compute Fitch m(v) and c(v) for every uncatalogued ethA non-synonymous allele.
   - Flag clade-restricted alleles: m = 1 and c ≥ 10.
   - Also compute the kNN variant: k = 20 in PC1–20, median neighbour frequency ≥ 0.5.
   - Write `mask_cryptic.csv`.
2. **Locked model** (plan §3.3–3.4): penalized logistic with L2 penalty, C = 1, on all rule-negatives, using the split features. Also fit the unsplit comparator for H2 and the GEMME and kNN sensitivity models (only if GEMME runs offline from public code; otherwise drop the GEMME variant and record that in A45).
   - τ = the maximum over L1–L4 of the 0.99 quantile of rule-negative S scores.
   - Save the models (joblib), the feature code and the τ values, and record their sha256.
   - Report the CRyPTIC descriptives under the post-hoc label: coefficients, per-lineage realised spend, and an internal refit leaving one lineage out (descriptive).
3. **Write AMENDMENTS A45:**
   - Study H pre-registration: Part 1 (the G failure) + Part 2 (PGFR), with the plan hash, model hashes, τ, the honesty statement (plan §0), and the FC4 outcome;
   - the pipeline choice for step C, with container digests: clockwork (github.com/iqbal-lab-org/clockwork), minos, and the reference and mask files used by CRyPTIC;
   - the QC thresholds and dedup thresholds.
4. **Commit and tag `studyH-plan`.** Report the commit SHA and the time in IST.

## Step C. External reads and variant calling (only after the user's OK; recorded as A46)

**C1. Accession lists:**
- Build them from ENA filereports already in `postg_sources/ext/ena_PRJNA*.tsv`, plus fresh ENA `filereport` calls (`result=read_run`, fields `run_accession,sample_accession,instrument_platform,library_strategy,fastq_ftp,fastq_md5,fastq_bytes`).
- **Keep:** ILLUMINA + WGS runs only. Drop AMPLICON, OTHER and nanopore.
- **Cohorts:**
  - PRJNA1087582, PRJNA1160005, PRJNA1260069, PRJNA957554 (labelled samples only, selected by BioSample list without reading the phenotype);
  - BV-BRC 133 runs (`bvbrc_binary_nonCRyPTIC.csv`, accession column only; 6 records list several SRR runs, so merge them per sample);
  - PRJNA343736, the 559 Farhat samples.
- **Expected counts (from metadata):** 913 + 133 + 559 = **1,605 samples**.

**C2. Download:**
- Via ENA FTP or Aspera, with MD5 checks.
- **Total about 1,013 GB of gzipped FASTQ:** NCBI labelled 711.4 GB, BV-BRC 131.1 GB, Peru 171.0 GB (sums of ENA `fastq_bytes`).
- Stream in batches of about 50 samples and delete each FASTQ after its VCF and QC pass. Peak scratch: about 50 samples × ~0.7 GB raw plus intermediates, so **about 0.2 TB** (assumption).

**C3. Bridge set (only if not using clockwork):**
- 100 CRyPTIC isolates with public reads, random with seed 20261114 and stratified by lineage, run through the same pipeline.
- ethA/inhA/fabG1/ethR calls must be ≥ 99% concordant with `MUTATIONS.parquet`. The bridge reads are about 0.07 TB more (assumption: ~0.7 GB per sample).

**C4. Variant calling:**
- clockwork `variant_call` (H37Rv NC_000962.3, CRyPTIC mask), then minos adjudication.
- Convert to the CRyPTIC MUTATIONS schema with the same gene and position conventions.

**C5. QC** (thresholds from A45):
- MTBC ≥ 90%;
- median depth ≥ 15×;
- ≥ 95% of the genome covered;
- ethA/ethR/inhA-promoter ≥ 5×;
- het rate < 1%.

Assign Coll lineages.

**C6. Dedup and mask:**
- SNP distances, external vs CRyPTIC and external vs external.
- Drop external isolates ≤ 2 SNPs from CRyPTIC; collapse external ≤ 2-SNP pairs (keep the higher depth); flag ≤ 12; build 12-SNP clusters.
- Place external isolates on the frozen tree (UShER), recompute m(v) and c(v) on the pooled tree, and write `mask_pooled.csv`.

**C7. Score and lock the predictions:**
- Apply the WHO v2 rule and the locked Stage-2 models, with frozen coefficients and τ.
- Write `ext_predictions.csv` (accession, cohort, QC, dedup, cluster id, stage1, all scores, the call at τ). **No labels.**
- Commit it with its sha256.
- Report the gate S2/S3 pre-unblinding counts (≥ 400 R + ≥ 300 S cannot be known without labels, so report the QC-passing totals per cohort and the ≥ 600 rule-negative proxy).

**C8. DST methods:** extract the DST method and ETH critical concentration for each cohort from the publications or BioProject text, and record them in **A47** before step D. Do not open labels to do this.

**Compute estimate (assumption, not measured):**
- clockwork with minos on a ~4.4 Mb genome at typical depth: assume 0.5–1.5 CPU-hours and ≤ 16 GB RAM per sample.
- For 1,605 samples that is **about 800–2,400 CPU-hours**, so about 1–3 days on 32–64 cores.
- Tree placement and SNP distances: tens of CPU-hours (assumption).
- Download time: about 1 TB at 100 MB/s ≈ 3 hours; at 10 MB/s ≈ 1.2 days.
- Measure the real per-sample cost on the first batch of 20 and report it before scaling up.

## Step D. Unblind once (after the `studyH-plan` tag and the predictions commit)

1. Verify that the hashes of the tag and `ext_predictions.csv` match.
2. Join the binary labels (and the Peru MICs) **once**, with a script that logs the time (IST) and the hash.
3. Run H1 → H2 → H3 in fixed sequence (cluster bootstrap, 2,000 draws, seed 20261114).
4. Then run the secondaries:
   - per cohort and per DST method;
   - per lineage;
   - the Peru MIC analysis;
   - O2 with Sens_min = 0.70;
   - kNN and GEMME;
   - the ≤ 12-SNP exclusion;
   - the "possibly in WHO v2" split.
5. Apply the S3 rule: if rule-negative R < 40 or rule-negative S < 200, report descriptively only.
6. Write `outputs/studyH/StudyH_REPORT.md`:
   - Part 1 (the G failure, with A1/A2);
   - Part 2 (locked rule, FC4, the external results with every gate);
   - all deviations.

   Use non-causal wording. Do not claim clinical validation.
7. No re-runs that change anything locked. Any extra analysis is labelled exploratory.

## Report back after each step

Give the commit SHA, the files written, the key numbers with their file paths, and any stop condition hit. Times in IST.
