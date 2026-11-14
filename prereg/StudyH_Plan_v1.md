# Study H plan v1 (draft, not frozen): Phylogeny-guarded functional rescue for ethionamide, frozen on CRyPTIC and tested once externally

**Status:** DRAFT, 14 Nov 2026 (IST). Freezing it means committing it as `prereg/StudyH_Plan_v1.md` with amendment A45 and the git tag `studyH-plan`. Downloading external reads needs the user's explicit OK first.

**Sources:**
- `Gemini7_CrossCheck.md`: only the parts that survived the cross-check are used;
- `PostG_GapResearch.md` (corrected);
- `postg_sources/` and `studyH_sources/`.

**Labels:**
- Every result is a predictive association. No causal or clinical claims.
- Part 2's CRyPTIC numbers are labelled "post-hoc-informed development (after Studies F and G)".
- Only the external test is confirmatory.

---

## 0. Honesty statement (copied verbatim into the paper)

1. Study G (pre-registered, tag `studyG-plan`) **failed** its primary test, G1. We report it in full in Part 1.
2. The Study H design was chosen **after** we saw CRyPTIC ETH labels in Studies F and G. That includes the sublineage-level carrier counts in `PostG_GapResearch.md` §2.2, which revealed four L2 clade-marker ethA alleles.
   - The phylogenetic mask in §3.2 is computed from genotypes and tree structure only.
   - **Its form was still chosen with label knowledge.**
   - So no CRyPTIC result in Part 2 is evidence of generalisation.
3. The only confirmatory evidence is the single external test (§5). It is locked before any external label is opened, and the labels are opened once.
4. Unlisted variants are never treated as neutral. Clade-restricted alleles keep their own learned term (§3.3).
5. The bound-based label-free cap (option O2) is **not new theory**: compare Blanchard, Lee & Scott 2010, JMLR 11:2973–3009, and Qiu et al. 2026, *Biometrics*, doi:10.1093/biomtc/ujag138. At the real external prevalence it has about 0 power, so it is a secondary analysis only.

## 1. What is new, stated honestly

The literature checks are in `Novelty_LitCheck.md`, `PostG_GapResearch.md` §4 and `Gemini7_CrossCheck.md` §7. We found no published work that combines all of the following for a second-line TB drug:
- a **label-free, tree-based clade-restriction split** of uncatalogued resistance-gene variants;
- a continuous structure- and function-aware rescue score layered on the WHO catalogue rule;
- a **worst-lineage calibrated threshold**;
- a pre-registered external test with the LOLO failure reported alongside.

**This is a gap in what we found, not proof that nothing exists.** The pieces are known:
- phylogenetic convergence (Farhat 2013, doi:10.1038/ng.2747);
- lineage-adjusted bacterial GWAS (pyseer, Lees 2018, doi:10.1093/bioinformatics/bty539; Earle 2016, doi:10.1038/nmicrobiol.2016.41);
- catalogue rules (WHO v2);
- worst-group thinking (Sagawa et al., arXiv 1911.08731).

The contribution is the combination, applied and tested honestly. The paper must not claim a new method class.

## 2. Part 1: transparent report of the pre-registered LOLO failure (Study G)

All numbers come from the repo's `outputs/studyG/` (commit `422b16d8`):

| Item | Value |
|---|---|
| G1 result (intersection-union test: Δsens LB > +0.01 and Δspec LB > −0.03) | FAIL |
| L2 fold | B2 selected; τ −1.4658, tie inclusion probability 0.5734; rescued 92 R / 366 S; Δsens +0.148, Δspec −0.105 |
| L2 realised spend | 366 / 3,124 = 0.117, about 7.8× the s = 0.015 target |
| L3 and L4 | B3 selected; 5 R / 10 S and 5 R / 37 S rescued |

Part 1 also reports these items, which Study G had not reported yet (brief O0):
- the remaining pre-registered §6.5 sensitivity analyses: s = 0.01 and 0.02, the C13 target quantile, and expected-value tie credit. So far only the wild bootstrap is reported, and 274 of its 500 draws were unusable.
- the per-isolate L2 audit (brief a2), which settles how much of the 366 came from clade markers and how much from other features. The best current estimate is an inference: about half from markers.
- the descriptive mechanism of the failure: the source S carrier rate was 0.062 against 0.179 in the L2 target.

## 3. Part 2: the locked rule, frozen on all of CRyPTIC

### 3.1 Data and Stage 1

- **Data:** CRyPTIC v3.4.1, lineages L1–L4, catalogue-F excluded as in Study G, all sites. ETH binary labels. Same MD5s as Study G.
- **Stage 1:** the WHO catalogue v2 ETH Group 1+2 rule, fixed. It is not refitted on CRyPTIC, because CRyPTIC is part of WHO v2's training data and the external test is what matters.
- **Rule-negative isolates** go to Stage 2.

### 3.2 Label-free phylogenetic clade-restriction flag

This is computed from genotypes only, on the **CRyPTIC + external genotype pool**. No external labels are used; external genotypes become available after variant calling and before unblinding.

**Tree:**
- Core SNP alignment: the 10,337 biallelic SNPs at 0.5–99.5% frequency (`pcs_postG_out.txt`), excluding AMR loci (ethA, ethR, inhA, fabG1, katG, rpoB, embB, gyrA, rrs, pncA and their promoters), plus external isolates at the same sites.
- Maximum-parsimony or fast ML tree (IQ-TREE 2 `-fast` or FastTree, chosen at freeze and recorded).
- If the full pool is too large, build the tree on a fixed random subsample stratified by sublineage, then place the remaining isolates on it (UShER or EPA-ng). The software is fixed at freeze.

**Origin count:**
- For each uncatalogued ethA non-synonymous allele v with carrier count c(v), compute the Fitch parsimony origin count m(v).

**Rule:**
- v is **clade-restricted** if m(v) = 1 and c(v) ≥ 10. Otherwise it is **convergent or rare**.
- The thresholds 1 and 10 are fixed now, without any further label lookups.
- Sensitivity variant: a kNN neighbourhood frequency in PC1–20 space (k = 20). v is clade-restricted if, among carriers, the median frequency of v in their 20 nearest non-self neighbours is ≥ 0.5.

**Admitted limitation:** clade restriction is not proof of neutrality. A resistance allele can sit on a single clade, and a neutral one can be homoplastic through recurrent mutation. That is why the allele is split, not deleted (§3.3).

### 3.3 Continuous functional score

This is a penalized logistic model with L2 penalty and C = 1 (fixed, not tuned), fitted once on all CRyPTIC L1–L4 rule-negatives. Features are the Study G B6 features with the split:

| Term | Definition |
|---|---|
| Truncating LoF (position-weighted) and promoter class | As in Study G B1 |
| Count of rare **convergent** non-synonymous ethA alleles | New split term (a) |
| Count of **clade-restricted** non-synonymous ethA alleles | New split term (b). Its coefficient is learned, not fixed at 0. |
| BLOSUM62, AF dosage | As in G B3/B5, computed over the convergent alleles; a parallel term over the clade-restricted ones |
| EthA structure: minimum RSA, minimum distance to binding residues (AF-P9WNF9-F1 v6) | As in G B6, convergent alleles only, with a parallel clade-restricted term |
| Uncatalogued non-synonymous inhA/fabG1-U count | As in G B6 |

**Banned features:** katG, rpoB, other drug phenotypes, lineage or sublineage labels, PCs. PCs are used only in the FC4 diagnostic.

**Not used:**
- B2, because ties produce discrete score blocks.
- GEMME / ESM, except one pre-specified sensitivity model that adds a GEMME score (Laine 2019, doi:10.1093/molbev/msz179).

### 3.4 Threshold

- τ = the maximum over L1–L4 of each lineage's (1 − s) quantile of Stage-2 scores among CRyPTIC rule-negative S, with **s = 0.010**.
- **Why 0.010:** the external specificity leg tolerates at most 7 false rescues among 483 S (`power_H_out.txt`).
- Ties at τ are broken randomly with seed 20261114. With a continuous score, ties should be rare.
- **Internal check (descriptive only):** realised spend per lineage in a refit that leaves one lineage out.

### 3.5 Pre-condition gate FC4 (must pass before any external read download)

Run on all 9,281 CRyPTIC rule-negatives (L1 487, L2 3,256, L3 755, L4 4,783: PREDICTIONS-based counts, `diag_postG_out.txt`):
- pyseer LMM with kinship from the core SNPs, AMR loci excluded;
- Firth logistic regression with PC1–20 plus collapsed site indicators (Firth 1993, doi:10.1093/biomet/80.1.27).

Exposures: (i) any convergent rare ethA non-synonymous variant; (ii) the continuous Stage-2 score excluding clade terms. Both are run unmasked and masked.

**Pass if** β > 0 with one-sided p < 0.025 in both models for exposure (i) masked, and the lineage-stratified slopes are positive in L2 and L4.

**On failure:** stop. Report Part 1 plus FC4 only. No external download.

## 4. External cohorts

All counts come from public metadata (`postg_sources/ext/`). External labels have been **counted but not linked to genotypes**, and no genotype has been generated. Under this plan the labels stay closed until the lock.

| Cohort | Accession | Labelled, with Illumina WGS | Phenotype | Download |
|---|---|---|---|---|
| FIND XDR trial | PRJNA1087582 | 506 (290 R / 216 S) | binary pDST (method and concentration not in metadata; to be taken from the publications) | part of 711.4 GB |
| Seq&Treat Phase II | PRJNA1160005 | 378 (231 R / 147 S); Illumina WGS runs only (the project also has AMPLICON and nanopore runs) | binary pDST | (as above) |
| Mexico | PRJNA1260069 | 21 (2 R / 19 S) | binary | (as above) |
| Israel | PRJNA957554 | 8 (4 R / 4 S) | binary | (as above) |
| BV-BRC independent (4 PMIDs + 6 records without a PMID) | various | 133 (36 R / 97 S) | binary, "Laboratory Method" | 131.1 GB |
| **Primary binary total** | | **1,046 (563 R / 483 S)** | | **842.5 GB** |
| Farhat 2019 Peru | PRJNA343736 | 559 MIC-only | MIC (agar dilution) | 171.0 GB |
| **Excluded:** PRJNA650381 (75 labelled, nanopore-only); Eldholm outbreak (MIC-only, clonal); 12 BV-BRC intermediates | | | | |

**Grand total:** 1,605 genomes, about 1,013 GB of FASTQ (ENA `fastq_bytes`).

### 4.1 Deduplication (genotype-only; before unblinding)

- Pairwise SNP distance on the core alignment, external vs CRyPTIC and external vs external.
- **Drop** external isolates within ≤ 2 SNPs of any CRyPTIC isolate (probably the same isolate or the same patient). Collapse external pairs at ≤ 2 SNPs to one, keeping the higher-depth genome, with the choice blind to the label.
- **Flag** ≤ 12 SNPs (Walker 2013, doi:10.1016/S1473-3099(12)70277-3). A sensitivity analysis excludes everything ≤ 12 SNPs from CRyPTIC. 12-SNP clusters are the resampling units of the cluster bootstrap.
- **WHO v2 training overlap:** not checkable by accession, because WHO's public ETH input uses internal sample IDs (`ext/who_eth_pheno.txt`). Report:
  - the extraction date: 2023-04-25 for WHO v2, against BioProject registration on 2024-03-14 (FIND XDR) and 2024-09-12 (Seq&Treat);
  - that FIND co-led the catalogue;
  - per-cohort results.
  - BV-BRC and Peru isolates predate WHO v2 and may have been in it, so they are reported separately as "possibly in WHO v2".

### 4.2 Variant calling matched to CRyPTIC

- **Primary:** the CRyPTIC/WHO pipeline `clockwork` (variant_call with cortex + samtools, adjudicated by minos), on the H37Rv NC_000962.3 reference with the same mask and versions as CRyPTIC v3.4.1 where documented. The exact versions and container digest are recorded at freeze.
- **If clockwork cannot be run:** document an equivalent (bwa-mem2 + bcftools, or the same minos adjudication) and run it on a **bridge set** of 100 CRyPTIC isolates whose public reads exist. ethA/inhA/fabG1 calls must agree ≥ 99% with CRyPTIC's MUTATIONS table, or the pipeline is not used.
- **QC:**
  - species check: ≥ 90% reads mapping to MTBC;
  - depth ≥ 15× median;
  - ≥ 95% of the genome covered;
  - ethA, ethR and inhA promoter fully covered at ≥ 5×;
  - het-call rate below 1% (a mixed-infection flag).
  - QC is applied blind to labels.
- Lineage assignment uses the same Coll 2014 scheme (doi:10.1038/ncomms5812).

## 5. Endpoints (fixed sequence; each tested only if the previous one passes)

**Analysis set:** external isolates that pass QC and dedup and are Stage-1 rule-negative (WHO v2 rule applied to their calls). For H3, all external binary isolates.

| Order | Endpoint | Test | Pass criterion |
|---|---|---|---|
| H1 (primary) | Within-rule-negative AUROC of the locked score for R vs S | 12-SNP-cluster bootstrap, 2,000 draws, percentile 95% CI | LB > 0.55 |
| H2 | Guard benefit: AUROC of the locked split model minus a locked unsplit model (all alleles pooled, same everything else; frozen at the same time) | paired cluster bootstrap | LB of ΔAUROC > 0 |
| H3 | Binary IUT: overall sensitivity and specificity of (Stage 1 OR Stage-2 score ≥ τ) against Stage 1 alone | paired cluster bootstrap | Δsens LB > +0.01 **and** Δspec LB > −0.03 |

**Margin anchor:** the −0.03 specificity margin stays tied to Kulkarni 2025's ETH trade-off of −3.7 pp, as in Study G. The WHO 2024 TPP asks for ≥ 98% specificity (`role4-who-tpp2024.md` line 1244), and H3 does not claim to meet the TPP.

**Secondary, descriptive only:**
- results per cohort and per DST method (MGIT vs LJ vs agar vs unknown; methods taken from the publications **before** unblinding and recorded in A47);
- results per lineage;
- the Peru MIC analysis: the locked score against log2 MIC, with Spearman correlation and an interval-censored regression;
- O2 label-free cap with π_max from p_rule+ and an assumed Sens_min of 0.70;
- the kNN mask variant; the GEMME variant;
- the ≤ 12-SNP exclusion; the "possibly in WHO v2" subsets.

## 6. Power with the real external counts

The assumptions are labelled; none are measured. The numbers come from `studyH_sources/power_H.py` and `power_H1.py`, using the WGS set of 563 R / 483 S, a 1.25 SE design effect (assumed) and two-sided 95%.

**Expected external rule-negative R** depends on the unknown Stage-1 sensitivity: 169 at 0.70, 113 at 0.80, 84 at 0.85. Rule-negative S is about 449 at an assumed specificity of 0.93.

**H1, AUROC LB > 0.55:**

| True AUROC | Power at n1 = 84 | n1 = 113 | n1 = 169 |
|---|---|---|---|
| 0.60 | 0.21 | 0.25 | 0.33 |
| 0.65 | 0.64 | 0.75 | 0.87 |
| 0.70 | 0.95 | 0.98 | 1.00 |

We have not checked a credible prior for the external within-pool AUROC. Study G's development-fold AUROCs should be read from its outputs before anyone quotes a prior.

**H3, binary IUT:** it needs ≥ 15 rescued R (Δsens ≥ 0.027) and ≤ 7 false rescues.

| Stage-1 sensitivity | Capture of rule-negative R | FPR = 0.010 | FPR = 0.015 |
|---|---|---|---|
| 0.80 | 0.10 | 0.15 | 0.10 |
| 0.80 | 0.15 | 0.67 | 0.47 |
| 0.80 | 0.25 | 0.91 | 0.64 |
| 0.70 | 0.15 | 0.91 | 0.64 |
| 0.85 | 0.15 | 0.25 | 0.18 |

H3 is underpowered unless capture is ≥ 15% and FPR is about 1%. That is why it comes third in the sequence.

**Why O2 is secondary only:** under the O2 cap (K ≈ 6 flags), power for H3 is about 0.

## 7. Minimum sample-size gate and stop rules

| Gate | Rule | Action on failure |
|---|---|---|
| S0 | FC4 passes (§3.5) | Stop; no download. Report Part 1 + FC4. |
| S1 | Bridge-set concordance ≥ 99% (if not clockwork) | Fix the pipeline or stop; no unblinding. |
| S2 | After QC + dedup: ≥ 400 R and ≥ 300 S binary genomes | Report genotype-only descriptives; no confirmatory test. |
| S3 | Before unblinding (genotype-only): ≥ 600 Stage-1 rule-negative external genotypes. After the single unblinding: if rule-negative R < 40 or rule-negative S < 200, H1–H3 are reported descriptively only (pre-specified). | Descriptive report, no confirmatory claim |
| S4 | Labels opened once, after the tag and after predictions are hashed and committed | Any re-opening or change = protocol violation, reported. |
| S5 | No retuning after unblinding: no change to τ, s, features, mask, C or QC | Any post-hoc analysis is labelled exploratory. |

## 8. Order of operations

1. O0 housekeeping: G sensitivity analyses, per-isolate L2 audit, FC4. No new labels are seen except the CRyPTIC labels already used.
2. Freeze: commit this plan as `prereg/StudyH_Plan_v1.md` with amendment A45, fit the locked model on all CRyPTIC, hash the model and code, and tag `studyH-plan`.
3. With the user's OK: download the external reads, call variants, run QC, build the tree on CRyPTIC + external genotypes, dedup, compute the mask (the mask is recomputed with external genotypes, per §3.2, and the locked coefficients are not refitted). Score every external isolate. Commit the predictions file with its sha256. Amendment A46 records the user's download approval; A47 records the DST methods from the publications, before unblinding.
4. Unblind once: join the labels, run H1 → H2 → H3 and the secondaries, and report everything.

**Note on step 3:** recomputing the clade flags with external genotypes changes which external alleles get the clade term. This is label-free and pre-specified. The coefficients stay frozen.
