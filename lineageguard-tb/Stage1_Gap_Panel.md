# LineageGuard-AMR: Stage 1 Gap Panel

**Project:** LineageGuard-AMR (Nipun Gupta, Moksh Maheshwari; guide Dr. A Robert Singh).
**Date:** 10 Nov 2026, panel run 23:31–23:46 IST (UTC+5:30).
**Inputs read:** `STAGE1_REPORT.md` (in full), `LineageGuard_Protocol_v2.md` (in full, in three chunks), plus section headings and the relevant parts of `Gemini_Critique_Assessment.md` and `LineageGuard_Senior_Review.md` §C/D. The code is in the Origin repo `nipun-gupta/tmp-7983f18cbb93bd4d`. I could not clone it, so every statement about the code comes from the report and is marked **[report]**.

## Method note (read first)

- **One agent wrote all five roles.** I did not launch five separate agents. Each role below is a separately labelled section I wrote under that role's brief. The cross-critique round is also mine: I re-read each role's findings from the other roles' viewpoints. This is a structured self-review, not independent expert review.
- **Evidence labels.** **[O]** means observed in a primary source this session, with URL and access date (all accessed 10 Nov 2026 IST). **[report]** means a figure from `STAGE1_REPORT.md`. **[P]** means a statement in Protocol v2. **[C]** means my arithmetic on report figures. **[I]** means inference or a design opinion. **UNVERIFIED** means I could not confirm it.
- **No sealed data was touched and no LLM was called.** My live checks downloaded only public files: the Zenodo record metadata, the CRyPTIC `DATA_SCHEMA.pdf`, the WHO publication page, and the two WHO annex workbooks from IRIS. They are stored in `/workspace/lineageguard/panel_sources/`. I analysed only the WHO workbook, which contains no CRyPTIC labels for this cohort, and computed nothing from CRyPTIC phenotypes.

## 0. Headline findings

1. **Critical: on INH, E3 is a forced-edit strawman.** E3's Stage 1 grid has no "no edit" point. Every point is a threshold in {2, 3} times a multiplier in {0.5, 0} at B = 10 [report]. For INH the selected E3 (macro-Brier 0.052232) is worse than B0 (0.046431) [report]. A do-nothing LLM, the stub L, would therefore have beaten E3 by **0.005801** macro-Brier on this dev fold [C]. That is above the δ floor of 0.005. Under the current design, an LLM that only abstains could be scored "superior, practically important" against D\*. This has to be fixed before Freeze 1.
2. **The headroom veto cannot be applied yet, and tweaking δ now is a forking path.** Only the L4-held-out fold's source has been piloted. Protocol §12.4 takes the median across *all* folds and pseudo-targets. On this fold, median oracle ΔBrier is 0.000997 for RIF and 0.002326 for INH [C, from report]. Both are under the 0.005 floor. A purely relative rule (5% of B0 macro-Brier for INH = 0.002322) would *just* let INH through, by 0.000004 [C]. Any change to δ is therefore outcome-informed. If it is made, it must be logged as a dev-phase amendment.
3. **A probable catalogue-mapping hazard.** I checked this on the official workbook, but the key question about CRyPTIC tokens is still UNVERIFIED. WHO 3rd ed. names fabG1 changes in **inhA-upstream coordinates**: "inhA … Includes fabG1, which is analysed on the nucleotide level" [O, Gene_Coordinates sheet]. Group 1 `inhA_c.-154G>A` sits at genomic position 1674048, which is the synonymous fabG1 c.609G>A (L203L) [O + C]. Ando et al. showed this change confers INH resistance [O]. Group 1 `inhA_c.-777C>T` at 1673425 is fabG1 c.-15C>T [O + C]. CRyPTIC/gnomonicus tokens are gene-relative. If these do not join, a Group 1 synonymous variant becomes an *unlisted synonymous* feature. That is exactly what E3 is built to attenuate. This is a candidate mechanism for E3's INH harm, and Stage 2 must test it.
4. **Genome-wide relatedness does not need the 13 GB of VCFs.** The Zenodo record carries `FASTA_FILES.encoded.gz` at 341,081,287 bytes [O]. It is a reference-difference archive: per sample, a list of substituted bases and N runs relative to H37Rv [O, cryptic-tools FORMAT.md]. A streaming parser yields SNP positions *and* no-call masks without decoding the 223 GB of FASTAs. `VCF_FILES.tar.gz` (1,581,631,072 bytes [O]) is the fallback.
5. **Two WHO unknowns are closed.** The official IRIS bitstreams for Annex B (`B09960-eng.xlsx`, 40,327,701 bytes) and Annex C (`B09961-eng.xlsx`, 6,104,070 bytes) have SHA-256 values that exactly match the local `web_annex_b.bin` and `web_annex_c.bin` [O]. The publication page metadata gives the licence as **CC BY-NC-SA 3.0 IGO** [O].
6. **New leakage risk in the WHO workbook.** The Graded_Mutation_List has per-variant **lineage count columns** (`lineage_1` … `lineage_4.9`, cols 80–103) and SOLO performance statistics computed partly on CRyPTIC labels [O]. These give target-lineage genotype frequencies, which the pack must exclude under §5.4 [P]. The pack builder needs a column whitelist and a test.
7. **Sealing is procedural, not cryptographic.** The labels come from a public dataset, the symmetric key sits with the code, and the developer-side coding agent built the sealed stores [report]. The fixes that are feasible are asymmetric encryption to a custodian key (`age`), a custodian-run build, and timestamped commitments. Even so, the honest framing is an audit trail, not secrecy.

## 1. Role 1: TB microbiologist and WHO catalogue expert (written by me under this role)

### 1.1 What the Stage 1 numbers say biologically
- **Small INH feature space.** INH uses 63 features, 11 protected, 63 blocks; RIF uses 125 features, 26 protected, 120 blocks [report]. With 63 blocks, the INH model is close to "katG + fabG1/inhA + ahpC + rare pools". Any block E3 edits is likely to touch a real determinant or a pooled class that contains real determinants.
- **E3 and E5 hurt badly on INH, which points to genuine cross-lineage signal in the edited blocks.** E4 (zeroing the E3 blocks) reaches 0.062769 and E5 (removing and refitting) 0.061181, against 0.046431 for B0 [report]. If the edited blocks were lineage proxies with no causal value, removing them would cost little. This pattern instead suggests E3's "lineage-associated, not protected" score is catching INH determinants whose *frequency* differs by lineage. That is expected: katG S315T is more common in L2, and fabG1 c.-15C>T is associated with L1. Fenner et al. report an OR of 6.4 for L1 with inhA promoter −15C/T, and a genetic-background interaction on INH resistance level [O, abstract via https://doi.org/10.7892/boris.7282, accessed 10 Nov 2026]. *Frequency* by lineage is not evidence of a spurious association.
- **An unexplained-resistance discordance on INH L1 needs explaining before any headroom claim.** In the pilot, 26.38% of INH-R L1 isolates carry no protected feature, against 11.76% for RIF L1 [report]. The protocol records WHO 3rd-ed. Group 1+2 sensitivity of 89.1% for INH in L1 (≈10.9% not detected) and 86.2% for RIF in L1 [P]. RIF agrees roughly; INH L1 is about 2.4× the WHO figure [C]. INH L3 goes the other way: 0.49% in the pilot vs ≈9.5% from WHO [C]. These are not like-for-like:
  - WHO uses a 25% allele-frequency threshold and mixed phenotypic methods; the pilot uses 0.75 AF and a UKMYC ECOFF of 0.1 mg/L.
  - The ECOFF endpoint counts low-level inhA-mediated MIC elevations as R.
  
  So this is a flag, not a bug report. The most actionable explanation is a **mapping or aggregate-definition gap** in the fabG1/inhA region. That is the region Fenner links to L1.

### 1.2 The 1,197 unmapped WHO rows, based on the official workbook
I re-read the official Annex B, whose SHA-256 matches the local file [O], and classified the 19,070 RIF+INH rows by HGVS form [C]:

| Drug | Form | G1 | G2 | G3 | G4 | G5 |
|---|---|---:|---:|---:|---:|---:|
| INH | del | 0 | 72 | 290 | 0 | 2 |
| INH | dup | 0 | 61 | 177 | 0 | 0 |
| INH | ins | 0 | 14 | 93 | 1 | 1 |
| INH | delins | 0 | 0 | 10 | 0 | 0 |
| INH | feature-level (`katG_LoF`, `katG_deletion`, …) | 1 | 1 | 15 | 0 | 0 |
| INH | other (`katG_p.Met1?`, `p.0?`) | 1 | 1 | 6 | 0 | 0 |
| RIF | del | 1 | 20 | 177 | 0 | 1 |
| RIF | delins | 1 | 10 | 3 | 0 | 0 |
| RIF | dup | 2 | 0 | 130 | 0 | 1 |
| RIF | ins | 0 | 4 | 54 | 14 | 0 |
| RIF | feature-level | 0 | 0 | 12 | 0 | 0 |
| RIF | other (`RRDR`, `p.Met1?`) | 1 | 0 | 6 | 0 | 0 |

- **These indel and feature-level classes total 437 RIF and 746 INH rows (1,183)** [C]. Rows unmapped per the report: RIF 9,681 − 9,240 = 441; INH 9,389 − 8,633 = 756; total 1,197 [C from report + O]. The counts are close, which supports "mostly indels", but it does not show *which* rows failed.
- **Group 1/2 rows in those forms number 39 for RIF and 151 for INH** [C]. They are mainly:
  - katG frameshifts (e.g. `katG_c.1106delG`, Group 2);
  - the katG start-loss `katG_p.Met1?` (Group 1);
  - rpoB RRDR in-frame indels and delins (e.g. `rpoB_p.Asp435del`, `rpoB_p.Thr444dup` Group 1, `rpoB_p.Asn438del` Group 1);
  - the feature-level entry `RRDR` (Group 1, "New" in 3rd ed.) [O].
- **The protected aggregates partly mitigate this** [I]: `katG_LoF_any` (frameshift, stop, start loss, large deletion) and `rpoB_RRDR_nonsilent_any` (including deletions affecting the RRDR) [P]. The risk that remains is an *individual* indel feature with ≥5 source carriers. It would be unlisted and therefore editable, even though WHO grades it 1/2.
- **The bigger hazard is the numbering frame, not the indels.** Annex B states that "inhA … Includes fabG1, which is analysed on the nucleotide level", with inhA upstream region 1–812. It also states that katG "Includes furA, which is analysed on the nucleotide level" [O, Gene_Coordinates sheet]. Group 1/2 rows in that frame include:
  - `inhA_c.-777C>T` (pos 1673425; = fabG1 c.-15C>T; G1);
  - `inhA_c.-154G>A` (pos 1674048; = fabG1 c.609G>A, L203L; G1);
  - `inhA_c.-770T>A/C/G`, `-778A>G`, `-779G>T` (fabG1 promoter; G1/G2);
  - `katG_c.-10A>C` (furA–katG intergenic; G2; "Up from 3 to 2" vs 2nd ed.) [O]. Ando et al. 2011 independently showed that the furA–katG intergenic −10 change reduces katG expression and confers INH resistance [O, https://doi.org/10.1111/j.1365-2958.2011.07547.x abstract, accessed 10 Nov 2026].
  
  The arithmetic for the fabG1 equivalences is mine: I took fabG1's start as 1673440, which is the inhA row's "primary transcriptional start site" cell in the same sheet; I did not re-check it against the GenBank feature table this session. inhA starts at 1674202 [O + C]. So 1674202 − 1674048 = 154 and 1674048 − 1673440 + 1 = 609. Whether Stage 1's canonicaliser maps these onto CRyPTIC's fabG1 tokens is **UNVERIFIED**. The "joined keys" count can include keys that never match an observed CRyPTIC token.
- **Fix: join on genome position plus ref/alt, not on strings.** Annex B carries `genomic position` for all but 18 of the 19,070 RIF/INH rows [O/C]. MUTATIONS/VARIANTS carry `GENOME_POSITION`, `REF` and `ALT` [O, DATA_SCHEMA.pdf]. Steps:
  1. Join SNVs on (pos, ref, alt).
  2. Join indels after left-normalising both sides against NC_000962.3 (bcftools-norm-style).
  3. Map feature-level rows (`*_LoF`, `*_deletion`, `RRDR`, `p.Met1?`, `p.0?`) to the matching aggregate rules.
  4. Treat the string join only as a cross-check.
  
  Then report, per grade, the count of WHO rows observed ≥1 time in source data that remain unmatched. The target is zero for Group 1/2.
- **Why it matters.**
  - For **E3 and L** it decides whether a Group 1 determinant is *protected* or *editable*.
  - For **B2** it decides whether WHO's rule predictor is applied faithfully. B2's INH macro-Brier is 0.098532 against 0.046431 for B0 [report], which is suspiciously poor and consistent with missed Group 1/2 calls [I].
  - For the **S3 edit audit** it decides whether "attenuated a Group 1 variant" is even detectable.

### 1.3 Where an LLM could add biological value under attenuation-only edits
- **The prior from WHO itself.** These "not detected by Group 1+2" fractions are public priors, not cohort data:
  - RIF: L1 13.8%, L2 4.0%, L3 7.4%, L4 8.8%;
  - INH: L1 10.9%, L2 4.5%, L3 9.5%, L4 9.8% [C from P's WHO Tables 4–5 figures].
- **The headroom is not where it looks** [I]. An attenuation-only editor cannot add a positive coefficient to an unexplained-R isolate. It can help that isolate only by:
  - attenuating **negative**-β features it carries, such as lineage markers or neutral variants with spurious protective weight. Attenuating a negative β raises the predicted risk.
  - the shared intercept refit lifting all predictions.
  
  It helps susceptible isolates by attenuating **positive**-β non-protected features they carry. So "fraction of R lacking Group 1/2" is a necessary but not sufficient headroom diagnostic. It should be paired with a sign-aware decomposition (Stage 2 §T4).
- **Biologically plausible editable classes:**
  - Group 3 *rpoB* non-RRDR variants (e.g. codons 170–180 region; UNVERIFIED which are in the source vocabulary);
  - *rpoC/rpoA* compensatory variants. These occur *with* RRDR mutations, so they get positive β but add no causal risk beyond the protected feature. Real attenuation candidates [I; Comas 2012 per P].
  - *ahpC* promoter variants without katG. These are compensatory, and the protected co-presence feature already handles the paired case [P].
  - neutral lineage-marker SNPs in *katG* (e.g. R463L; its grade is not checked here, UNVERIFIED) and in the *rpoB/rpoC* backgrounds.
  
  Rare-variant pools are dangerous to attenuate in *katG*, where diverse LoF/missense changes are often causal [I].

## 2. Role 2: AMR ML and population structure (written by me under this role)

### 2.1 Genomic relatedness: what the CRyPTIC tables can and cannot give
- **MUTATIONS/VARIANTS cannot give genome-wide SNP distances.**
  - Both tables are keyed by `GENE` (VARIANTS also has `GENOME_POSITION`, `REF`, `ALT`, `VCF_IDX`) [O, DATA_SCHEMA.pdf]. They are produced by gnomonicus, which reports variants in catalogue genes [O, release notes v3.4.1].
  - Distances restricted to resistance genes would be dominated by the resistance mutations themselves. That is label-correlated and circular. *Whether VARIANTS is genome-wide is UNVERIFIED.* The test is cheap: count distinct `GENE` values and the `GENOME_POSITION` range. VARIANTS.parquet is 1,290,915,338 bytes [O, Zenodo API] and was not downloaded in Stage 1 [report].
- **Option 1, recommended: `FASTA_FILES.encoded.gz`.**
  - Size 341,081,287 bytes, MD5 `98a05d93a0aa1e7cd855e5de27c79613` [O, Zenodo API, https://zenodo.org/api/records/22128395, accessed 10 Nov 2026].
  - The format is a deterministic reference-difference archive. Per sample it stores records of type 0 (replacement base) or type 1 (run of N), delta-coded from the previous record, plus a SHA-256 of the reconstructed sample [O, https://github.com/fowler-lab/cryptic-tools FORMAT.md, accessed 10 Nov 2026].
  - The FASTAs are fixed-width against H37Rv, so insertions are not recorded and deletions and unknown positions are N [O, release notes].
  - A ~200-line Python streaming reader (gzip → LEB128 parser) can therefore emit, for each cohort UNIQUEID, a sorted SNP list and an N-interval list, *without* writing the 223 GB decoded FASTAs [I].
  - Two points are UNVERIFIED: whether the `.gz` wraps the raw `CRYPTIC\1` stream directly (the README mentions an optional external zstd layer), and whether sample basenames map 1:1 onto UNIQUEID. Both are checkable in the first minutes of Stage 2. Verify a handful of samples against the reference `cryptic decode` C tool.
- **Option 2, fallback: `VCF_FILES.tar.gz`.**
  - 1,581,631,072 bytes, MD5 `e42c81cc8d9b245b15635baec241494a` [O]; about 13 GB untarred, 53,916 VCFs in 100 shards [O, release notes].
  - These are clockwork/minos per-sample final VCFs. Minos FILTER flags are MIN_DP, MAX_DP, MIN_FRS and MIN_GCP [O, Minos paper, https://pmc.ncbi.nlm.nih.gov/articles/PMC9254434/, accessed 10 Nov 2026].
  - **Pitfall:** a per-sample VCF lists the sites called, so positions that are absent are ambiguous between reference and not assessed [I]. Treating every absent position as reference understates distances in low-coverage isolates, which makes clusters bigger. That is conservative for leakage but changes the block counts. The FASTA N-runs remove this ambiguity.
- **Masking.**
  - Pin a published mask. Candidates: the Marin et al. 2022 refined low-confidence (RLC) regions, 177 kb (4.0% of H37Rv), as BED `RLC_Regions.H37Rv.bed` [O, https://doi.org/10.1093/bioinformatics/btac023 and https://github.com/farhat-lab/mtb-illumina-wgs-evaluation, accessed 10 Nov 2026]; or the traditional PE/PPE plus repeats mask.
  - Also exclude the drug-resistance loci in the feature set, so blocks are not defined by the outcome determinants [P §4.3].
  - The mask list is an open decision [P §18.7]. Mirrors exist at https://github.com/mbhall88/MTB_masks [O].
- **Compute feasibility [I, to be benchmarked].**
  - Largest per-lineage cohort is L4 INH, 5,974 isolates, about 1.8×10⁷ pairs [C]. That is smaller than the protocol's "~10⁴ isolates / 5×10⁷ pairs" planning figure.
  - Approach: within each lineage, build a sparse isolate × variant-site matrix X, take intersections from X·Xᵀ, and compute d = |A| + |B| − 2|A∩B|. Then do an exact N-aware recount only for pairs with approximate d ≤ 40 before single-linkage at 5/12/25.
  - Expected to run in minutes to tens of minutes on a 16–32 GB VM; this is UNVERIFIED until measured.
  - Disk: under 2 GB for the encoded archive and outputs; 13+ GB more only if VCFs are needed.
- **Interim and secondary alternatives:**
  - `GENOMES.SUBLINEAGE` exists [O, DATA_SCHEMA.pdf]. Sub-lineage-blocked inner splits and a sub-lineage-stratified bootstrap make a cheap *coarser* blocking sensitivity analysis. Coarser blocks are conservative for leakage, though they inflate variance.
  - The Napier et al. 90-SNP barcode underlies TB-Profiler's sub-lineage calls [O, https://doi.org/10.1186/s13073-020-00817-3, accessed 10 Nov 2026]. Whether `GENOMES.SUBLINEAGE` uses the same scheme is UNVERIFIED.
  - **Mash/sketches are not suitable** for a 12-SNP threshold [I]. 12 SNPs / 4.41 Mb ≈ 2.7×10⁻⁶ per site [C], well below the resolution expected from k-mer sketching of near-identical genomes.
  - No published pairwise distance matrix for CRyPTIC v3.4.1 was found (search not exhaustive; UNVERIFIED). The minos joint-genotyping pipeline can emit a distance matrix [O, Minos paper], but that needs reads, which is out of scope.
- **Threshold rationale.** Walker et al. 2013: ≤5 SNPs consistent with recent transmission; >12 SNPs unlikely linked [O, https://pmc.ncbi.nlm.nih.gov/articles/PMC3556524/, accessed 10 Nov 2026]. This supports 12 as a blocking choice, which the protocol already frames as not a transmission rule [P].

### 2.2 Population-structure reading of the pilot
- **The missing blocking mostly affects uncertainty, not the point estimates.** The inner splits are leave-one-*lineage*-out, and clonal clusters do not cross lineages. So the absence of SNP blocks barely biases the pilot's point estimates [I]. It does matter in three places:
  - the paired bootstrap, where singleton blocks understate variance within a pseudo-target;
  - the 5-fold block-CV fallback (§5.1);
  - Study B support/query separation.
  
  The pilot therefore has **no valid interval yet** for ΔE3 or the oracle. Stage 1 reported none [report].
- **Prevalence shift is large and dominates Brier.** INH prevalence:
  - L1 163/572 = 28.5%; L2 2,289/4,103 = 55.8%; L3 405/868 = 46.7% [C from report].
  - When L1 is the pseudo-target, the model trains on L2+L3 (prevalence (2,289+405)/(4,103+868) = 54.2%) [C].
  - The shared source-only intercept refit pins mean predictions to the *training* prevalence, about double L1's [C].
  - So any edit that pushes mass onto the intercept hurts most on L1. This matches the INH L1 ΔE3 of −0.013897 [report] [I].
- **Site dominance.** L3 RIF-R site 06 is 256/370 = 69.2%; L4 RIF-R site 05 is 1,101/1,939 = 56.8% [C from report]. A pseudo-target L3 result is partly a site-06 result. S9 and the site-held-out split are already pre-registered [P]. They should also be run in the *pilot*, so that headroom is not a site artefact.
- **The L1 pseudo-target rule needs re-checking after blocking.** L1 RIF has 119 resistant isolates [report]. The ≥100-independent-resistant rule could drop it once 12-SNP blocks exist. That would change the pseudo-target set, and so δ, the veto and the E3 grid selection. The protocol's own example (§12.2) lists L2 and L3 as the L4-fold pseudo-targets and has L1 train-only. Stage 1 used L1 as well [report]. Resolve this inconsistency explicitly in the amendment log.

## 3. Role 3: model editing and LLM methods (written by me under this role)

### 3.1 Comparator parity: E3 must be allowed to abstain
- **The asymmetry.** The LLM contract allows `{"edits": []}` [P §7.2]. E3's Stage 1 grid does not contain the identity edit [report: thresholds {2, 3} × multipliers {0.5, 0}, B = 10].
- **What it does on INH.** On the INH dev fold, every E3 grid point is worse than B0. The best is 0.052232 against 0.046431 [report]. So θ_A,INH(L = no-op) = 0.052232 − 0.046431 = **+0.005801**, which is above δ [C].
- **Amendment needed (before Freeze 1, logged).** Add the identity edit (B = 0, or s = 1 for all blocks) to the grid of **every** deterministic editor (E1–E5, R2), selected by the same inner-fold argmin. Also add **L vs B0** as a key secondary (S1) contrast, so that "editing helps at all" is reported.
- **Justification.** This is a parity correction on design grounds. It is not tuned to an outcome: it removes a known way for the LLM to win by doing nothing. It was *discovered* on dev data, and the log must say so.
- **Interaction with the success rules.** "No demonstrated LLM value" already lists L ≤ E3/E5/C1 [P §11.4]. Add "L ≤ B0" to that list.

### 3.2 The E3 family is degenerate in Stage 1
- **Thresholds do nothing.** Thresholds 2 and 3 tied for both drugs [report], so the threshold does not change the edit set at B = 10. The budget probably binds before the threshold does [I].
- **E2 = E3 on INH.** INH E2 and E3 have identical metrics to six decimals [report]. On this fold the annotation component of E3 adds nothing for INH.
- **The grid was a subset.** Only one budget (B = 10, κ = 0.25) was searched; the protocol grid is B ∈ {5, 10, 20} × κ ∈ {0.1, 0.25, 0.5} [P §7.1; report].
- **Diagnostic.** For each grid point, list the edited block set. Use the Jaccard index between grid points to show where the grid is redundant. Then add the full B × κ grid plus identity.
- **Does pre-specifying the grid now count as post-hoc?** It is pre-Freeze-1, so no, provided the expansion follows the protocol's own grid (§7.1) and is logged [I].

### 3.3 Intercept-refit interaction (the P step)
- **How P shifts risk.** Attenuating a positive β lowers the logits of carriers. P then raises β₀ so that the source mean probability equals source prevalence [P §7.4]. Risk moves from carriers to *everyone*.
- **The effect under a target prevalence shift.** L1 INH prevalence is 28.5% against 54.2% on the training side [C]. Moving risk to non-carriers costs most where most isolates are susceptible non-carriers.
- **Diagnostic on dev data.** For each arm and pseudo-target, report:
  - the Murphy decomposition;
  - calibration-in-the-large;
  - the three P variants (ML refit, Platt, mean-logit), all already implemented as sensitivity options [report].
  
  If E3's INH loss is mostly calibration-in-the-large and disappears under mean-logit, the harm is an artefact of P, not of edit choice.
- **This is not a reason to change P now.** Changing P would affect all arms. If anything is added, it is a *pre-specified* sensitivity analysis.

### 3.4 Oracle definition
- **What Stage 1 ran.** Greedy forward block selection scored on the pseudo-target labels, uncapped (30/17/35 candidate blocks for RIF) [report].
- **What it is and is not.** Selection and scoring use the same labels, so it is an optimistic *upper reference*. The protocol calls it a "lower bound on the true oracle" only in the sense that greedy search is not global [P §12.3].
- **Clarify in the amendment log:**
  1. Whether it is capped at B, and at which B.
  2. Whether κ is enforced.
  3. Whether the identity is included. It must be, so that H_oracle ≥ 0 by construction. The INH oracle values were all positive, so this looks satisfied.
  4. That H_oracle is computed after P.

### 3.5 LLM-specific gaps
- **The stub is uninformative by design.** It makes zero edits [report]. No evidence exists yet on validity rates, rejection counts, inter-run κ or token cost. The protocol requires dry runs before Freeze 2 [P §14 week 6]. These need a real backend, so they are not Stage 2 work.
- **Pack leakage check.**
  - The WHO Graded_Mutation_List has `lineage_*` count columns (80–103) and SOLO statistics, including `PPV`, `OR_SOLO` and `Sens`, for "DATASET ALL" and "DATASET WHO" (cols 8–64) [O].
  - Lineage counts reveal how common a variant is *in the target lineage* in WHO's data. The SOLO statistics are computed on WHO data that include CRyPTIC labels [P §4.4].
  - The pack should carry only the grade (col 68 `FINAL CONFIDENCE GRADING`, after the additional rules), `effect`, `tier`, and the source-only statistics [P §5.4].
  - Whether Stage 1's pack excludes the other columns is UNVERIFIED. Add a whitelist test.
- **Lineage blinding.** Stratum codes S1–S3 and a string check for "L1"/"lineage1" exist [report]. Barcode SNPs in the pack (Napier-type markers in the feature list) would still reveal lineage to an LLM. X6 is the pre-registered check [P].
  - Additional cheap step: drop features that are perfect lineage markers (F_ST = 1 within source, e.g. 100% carriage in one stratum and 0% in others) from the *pack text* but not from the model. Or show them under opaque names in every arm. Either is a pre-Freeze-1 design choice for the user.
- **Requirements for the editor LLM (no model chosen here):**
  1. An immutable, dated snapshot ID, with the provider, region and API version recorded [P §8.1].
  2. A provider-stated training-data cut-off. For S4 validity it must be before 30 Oct 2026 [P]. That is **necessary but not sufficient** [I]: WHO 3rd-ed. results and the data cut-off (5 Jul 2025) may have circulated earlier in talks, preprints or the CRyPTIC literature. Record the cut-off and treat S4 as "possibly contaminated" if it falls after 5 Jul 2025 [I; the user decides].
  3. Zero-retention / no-training data terms.
  4. Structured-output (JSON schema) support, temperature 0 or the provider minimum, and a seed parameter if available.
  5. A context window that fits one chunk of the pack plus the schema.
  6. An open-weights replicate pinned by weight-file hash and quantisation, runnable on the team's hardware. Colab or a VM is the protocol's assumption [P §14].
  7. A stated deprecation date.
- **Number of calls (from the protocol, not chosen):** see §4.4.

## 4. Role 4: biostatistician and study design (written by me under this role)

### 4.1 Process gap: the pilot ran before Freeze 1
- **The order was reversed.** Protocol §1.2 puts Freeze 1 (hypotheses, margins, MEI rule, pilot rules) *before* the pilot. Stage 1 ran a dev pilot while the protocol is still a DRAFT and the open decisions are unset [report; P header].
- **This is not fatal.** The pilot read only `source_L4` [report]. But every Freeze-1 decision taken from now on is made *with knowledge of the L4-fold dev pilot*.
- **Required.** Create `DEVIATIONS.md` / `AMENDMENTS.md` now. Its first entry should record:
  - that the dev pilot was run on 10 Nov 2026 before Freeze 1;
  - what was seen (the Stage 1 tables);
  - that no sealed label was read.
  
  Each later amendment must cite whether it was informed by that pilot.

### 4.2 The δ rule and the low headroom
- **The numbers [C from report]:**

| | RIF | INH |
|---|---:|---:|
| B0 pooled Brier (pseudo-targets) | 0.035558 | 0.036452 |
| B0 macro-Brier | 0.039509 | 0.046431 |
| 0.005 as % of macro-Brier | 12.7% | 10.8% |
| 5% of pooled Brier | 0.001778 | 0.001823 |
| 5% of macro-Brier | 0.001975 | 0.002322 |
| δ under current rule | 0.005 (floor binds) | 0.005 (floor binds) |
| H_oracle per pseudo-target (L1, L2, L3) | 0.001009, 0.000929, 0.000997 | 0.007306, 0.000377, 0.002326 |
| Median H_oracle (this fold only) | 0.000997 | 0.002326 |
| H_E3 macro (E3 gain vs B0) | +0.000377 | −0.005801 |
| C1 gain vs B0 (macro) | −0.001102 | +0.000926 |

- **Is 0.005 sensible?** On a base of about 0.04, an absolute 0.005 is an 11–13% relative reduction. The protocol justified the floor with two rationales [P §3.2]:
  - **Noise.** This is *empirical*, and the pilot has not measured it: there are no bootstrap SEs, R1 has one seed, and the LLM has zero runs. It is unsupported either way. Paired Brier differences between near-identical predictors on n ≈ 4,000 often have small SEs. If the Stage 2 bootstrap shows SE(ΔBrier) ≪ 0.005, the noise rationale no longer supports the floor [I].
  - **Practical value.** This is a judgement. One way to anchor it, my suggestion and not a standard: a Brier change of 0.005 equals moving every isolate's squared error by 0.005. Equivalently, about 0.5% of isolates going from a confident wrong prediction to a confident right one.
  
  Changing the floor now is **not neutral**. With a relative-only rule, INH passes the veto by 0.000004 (macro basis) or 0.0005 (pooled basis), while RIF fails either way [C]. That is the forking path the protocol forbids.
- **The δ rule is under-specified.** Clarify before Freeze 1:
  1. **Which Brier.** Pooled or equal-lineage macro? Stage 1's "about 0.0018" is 5% of the *pooled* 0.035558 [C], while the primary metric is macro.
  2. **Which arm.** B0 after P? Stage 1 B0 includes P [report].
  3. **The unit.** Per drug, per fold, or median across folds?
  4. **The role of δ.** δ does three jobs: the veto threshold for H_oracle, the MEI for "superior, practically important", and the TOST margin [P §10.4]. They need not be the same number. Decoupling them is legitimate *only* if decided and logged before any further pilot folds are examined [I].
  
  These clarifications do not change the current δ (the floor binds for both drugs), so they are low-risk to fix now.
- **Is the pilot underpowered or noisy?** It is **incomplete**, rather than demonstrably noisy:
  - one of four folds per drug;
  - no bootstrap;
  - singleton blocks;
  - R1 at 1 of 200 seeds;
  - a subset of the grid.
  
  The veto rule is the median across *all* folds and pseudo-targets [P §12.4], so it **cannot yet be evaluated**. The INH L1 oracle of 0.007306 is a single pseudo-target with the largest prevalence shift. Do not read it as signal.
- **Recommendation, which the user decides:**
  - **Keep** the primary endpoint (equal-lineage macro-Brier, θ_A vs E3) and the δ rule as written.
  - **Apply** the clarifications above as a dev-phase *clarification* amendment.
  - **Complete** the remaining three folds' pilots (§12) after the mapping, identity-edit and blocking fixes.
  - **Apply** the veto mechanically.
  - If the user nonetheless wants to change δ or the primary, it must be a dated dev-phase amendment, made before Freeze 1 and well before unsealing. It must state that the L4-fold dev pilot had been seen, give the rationale, and keep the *original* rule as a reported sensitivity analysis.
- **Pre-registered secondaries worth adding before Freeze 1, without swapping the primary:**
  1. **Log loss and calibration slope.** Both are already in §9 as secondaries [P]. Add an MEI-free CI report and a ΔLogLoss in a fixed direction. Note that the Stage 1 log-loss gaps are about 0.005–0.006 on a base of about 0.15 [report], so relative changes are similar to the Brier ones.
  2. **Brier and Se on the "editable stratum".** These are isolates carrying ≥1 non-protected feature with non-zero β, defined from genotype only and therefore label-free. This concentrates the comparison where edits can act. It is a secondary *estimand*, not a primary swap.
  3. **Se among resistant isolates with no Group 1/2 variant** (non-RRDR / unexplained resistance) at the locked threshold, with the denominators printed. Expect it to be small and imprecise. At WHO's prior rates, L2 RIF would have about 74 such isolates, from 4.0% × 1,847 [C], *before* blocking.
  4. **Scaled Brier (Brier skill vs B1)**, reported for interpretability only.
  
  Each of these needs: a fixed definition, a direction, no promotion to confirmatory status, and the same Holm-free "secondary" label [P §10.3]. If the team wants one of them to carry inferential weight, pre-specify a small gatekept family (e.g. S4 → editable-stratum Brier, fixed order) at Freeze 1 and log that it was decided after the dev pilot.

### 4.3 Other design gaps
- **The primary family may be empty.** If the veto removes both H1-RIF and H1-INH, Family A has no hypotheses and the study's inferential output is entirely secondary [P §10.3]. That is a valid outcome, but the user should decide now how it will be reported and whether Study B becomes the lead pre-registered question (with its own veto, also not yet computed).
- **Bootstrap validity.** Blocks are singletons pending relatedness, so any CI computed now is anti-conservative [report; I]. Stage 2 should implement the sub-lineage fallback and report both.
- **TOST trap.** If headroom is far below δ, "practically equivalent" is close to guaranteed by construction [I]. That is the reason for the veto. Keep it, and report the veto rather than an equivalence claim.
- **L1 descriptive.** RIF 119 R and INH 163 R before blocking [report]. Keep L1 descriptive. Pre-specify whether the L1-held-out fold runs (default yes [P §5.1]). Note that L1 also drives the largest dev-pilot deltas, so it is influential as a pseudo-target.
- **Multiplicity.** Holm over two hypotheses in each family is fine [P]. Many secondary contrasts are unadjusted (S1 alone has about 4 contrasts). Keep them labelled secondary and report the number of contrasts.
- **Site.** Pre-register a site-held-out *pilot* statistic (H_E3 and H_oracle with the dominant site removed), so that site-driven headroom is visible before Freeze 1.

### 4.4 LLM call counts implied by the protocol (no provider or price assumed)
Definitions:
- F = outer folds run per drug: 3 confirmatory at most, 4 if the descriptive L1 fold is run.
- R = 5 realizations [P §8.4].
- c = chunks per session (pre-specified chunking, §8.3). Measure it from the rendered prompt; it depends on chunk size, with 120 RIF and 63 INH blocks [report].
- ρ = schema-repair rate, at most 1 retry per call.

| Item | Formula | F = 3 | F = 4 |
|---|---|---:|---:|
| Study A Tier 1 LLM arms (L, X1, X4) | 2 × F × 3 × R | 90 sessions | 120 |
| Study A Tier 2 LLM arms (X2, X3, X5, X6, E7) | 2 × F × 5 × R | 150 | 200 |
| Study B L_k | 50 draws × 2 n × F × 2 drugs × 1 | 600 | 800 |
| Study B noise runs (2 extra realizations on 10 draws) | 10 × 2 × 2 n × F × 2 | 240 | 320 |
| Pilot prompt development | F′ × p × 2 × v × R (F′ = 4 folds, p = 2–3 pseudo-targets, v = prompt versions) | 80v–120v | — |

- **Reading the Study B row.** "1 realization per draw" plus "3 realizations on 10 pre-specified draws" [P §14] is read as 2 additional runs on those 10 draws; the protocol does not say this exactly. Under that reading, Study B L_k is 600 sessions at F = 3, across 2 drugs and 2 values of n. The protocol's §14 Study A figure "roughly 90–240 sessions" matches 90 (Tier 1) to 240 (Tier 1+2) at F = 3 [C].
- **Cost per call** = c × (1 + ρ) × (T_in × p_in + T_out × p_out). T_in and T_out are measured from rendered prompts and from pilot outputs; p_in and p_out are the provider's list prices on the day of the decision.
- **Total for Study A Tier 1 + Study B + pilot (F = 3, v = 3):** 90 + 600 + 240 + about 240–360 ≈ 1,170–1,290 sessions, before chunking and repairs [C]. I did not look up any prices.

## 5. Role 5: devil's advocate and novelty auditor (written by me under this role)

- **"The study can only find a null, or a null with an asterisk."**
  - RIF: the oracle is about 0.001 against a δ of 0.005 on this fold [report].
  - INH: the oracle median is about 0.0023 [C]. If the remaining folds look similar, both confirmatory hypotheses will be vetoed for "insufficient headroom".
  - That is an honest, pre-registered outcome. But the team should decide *now* whether the project's deliverable is a benchmark plus secondaries (S3/S4/S5/S8) and, possibly, Study B. A last-minute pivot would look like rescue.
- **"The only positive result on offer right now is an artefact."** The INH comparison shows how an abstaining LLM "wins" against a forced-edit E3 (§3.1). A reviewer finding this after publication would discredit the whole design. It is the top-priority fix.
- **"The deterministic editor may be catching real biology."** E3/E4/E5 on INH lose 0.006–0.016 macro-Brier [report]. That means E3's lineage-association heuristic targets genuine determinants, probably INH determinants with lineage-skewed *frequency* (§1.1). An LLM that "knows" these are real would beat E3 for a reason that is *already in the WHO grades*, if the mapping were correct. In that case the comparison measures a mapping bug, not LLM reasoning. Fix the mapping before reading any L − E3 gap.
- **"Sealing is theatre unless reframed."**
  - CRyPTIC phenotypes are public (CC-BY 4.0 [P]), and the dev box holds UKMYC_PHENOTYPES for every lineage [report]. Developers can always recompute "sealed" labels.
  - The key lives with the code [report], and the Stage 1 coding agent, on the developer side, ran the custodian scripts [report].
  - The defensible claim is: "*a documented, timestamped protocol under which no development artefact depended on held-out labels, with an audit trail*". It is not "developers could not see the labels". Reword §5.2 accordingly.
- **"WHO grades encode the target."** On top of the known circularity [P §4.4], the Annex B workbook contains lineage-resolved counts and SOLO statistics [O]. If any of them enter the pack, the "zero target labels" framing of Study A is false. This is cheap to prevent with a whitelist test.
- **Novelty.** I did not repeat the 10 Nov novelty search. The earlier panel's positioning (evaluation, not a new method; never "first") stands [P §2]. One new consideration: if the result is "insufficient headroom", that finding is itself a contribution. It shows that, for TB lineage transfer, catalogue-protected determinants leave little room for bounded attenuation editors. That is publishable only as a benchmark finding, with no promise [I].
- **"Are there better legitimate paths?"** Not inside Study A without changing the question [I]. Additive edits, which the design forbids, would target unexplained resistance but are a different study. Do not add them post hoc. If wanted, pre-register them as a separate exploratory Study C, clearly labelled.

## 6. Cross-critique round (each role reading the others; written by me)

| Critic → Target | Challenge | Resolution |
|---|---|---|
| R4 → R3 (identity edit) | Adding the no-op to E3 *after* seeing that E3 hurts INH is outcome-informed | Accepted as outcome-*discovered*, but it is a parity correction that cannot favour the LLM; it removes a free win. Log it with that justification. Pre-specify it for all deterministic arms, not just INH |
| R3 → R4 (δ) | If SE(Δ) ≪ 0.005, keeping the floor is arguably mis-specified | Agreed in principle. The noise rationale is empirical and untested. Still, a δ change now flips the INH veto (§4.2), so the default is *no change*. If the user changes it, it goes in the amendment log with the original rule kept as a sensitivity analysis |
| R2 → R1 (unexplained-R discordance) | Pilot vs WHO differences may just reflect AF thresholds (0.75 vs 0.25) and phenotype method | Agreed. That is why Stage 2 computes the fraction at both AF thresholds and by the presence of specific fabG1/inhA/katG-promoter positions. A mapping bug is claimed only if position-level checks show unmatched Group 1/2 carriers |
| R1 → R3 (attenuating lineage-skewed features) | E3's lineage-association score is biologically naive for INH; the LLM's "knowledge" advantage could be legitimate | Legitimate only if the information is not already in the pack. With correct grades, both arms see the same thing. The S2 / X1 contrasts separate weight reading from a feature prior [P] |
| R5 → R2 (FASTA route) | The encoded-archive parser is new code with no test oracle | Mitigation: validate by reconstructing selected samples and checking the per-sample SHA-256 embedded in the format [O]. Also cross-check with `cryptic decode` on a subset, and against VCF SNP lists on about 20 isolates |
| R4 → R2 (sub-lineage fallback) | Sub-lineage blocks are huge (L4.x), so the bootstrap becomes very wide | Use it only as an *interim* and *sensitivity* analysis. The primary stays 12-SNP blocks |
| R3 → R5 (sealing "theatre") | Overstated; procedural sealing is standard in prediction-model validation | Partly accepted. Keep sealing, add asymmetric encryption and a custodian-run build, and reword the claim to "audit trail" |
| R2 → R4 (site) | A site-excluded pilot doubles the forking paths | Report it as a pre-specified *descriptive* pilot statistic. It feeds no selection |
| R1 → R4 (editable-stratum secondary) | The stratum is defined using β, which is source-fitted, so it varies by fold | Acceptable. It is label-free on the target and fixed per fold before unsealing. Define it in the config |

Panel consensus:
1. Fix comparator parity, catalogue mapping and pack leakage *before* any further pilot folds are examined.
2. Then compute relatedness.
3. Then complete the pilot mechanically.
4. Do not change the primary endpoint or δ by default.

## 7. Synthesis: answers to the brief's questions

1. **Low headroom and δ.**
   - The 0.005 floor is about 11–13% of base macro-Brier.
   - The pilot is incomplete: 1 of 4 folds, no bootstrap, singleton blocks.
   - The δ rule is ambiguous on pooled vs macro and on unit; clarify it without changing its value.
   - Keep the primary. Add log-loss/slope reporting, editable-stratum Brier/Se, unexplained-R Se and scaled Brier as pre-registered secondaries.
   - Any primary or δ change now must be a logged dev-phase amendment that acknowledges the L4-fold pilot (§4.2).
2. **Why E3 hurt INH, ranked by plausibility [I]:**
   - (a) a forced-edit grid with no identity;
   - (b) E3 attenuating real but lineage-skewed determinants, possibly mis-mapped WHO Group 1/2 rows (fabG1 coding/promoter in inhA-upstream numbering, katG indels);
   - (c) the intercept refit moving risk onto susceptible non-carriers under a 28.5% vs 54.2% prevalence shift on the L1 pseudo-target;
   - (d) pooled katG rare-variant features being attenuated.
   
   Diagnostics are in Stage 2 tasks T2–T5.
3. **LLM value and headroom diagnostic.**
   - The WHO public priors give 4–14% of R isolates without Group 1/2 variants (§1.3).
   - Attenuation can help those isolates only via negative-β features or the intercept.
   - Stage 2 T4 computes, on the L4-fold source only, the fraction of R isolates lacking any Group 1/2 variant (after the mapping fix, at AF 0.75 and 0.25) and a sign-aware Brier-loss decomposition by stratum.
4. **Genomic relatedness.**
   - MUTATIONS cannot give it (gene-restricted; VARIANTS scope UNVERIFIED).
   - Use `FASTA_FILES.encoded.gz` (341 MB, diff-encoded, with N masks), with `VCF_FILES.tar.gz` (1.58 GB; 13 GB untarred) as the fallback.
   - Both come from the same Zenodo record and are feasible on a 16–32 GB VM.
   - Sub-lineage blocking is the interim measure. Mash is unsuitable (§2.1).
5. **The 1,197 unmapped rows.**
   - Mostly indels and feature-level entries (1,183 rows in those forms; 190 of them Group 1/2).
   - The more important risk is the inhA-upstream/fabG1 and katG-upstream/furA numbering frame.
   - Fix by joining on genome position plus ref/alt with indel normalisation (§1.2).
   - Importance: high for INH, moderate for RIF.
6. **Custodian, key handling and blinding (feasible for students):**
   - (a) The custodian is Dr. Singh or a nominated non-developer (user decision).
   - (b) The custodian generates an `age` X25519 keypair on their own machine. Developers and agents hold **only the public recipient**, so they can seal but not unseal.
   - (c) Commitments are a salted SHA-256 of each fold's plaintext label table. The salt is held by the custodian, and the hash is posted to the chosen registry (OSF / Git tag + Zenodo) with a timestamp. `age` uses random nonces, so ciphertext hashes stop being stable; commit to plaintext instead.
   - (d) Delete `data/custodian/seal.key` from every developer machine after re-sealing, and log the deletion.
   - (e) The outer runner verifies the registered commit hash and refuses to run without the private key, which is present only on the custodian's machine.
   - (f) Reword the claim as an audit trail (§5).
   - (g) Add a pack-column whitelist, dropping WHO lineage and SOLO statistics, plus a test.
   - (h) Optionally, present perfect lineage-marker features under opaque names in the pack text.
7. **LLM choice.** Requirements are in §3.5 and call counts in §4.4. No model is chosen. The cut-off before 30 Oct 2026 is necessary but not sufficient for S4.
8. **Other gaps.**
   - L1 stays descriptive and is influential as a pseudo-target.
   - Site dominance (69.2% / 56.8%): add site-excluded pilot statistics.
   - Multiplicity: Family A may become empty; decide how to report that.
   - Pseudo-target eligibility after blocking.
   - Elastic-net convergence: saga with max_iter = 200, convergence UNVERIFIED.
   - R1 at 1 of 200 seeds.
   - B2's poor INH score (0.098532) needs a fidelity check after the mapping fix.

## 8. Prioritised gap list

Effort is a rough student-days estimate for the coding agent plus a review [I].

| # | Gap | Severity | Fix | Effort |
|---|---|---|---|---|
| G1 | E3 (and every deterministic editor) has no identity edit, so a no-op LLM "beats" E3 by 0.005801 on INH dev | **Critical** | Add identity to every deterministic grid; add the L vs B0 contrast; log a dev-phase amendment | 0.5 d |
| G2 | WHO↔CRyPTIC mapping is string-based. 1,197 rows unmapped (190 Group 1/2 in indel/feature forms); inhA-upstream/fabG1 and katG-upstream/furA frames unverified | **Critical** (INH) / High (RIF) | Join on genome position plus ref/alt, normalise indels, map feature-level rules; produce a per-grade unmatched report | 2–3 d |
| G3 | Possible pack leakage from WHO `lineage_*` and SOLO-statistics columns | **Critical if present** | Column whitelist plus a test; rebuild the pack hash | 0.5 d |
| G4 | Pilot ran before Freeze 1; no amendment/deviation log exists | High (process) | Create `AMENDMENTS.md` with a first entry; tag every later change "dev-pilot-informed: yes/no" | 0.25 d |
| G5 | δ rule under-specified (pooled vs macro, unit, the role of δ); veto not computable (1 of 4 folds) | High | Clarification amendment without changing the value; finish the pilots after G1–G3 and G7 | 0.5 d + pilot reruns |
| G6 | Sealing key sits with the developers; the developer agent built the sealed stores; ciphertext commitments are tied to a local key | High | `age` recipient-only sealing, salted plaintext commitments, a custodian-run build, key deletion log | 1–2 d (plus custodian time) |
| G7 | No genomic blocks, so no valid CIs, unknown confirmatory eligibility, uncertain pseudo-target eligibility | High | FASTA-diff parser → masked within-lineage SNP distances → 5/12/25 blocks; sub-lineage interim | 3–5 d |
| G8 | E3 INH harm unexplained | High | Per-block attribution, Murphy decomposition, P variants (T5) | 1–2 d |
| G9 | Headroom diagnostic missing: R lacking Group 1/2; sign-aware loss decomposition | Medium–High | T4 on fold_L4 source | 1 d |
| G10 | E3 grid degenerate (threshold tie; E2 = E3 on INH); B × κ grid not searched; R1 at 1 seed | Medium | Full grid, edit-set Jaccard, 200 R1 seeds | 1 d |
| G11 | Paired bootstrap SEs not reported for the pilot | Medium | Report SEs with singleton, sub-lineage and SNP blocks | 0.5 d after G7 |
| G12 | Site dominance (L3/site 06 69.2%; L4/site 05 56.8%) not reflected in the pilot | Medium | Site-excluded pilot statistics (descriptive) | 0.5 d |
| G13 | B2 INH macro-Brier 0.098532, possibly an infidelity of the rule predictor | Medium | Re-check after G2; compare with the WHO rule outputs on example genotypes | 0.5 d |
| G14 | WHO provenance UNKNOWN in the manifest | Low (now resolved) | Record the IRIS bitstream URLs, the matching SHA-256 and CC BY-NC-SA 3.0 IGO | 0.1 d |
| G15 | Elastic-net convergence (saga, 200 iterations) unverified | Low–Medium | Log convergence warnings; rerun at higher max_iter as a check | 0.25 d |
| G16 | LLM provider and snapshot unset; cost unknown | Blocker for later stages (user) | Requirements in §3.5; offline prompt-size measurement (T10) | 0.25 d |
| G17 | VARIANTS scope (genome-wide or gene-restricted) unknown; VARIANTS not frozen although §4.1 lists it | Low | Download, verify MD5, inspect `GENE`/position range | 0.25 d |

## 9. Stage 2 brief (verbatim; also saved as `STAGE2_BRIEF.md`)

**Stage 2 brief for the coding agent** (LineageGuard-AMR; repo nipun-gupta/tmp-7983f18cbb93bd4d)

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

## 10. Decisions only the user (team + guide) can make

- **U1. Custodian identity**, and whether they will hold the `age` private key and run the re-seal and the outer evaluation.
- **U2. δ and the primary.**
  - Keep δ = max(0.005, 5% of source Brier) and the primary as written (panel default), with clarifications only.
  - Or adopt a logged dev-phase amendment, acknowledging that the L4-fold pilot was seen. If the second, which basis: macro-Brier for the 5% term, and whether to decouple the veto threshold from the MEI and the TOST margin.
- **U3. Pilots on the other folds.** Whether to run them (fold_L1/L2/L3 sources, which expose L4 labels as source data) under leakage option A. The alternative is option B, sacrificial L3. This decision is needed before the veto can be computed.
- **U4. Resistant-block feasibility counts.** Whether the custodian (or the developers, under protocol §4.3 step 4 counts-only rules) runs them per lineage after blocking.
- **U5. Mask list.** Marin RLC, PE/PPE + repeats, or both, with one as primary.
- **U6. Pre-registered secondaries to add.** Choose from: editable-stratum Brier/Se, unexplained-R Se, scaled Brier, and log-loss/slope emphasis. Also decide whether any of them forms a small gatekept family.
- **U7. LLM.** Provider and snapshot, the cut-off policy for S4 (before 30 Oct 2026 required; whether before 5 Jul 2025 is also required for a "clean" label), the open-weights replicate, and the budget and token cap.
- **U8. If Family A is vetoed.** Whether Study B becomes the lead question (its own veto still applies), and how the report frames "insufficient headroom".
- **U9. Opaque names for perfect lineage-marker features** in the pack text (blinding hardening), applied to all arms.
- **U10. Tier 2/3 scope** and whether the L1-held-out descriptive fold runs.
- **U11. Registry.** OSF, or a Git tag + Zenodo, for the Freeze 1 and commitment hashes.

## 11. Sources checked this session (all accessed 10 Nov 2026, IST)

- **CRyPTIC v3.4.1 Zenodo API record** (file list, sizes, MD5): https://zenodo.org/api/records/22128395 [O].
- **CRyPTIC `DATA_SCHEMA.pdf`**, MD5 `b08e8537261a4a733dbbaac8f13d5a6a`, which matches the Stage 1 manifest: https://zenodo.org/records/22128395/files/DATA_SCHEMA.pdf [O]. It is a diagram, and column semantics are partly inferred.
- **CRyPTIC release notes v3.4.1** (local copy `role4-cryptic-release-notes.md`; same file as the Zenodo `RELEASE_NOTES.md` by Stage 1 MD5): VCF/FASTA descriptions, 13 GB and 223 GB [O].
- **cryptic-tools README and FORMAT.md**: https://github.com/fowler-lab/cryptic-tools [O].
- **WHO publication page** (Annex links, CC BY-NC-SA 3.0 IGO, datePublished 30 October 2026): https://www.who.int/publications/i/item/9789240124653 [O]. The page labels Annex B as "29 kB", but the bitstream is 40,327,701 bytes; the page label is inaccurate.
- **WHO IRIS bitstreams** for Annex B and C (headers, bytes, SHA-256 matched to the local files): see T1 URLs [O].
- **WHO Annex B workbook**: the Graded_Mutation_List, Gene_Coordinates and Description_of_terms_used sheets were read [O]. All counts in §1.2 are my computations on it [C].
- **Ando H et al.** A silent mutation in mabA confers isoniazid resistance on *M. tuberculosis*. *Mol Microbiol* 2014;91(3):538–47 (online 4 Dec 2013). https://doi.org/10.1111/mmi.12476 [O, abstract and excerpt]. The page range came from search metadata and is partly UNVERIFIED.
- **Ando H et al.** Downregulation of katG expression is associated with isoniazid resistance in *M. tuberculosis*. *Mol Microbiol* 2011. https://doi.org/10.1111/j.1365-2958.2011.07547.x [O, abstract].
- **Fenner L et al.** *AAC* 2012;56:3047–53. Abstract via https://doi.org/10.7892/boris.7282 [O]. PubMed returned 403 to my fetch.
- **Minos paper** (filters; distance matrix in the joint pipeline): https://pmc.ncbi.nlm.nih.gov/articles/PMC9254434/ [O]. Clockwork wiki, pipeline outputs: https://github.com/iqbal-lab-org/clockwork/wiki/Pipeline-outputs [O].
- **Marin M et al.** *Bioinformatics* 2022, RLC regions, 177 kb (4.0%): https://doi.org/10.1093/bioinformatics/btac023; BED at https://github.com/farhat-lab/mtb-illumina-wgs-evaluation; mirrors at https://github.com/mbhall88/MTB_masks [O].
- **Napier G et al.** *Genome Med* 2020, 90-SNP barcode: https://doi.org/10.1186/s13073-020-00817-3 [O].
- **Walker TM et al.** *Lancet Infect Dis* 2013, 5/12-SNP thresholds: https://pmc.ncbi.nlm.nih.gov/articles/PMC3556524/ [O, search summary].
- **Also surfaced by search but not relied on for any claim:** the GWAS of L2/L4 lineage-specific associations at https://pmc.ncbi.nlm.nih.gov/articles/PMC6440112/ (authors not recorded here, UNVERIFIED); and the systematic review of INH mutations at https://pmc.ncbi.nlm.nih.gov/articles/PMC4370653/ (katG315 64%, inhA-15 19% of phenotypic INH-R globally, per the search excerpt).

**Not verified this session:**
- the content of the Stage 1 code;
- whether VARIANTS is genome-wide;
- the exact gzip/zstd wrapping of the FASTA archive;
- whether `GENOMES.SUBLINEAGE` uses the Napier scheme;
- the grade of katG R463L in the 3rd ed.;
- any LLM provider's snapshot, cut-off or prices.

*No clinical, causal or publication claim is made. All pilot numbers quoted are DEV-ONLY figures from `STAGE1_REPORT.md`.*
