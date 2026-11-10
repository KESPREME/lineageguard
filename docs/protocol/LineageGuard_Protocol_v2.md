# LineageGuard-AMR: Pre-registered Study Protocol v2.0

**Title:** *Testing LLM-Guided Post-hoc Coefficient Editing for Out-of-Lineage* M. tuberculosis *Drug-Resistance Prediction: a sealed, leakage-audited lineage-transfer benchmark*

**Team:** Nipun Gupta and Moksh Maheshwari (students); Dr. A Robert Singh (guide).
**Protocol date:** 10 November 2026 (IST). **Status:** DRAFT for freeze. This version becomes binding only once the open decisions in Section 18 are filled in and the file hash is registered (Section 1.3).
**Supersedes:** the zeroth-review protocol (Sections C/D of `LineageGuard_Senior_Review.md`, 10 Nov 2026), as amended by `Gemini_Critique_Assessment.md` (10 Nov 2026).

**Evidence labels used throughout:** **[O]** observed in a primary source (with its access date); **[I]** our inference or design choice; **UNVERIFIED** could not be confirmed.

---

## 0. Plain statement of expectations

- **What this protocol is for.** It tests whether a frozen LLM, given the same information as a deterministic rule, makes better bounded coefficient edits than that rule.
- **The protected determinants carry most of the signal.**
  - **[O]** WHO 3rd ed. (30 Oct 2026) reports rifampicin Group 1+2 sensitivity of 92.2% overall. By lineage (25% allele-frequency threshold) it is L1 86.2%, L2 96.0%, L3 92.6% and L4 91.2%.
  - **[O]** The isoniazid figures are similar: L1 89.1%, L2 95.5%, L3 90.5%, L4 90.2% (Tables 4–5; accessed 10 Nov 2026).
  - **[O]** BIG-TB's public leave-one-lineage-out results give RIF AUC ≈0.96 and INH ≈0.90–0.92 (repository CSVs, accessed 10 Nov 2026).
  - **[I]** Most predictive signal therefore sits in features this protocol protects from editing, so the space an editor can improve is small.
- **A null result is a real and substantial possibility.** No probability is given, because none can be estimated honestly before the pilot. If the result is null, we report it as a benchmark finding.
- **No promises.** Nothing here promises a positive result, clinical validity, compliance with the WHO target product profile (TPP), or publication.
- **Legitimate routes to a positive result are pre-registered (Section 10.6).** They are:
  - better information given equally to all arms;
  - fair calibration;
  - endpoints with demonstrated headroom;
  - multiple pre-specified hypotheses under multiplicity control;
  - pre-specified secondary outcomes, namely edit-audit agreement, a temporal regrading audit and planted-confound recovery.

## 1. Administration

### 1.1 Roles
| Role | Person | Duties |
|---|---|---|
| Developers | Nipun Gupta, Moksh Maheshwari | Code, features, prompts, pilot analysis on source data only |
| **Test custodian** | **OPEN DECISION (Section 18).** Must not develop models or prompts. Recommended: Dr. A Robert Singh or a nominated lab member | Builds the cohort, holds the sealed files, runs the frozen evaluation once, releases pre-registered outputs only |
| Guide | Dr. A Robert Singh | Approves freeze; signs the deviation log |

### 1.2 Registration
- **Where to register.** OSF Registries, or a timestamped public Git tag plus a Zenodo DOI. The choice is an OPEN DECISION.
- **What to register:**
  - this file;
  - the SHA-256 hashes of the config, prompts, knowledge pack, code commit and data manifests;
  - the LLM snapshot identifier.
- **Two-stage freeze:**
  - **Freeze 1**, before the pilot: hypotheses, estimands, margins, decision rules and pilot rules.
  - **Freeze 2**, after the pilot and before any outer test: final prompt, budget, model snapshot and knowledge-pack hash.
  - The Freeze 2 contents may only be chosen by pre-registered pilot rules or source-only development.

### 1.3 Deviations
- Every change after Freeze 1 goes into a dated deviation log (`DEVIATIONS.md`) with its reason.
- Any change made after the outer test has been run, of any kind, turns the affected analysis into an **exploratory** analysis.

## 2. Background (brief)

- **Population structure.** Population structure and biased sampling can make AMR models rely on lineage-correlated variants whose value may not transfer. Examples: Yu, Wheeler & Barquist, *PLoS Biol* 2025; Billows et al., *Bioinformatics* 2023.
- **Lineage-associated variation can be real biology.** Examples:
  - background × mutation effects on INH resistance level (Fenner et al., *AAC* 2012;56:3047–53);
  - compensatory *rpoA/rpoC* variants (Comas et al., *Nat Genet* 2012);
  - intrinsic MIC differences by lineage (WHO 3rd ed.).
- **Related work already covers parts of this question:**
  - TB lineage-held-out benchmarking (BIG-TB, bioRxiv 2 Feb 2026 and repository);
  - LLM feature priors (LLM-Select, TMLR 2025; LLM-Lasso, arXiv:2502.10648; FREEFORM, AMIA 2025);
  - LLM post-hoc output correction (LLMCorr, Findings of ACL 2024);
  - LLM weight editing ("Sparks of Weight-Space Programming", blog, 2 Nov 2026; WeightLoop, arXiv:2611.07319, 5 Nov 2026; Wu, DNABERT-2 note, 3 Nov 2026);
  - multivariable regression grading of TB mutations (Kulkarni et al., *Nat Commun* 16:2149, 2025; metadata only).
- **Our contribution is an evaluation, not a new method.** We provide a pre-registered, leakage-audited, equal-information test of LLM coefficient editing for TB lineage transfer. We never claim to be "first".

## 3. Hypotheses and estimands

### 3.1 Notation
- **Confirmatory target lineages C.** A lineage enters C if, after de-duplication, it has ≥203 independent resistant isolates (equivalently ≥203 genomic blocks) for that drug. This gives ±3 pp precision at Se 0.95; the rule is inherited from v1.
- **Expected eligibility [O, pre-de-duplication counts].**
  - RIF: L2 1,847 and L4 1,938 qualify. L3 (370 before near-identity blocking) is borderline.
  - INH: L2, L3 and L4 likely qualify.
  - L1 (RIF ~119, INH ~163) is **descriptive only**.
- **Primary deterministic comparator.** D\* is the pre-registered *annotation-aware, grade-aware deterministic editor* (arm E3, Section 6). It is selected on inner source folds and receives exactly the same knowledge pack as the LLM.
- **LLM editor.** L is the LLM editor's *primary realization* (Section 8.4): the per-feature median of 5 independent runs.
- **Shared post-processing.** Every arm undergoes the same post-processing **P** (Section 7.4): a source-only intercept refit, then inner-fold threshold selection.
- **Brier score.** Brier_T(·) is the Brier score on the sealed lineage T, computed over isolates. The lineage-level average is used, so each lineage carries equal weight across C.

### 3.2 H1 (Study A, zero target labels): primary, two endpoints

**Estimand (per drug d ∈ {RIF, INH}):**

  θ_A,d = (1/|C_d|) · Σ_{T ∈ C_d} [ Brier_T(P(D\*)) − Brier_T(P(L)) ]   (positive favours the LLM)

- **H1-RIF:** θ_A,RIF > 0. This is the primary endpoint; RIF ECOFF 0.5 mg/L, UKMYC.
- **H1-INH:** θ_A,INH > 0. This is a pre-registered confirmatory endpoint under multiplicity control (Section 10.3); INH ECOFF 0.1 mg/L.
- **The ECOFFs.** They follow the CRyPTIC Consortium, *Eur Respir J* 2022;60:2200239, as recorded in the v1 review. They define a *research ECOFF endpoint*, not clinical resistance.
- **Safety co-primary (intersection–union; each must pass).** In every confirmatory lineage, at the source-locked threshold of each arm:
  - ΔSe = Se(P(L)) − Se(P(D\*)) has a lower 95% bound above −m_Se;
  - ΔSp has a lower 95% bound above −m_Sp.
  - The default margins are **m_Se = 2 pp and m_Sp = 1 pp**. They must be justified and frozen at Freeze 1 (Section 18).
- **Minimum effect of interest (MEI).** δ_A is set on the Brier scale.
  - Default: δ_A = 0.005 absolute Brier, or 5% of the unedited model's source pseudo-target Brier measured in the pilot, whichever is larger.
  - Rationale [I]: smaller differences are below what the inter-run and bootstrap noise of a 5-run LLM pipeline is likely to resolve, and are of negligible practical value.
  - The rule is fixed at Freeze 1. Its numeric value is computed by the pilot script from source data only.
- **Outcome classification (Section 11):** superiority, practical equivalence, inferiority or inconclusive.

### 3.3 H2 (Study B, few target labels): separate family

- **Setting.** The editor and all comparators get the same labelled **support set** from the target lineage. They are evaluated on a disjoint, block-separated **query set**.
- **Support design.** A simple random sample of whole genomic blocks giving **n = 50 isolates (primary)** or **n = 20 (secondary)**. The draw is conditioned on containing ≥2 resistant and ≥2 susceptible isolates; draws that fail are redrawn, and the redraw rate is reported.
  - **50 draws** are made per lineage, drug and n, using a pre-registered seed list.
  - **Why random rather than class-stratified sampling (changed from v1 D15's "k per class").** A balanced support set would hide the target prevalence and bias any intercept fitted on it.
  - Class-stratified support with a known-prevalence correction is reported as a sensitivity analysis only.
  - Notation: the label budget n is called *k* in v1 and in the arm labels (L_k, P_k).
- **Estimand:**

  θ_B,d,n = (1/|C_d|) Σ_T E_draws[ Brier_Q(P_n(B\*)) − Brier_Q(P_n(L_n)) ]

- **B\*, the primary Study B comparator.** This is the **deterministic editor + the same k labels** (arm F4):
  - E3's edits, followed by a warm-started ridge update of non-protected coefficients toward the source solution;
  - λ is selected on source pseudo-target simulations in the pilot.
- **L_k, the LLM editor given the support-set summary statistics.**
  - It sees per-feature counts of R/S carriers in the support set; it does not see isolate rows.
  - The same post-processing P_k applies to all arms: the source-plus-support intercept refit (Section 7.4).
- **H2-d:** θ_B,d,50 > 0 (n = 50), with the same safety co-primaries computed on the query sets.
- **Study A and Study B stay separate.** A failed Study A is never relabelled as Study B (v1 D15).

### 3.4 Pre-registered secondary hypotheses and outcomes (not confirmatory)

| ID | Question | Estimand / outcome | Why it is a legitimate positive-result path |
|---|---|---|---|
| S1 | LLM vs refit / calibration / output correction | θ vs arms E5 (remove-and-refit), C1 (calibration-only), O1 (LLMCorr-style) | Shows whether editing beats the cheap alternatives |
| S2 | Weights-aware vs annotation-only LLM | θ(L vs X1) | Separates "weight reading" from "LLM feature prior" (v1 D14) |
| S3 | **Edit-audit agreement** | (a) Fraction of LLM attenuations falling on WHO 3rd-ed. Group 4/5 or silent variants vs on Group 3/unlisted non-silent variants. (b) Zero protected-set violations (by construction). (c) Cohen's κ between the LLM's and D\*'s edit sets | Interpretability and audit value, even under a Brier null. Agreement with the WHO rules the LLM was *given* is reported as *consistency*, not discovery |
| S4 | **Temporal regrading audit** | Run the LLM editor with a knowledge pack frozen to **WHO 2nd ed. (2023)**. For variants Group 3 in the 2nd ed. and regraded in the 3rd ed. (30 Oct 2026), test whether "protect" vs "attenuate" decisions predict upgrade (→1/2) vs downgrade (→4/5) better than D\*'s decisions (AUROC, permutation p) | A genuinely prospective-style test of the LLM's biological prior. **Valid only if the LLM snapshot's training cut-off is before 30 Oct 2026**; otherwise it is reported as contaminated |
| S5 | **Planted-confound recovery** | Precision and recall of flagging planted neutral lineage proxies vs planted genuine lineage-specific determinants (semi-synthetic) | Tests selectivity. Kept separate from real-data tuning |
| S6 | Worst-lineage performance | Max over T of Brier_T | Robustness |
| S7 | Ranking | ΔAUROC and ΔPR-AUC per lineage (clustered) | Ranking vs calibration decomposition |
| S8 | Cost-effectiveness | Tokens, US$/INR, wall time per unit ΔBrier | Practical value |
| S9 | Site robustness | θ re-estimated excluding the dominant site in each lineage (L3 site 06; L4 site 05) and with site-held-out splits | Site–phylogeny confounding |

## 4. Data and cohort

### 4.1 Source
- **Dataset.** CRyPTIC Consortium Dataset **v3.4.1**, Zenodo DOI 10.5281/zenodo.22128395, published 12 Sep 2026, CC-BY 4.0 **[O, Zenodo API, 10 Nov 2026]**.
- **Freeze the files by MD5** (from the Zenodo record): GENOMES, DST_SAMPLES, UKMYC_PHENOTYPES, UKMYC_PLATES, MUTATIONS, VARIANTS, SITES and NC_000962.3.fasta. VCF_FILES are needed only for the distance matrix.
- **Denominators [O].** Several counts describe different things:
  - 53,897 = v3.4.0 samples with genetics and at least one DST result;
  - 53,916 VCFs; 53,975 FASTAs;
  - 54,057 GENOMES rows.
  - Report the analysable N per drug, never a single "dataset N".
- **Banned as labels or editor inputs:** `PREDICTIONS` and `EFFECTS`, which are catalogue-derived, and `GENOMES.WGS_PREDICTION_STRING`.

### 4.2 Label rule (per drug)
- **Reads and quality filters.** Day-14 read only; `PHENOTYPE_QUALITY = HIGH`; `TRUST_PHENOTYPES = true`; `DUPLICATED_IMAGE = false`.
- **Binary call.** `BINARY_PHENOTYPE` ∈ {R, S}, checked against the ECOFF using the MIC string.
- **Censoring.** An MIC interval lying wholly on one side of the ECOFF supports a label. An interval that straddles the ECOFF is excluded and counted. Midpoints are never imputed.
- **Multiple plates per isolate.** Pre-specified rule: keep the earliest HIGH-quality, trusted plate. Discordant duplicates are excluded and counted.
- **Lineage.**
  - Use `GENOMES.LINEAGE` L1–L4 only.
  - Exclude mixed calls or `N_LINEAGES ≥ 2`, *M. bovis*/BCG, L5–L7 and animal clades. Report their counts.
  - This field is label-blind and comes from a barcode, so it is not derived from the phenotype.

### 4.3 De-duplication and genomic blocking
1. **Order of removal.** Remove duplicates by run, sample or BioSample accession. Then de-duplicate by (site, SUBJID), keeping one isolate per patient with a pre-specified rule (earliest).
2. **Near-identity blocking.**
   - Compute pairwise SNP distances **within each lineage** from the frozen VCFs. Use pre-specified masking: exclude PE/PPE and repetitive regions and drug-resistance loci, using a published mask list (version to be pinned; OPEN DECISION whether to use the mask list shipped with the pipeline).
   - Cross-lineage pairs differ by far more than 25 SNPs, so within-lineage computation is sufficient [I].
   - Use single-linkage blocks at **12 SNPs (primary)**, with 5 and 25 SNPs as sensitivity analyses. 12 SNPs is a blocking choice, not a transmission rule.
3. **Blocks are the resampling and assignment unit.** A block never spans two partitions (training, inner fold, support or query).
4. **Feasibility report.** The custodian reports lineage × site × drug × R/S counts **after** steps 1–3, with exclusion counts. This report contains counts only; no genotype–phenotype associations.

### 4.4 Known circularity and overlap (cannot be removed; must be handled)
- **The circularity [O].**
  - CRyPTIC BMD data are a Category 3 source for WHO 2nd and 3rd ed.
  - WHO's grading (SOLO) algorithm was adapted from CRyPTIC methods.
  - WHO also ingested public ENA/NCBI genomes.
  - The WHO 3rd ed. data cut-off was 5 Jul 2025; the full WHO dataset is not public (WHO 3rd ed. §3; accessed 10 Nov 2026).
- **[I] Consequence 1.** WHO grades are partly *learned from labels of isolates in our cohort*. That includes the target lineages. Absolute performance of any grade-using arm is therefore optimistic.
- **[I] Consequence 2.** In the **primary contrast**, both the LLM and D\* receive the same grades. The circularity cannot create an LLM-specific advantage through the grades themselves. It could still interact with LLM pretraining, which may contain CRyPTIC/WHO papers.
- **Handling:**
  - (i) Name the study "knowledge-assisted lineage transfer".
  - (ii) Run arm X4, the same pipeline with a WHO 2nd-ed. pack (data cut-off earlier; still overlapping).
  - (iii) Run arm X5, a no-grade pack with annotations only, as a grade-free sensitivity analysis.
  - (iv) Report the catalogue rule predictor (B2) as a reference point, not as an independent truth.
  - (v) Disclose the LLM training cut-off.
- **External validation.** No independent external cohort is currently identified. The study is therefore labelled an **internal lineage-transfer benchmark** (v1 D9). BIG-TB is not independent of CRyPTIC.

### 4.5 Site–phylogeny confounding
- **[O, v1 counts]** Site and lineage are tangled:
  - 70% of L3 RIF-resistant isolates (265/379) come from site 06;
  - 57% of L4 RIF-resistant isolates (1,107/1,956) come from site 05.
  - Holding out a lineage therefore partly holds out sites.
- **Handling:**
  - (i) Report per-site counts in the feasibility table.
  - (ii) Run S9: drop the dominant site and refit the θ estimate.
  - (iii) Use a secondary **site-held-out** split within the source lineages.
  - (iv) Use a bootstrap that resamples blocks within lineage, plus a site-stratified bootstrap as a sensitivity analysis.
  - (v) Success requires that the effect does not reverse sign when the dominant site is excluded (Section 11.3).
  - (vi) Source-lineage reweighting arms (Section 6) use lineage × phenotype groups. Site is recorded as a covariate for diagnostics only and is **never** a model feature.

## 5. Splits, sealing, features and knowledge pack

### 5.1 Splits
- **Outer loop.** Leave one lineage out over the confirmatory lineages in C_d. The confirmatory set is determined by the custodian from counts only.
  - L1 is never a confirmatory target. It is *always* in the training data of other folds and is evaluated descriptively only in its own fold.
  - **[I] Decision required at Freeze 1:** whether the L1-held-out fold is run at all. Default: yes, descriptive.
- **Inner loop (inside each outer fold's source).**
  - Leave one source lineage out (pseudo-target) for every source lineage with ≥100 independent resistant isolates.
  - Otherwise, use block-stratified 5-fold CV.
  - Everything is selected here: preprocessing, penalty α/λ, the deterministic-editor family and grid, the edit budget, the threshold and Study B λ.
- **Secondary splits:**
  - a cluster-blocked isolate-stratified split (interpolation reference);
  - a site-held-out split.
  - Both are reported separately.

### 5.2 Sealing mechanics
1. **Build.** The custodian builds the cohort and, for each outer fold *k*, writes `source_k/` (development) and `sealed_k/` (test). `sealed_k/` is encrypted (e.g. `age` or GPG with the custodian's key), and its SHA-256 is published at Freeze 1.
2. **Physical separation.** Developers only ever receive `source_k/` for the fold they are working on. Files of a lineage that is a test lineage in fold *k* are never placed in fold *k*'s development directory.
   - **[I] Inherent limitation of leave-one-lineage-out:** every lineage is a source in some other fold, so developers see every lineage's data as *source* at some point. Section 12.5 handles this.
3. **Study B support sets** are drawn by the custodian from `sealed_k/` with a pre-registered seed list. They are released only to Study B runs. Query sets stay sealed.
4. **One-shot evaluation.** At Freeze 2, the frozen evaluation script (commit hash registered) is run once by the custodian on `sealed_k/`. It outputs only the pre-registered tables. Re-runs are allowed only for documented crashes, with identical code.
5. **Sequence.** Outer evaluation for Study A happens after Freeze 2. Study B support sets are released only after Study A results are locked, so that Study B cannot influence Study A.

### 5.3 Features (per drug; fitted within source)
- **Loci.** Drug-relevant loci as listed in WHO 3rd ed. Web Annex B gene coordinates. The exact gene list is to be copied from the annex at Freeze 1; here it is UNVERIFIED until copied.
  - Minimum for RIF: *rpoB*, *rpoA*, *rpoC*.
  - Minimum for INH: *katG*, *fabG1–inhA* region (WHO numbering relative to the *inhA* start codon), *inhA*, *ahpC* and its promoter, *furA*.
- **Variant features.** Binary, reference-normalised (H37Rv NC_000962.3) SNPs and short indels. Use the MUTATIONS/VARIANTS tables, which are genotype-derived and label-free.
  - Primary call threshold: allele frequency ≥ 0.75, matching WHO. Sensitivity analysis: ≥ 0.25.
- **Rule-derived aggregate features.** These are label-free deterministic functions of genotype:
  - `rpoB_RRDR_nonsilent_any` (codons 426–452, including deletions affecting the RRDR);
  - `katG_LoF_any` (frameshift, premature stop, start loss, large deletion);
  - `inhA_promoter_any`;
  - **`ahpC_comp_with_katG_G3`**: a pre-registered approximation of WHO's isolate-level compensatory rule. Phasing is impossible from consensus calls, so it means co-presence at ≥0.75 allele frequency.
  - These let the model score variants never seen in the source data. They are **protected**.
- **Frequency filter.** Keep a variant if it has ≥5 carriers in the source data; fit this per fold. Rarer variants are pooled into gene × consequence aggregate features.
- **Missing data.** A no-call at a feature position is set to 0, and a per-locus missingness indicator is added.
  - Sensitivity analysis: exclude isolates with a no-call in the RRDR, *katG* codon 315 or the *inhA* promoter.
  - Never treat "unseen" as "susceptible" in the rule predictor; the WHO rule predictor reports such cases as indeterminate.
- **Linkage blocks.** Group features whose source-data |r| ≥ 0.9. Budgets count blocks, not features. This is necessary because only sums of linked coefficients are identified (v1 D16.3).

### 5.4 Knowledge pack (frozen, hashed, label-free; identical for LLM and deterministic arms)
| Field | Source (pinned) | Label-free? |
|---|---|---|
| WHO 3rd-ed. grade per drug, after additional grading rules; Group 3, Group 4/5 and unlisted kept distinct | WHO 3rd ed. graded mutation list (xlsx) + rules, 30 Oct 2026; file hash | Derived from WHO's labels, which overlap CRyPTIC (Section 4.4); disclosed |
| WHO 2nd-ed. grade (arm X4 only) | WHO 2nd ed., 15 Nov 2023 (corrigenda Jan 2024) | As above |
| Consequence type (synonymous / missense / nonsense / frameshift / in-frame indel / promoter / intergenic) | Deterministic from H37Rv annotation + pinned annotator version (e.g. gumpy/gnomonicus as used by CRyPTIC; version recorded) | Yes |
| Amino-acid change and BLOSUM62 score; polarity/charge change | Static BLOSUM62 matrix (Henikoff & Henikoff 1992) | Yes |
| Codon position relative to RRDR (426–452) and to the rifampicin contact residues | Distance computed from **PDB 5UHC** (*M. tuberculosis* transcription initiation complex with rifampin; released 12 Apr 2017; RCSB accessed 10 Nov 2026) | Yes |
| Gene functional class (target / prodrug activator / efflux / compensatory / regulator) | Dated literature list compiled **before** Freeze 1, with citations (e.g. WHO 3rd ed. text; Comas 2012 for *rpoA/rpoC*) | Yes, but expert-curated; curation is frozen and released |
| Source-only statistics: β_j (scaled), carriers, R/S among carriers, source-lineage distribution, linkage block ID, bootstrap stability | Computed in `source_k/` only | Uses source labels only (allowed) |

- **Excluded from the pack:** target genotypes or frequencies; any target label; CRyPTIC `EFFECTS`/`PREDICTIONS`; web access; isolate rows or accessions.
- **Lineage blinding (imperfect).**
  - Source lineages are shown under anonymised stratum codes. The target lineage is not named.
  - **[I] The blinding is imperfect.** An LLM can infer lineages from well-known barcode variants, and the missing lineage can be inferred by elimination.
  - We therefore run arm X6, which explicitly names the lineages. A gap between L and X6 is reported as evidence of lineage-knowledge use.

## 6. Arms

**Tier 1** is mandatory for the confirmatory analysis. **Tier 2** is pre-registered but may be dropped *before Freeze 2* for time reasons, with a logged deviation; it may never be dropped after results are seen. **Tier 3** is stretch work.

| ID | Arm | Information | Tier |
|---|---|---|---|
| B0 | Unedited penalised LR (elastic net), after P | Source | 1 |
| B1 | Constant-prevalence predictor (source prevalence) | Source | 1 |
| B2 | WHO 3rd-ed. catalogue rule predictor (Groups 1/2 after rules → R; indeterminate handled explicitly; reported as probabilities by source-calibrated mapping for Brier) | Pack | 1 |
| B3 | TB-Profiler, pinned version and database (same overlap audit) | External DB | 3 |
| E1 | Deterministic naive rule: "lineage-associated and not protected → shrink" (diagnostic) | Pack + source stats | 1 |
| E2 | Grade-aware deterministic rule (v1 D6.3b; never treats unlisted as neutral) | Pack + source stats | 1 |
| **E3 = D\*** | **Grade + annotation-aware deterministic editor.** Pre-specified family, e.g. shrink score = f(lineage association, grade class, consequence class, BLOSUM62, RRDR/pocket distance, carrier count, stability); grid of thresholds × multipliers × budget; selected on inner pseudo-target folds | **Same pack as L** | 1 |
| E4 | Masking: zero the E3-selected features in place, then P | Same | 1 |
| E5 | Remove the E3-selected features, then refit LR (coefficients and intercept readjust) | Same + source labels | 1 |
| E6 | Regularised retraining: L1/L2 grid; annotation-weighted penalty factors (LLM-Lasso-style; penalty factors from a deterministic map of the pack) | Same | 2 |
| E7 | LLM-Lasso-style penalty factors generated by the same frozen LLM | Same + LLM | 2 |
| E8 | Source-group reweighting / regularised Group DRO (lineage × phenotype groups, adequately populated) | Source | 2 |
| E9 | Billows-style parsimony-weighted RF; PRPS-filtered LR | Source + tree | 3 |
| C1 | Calibration-only: Platt / intercept-slope on source inner folds (cannot change AUROC) | Source | 1 |
| O1 | Output-level correction: exact logit-offset equivalent of L's edits (sanity check, must equal L) and a source-only LLMCorr-style corrector | Source | 1 (sanity) / 3 |
| R1 | Matched-budget random edits (matched on count, scale, |β|, prevalence, block; 200 seeds) | Same budget | 1 |
| R2 | Distilled-rule replica: before unsealing, translate L's frozen rubric into deterministic rules using development decisions only | Same | 2 |
| **L** | **LLM editor (primary realization, Section 8.4)** | **Pack + source stats + coefficients** | 1 |
| X1 | Annotation-only LLM (sees names, grades and annotations; no coefficients or source statistics) | Pack only | 1 |
| X2 | Masked-name LLM (variant IDs replaced by opaque tokens; annotations kept) | Pack minus names | 2 |
| X3 | Shuffled-name LLM (names permuted relative to annotations and statistics) | Corrupted | 2 |
| X4 | LLM with WHO 2nd-ed. pack (also used for S4) | Older pack | 1 |
| X5 | LLM with no-grade pack (annotations + statistics only) | Grade-free | 2 |
| X6 | LLM with lineage names revealed (blinding check) | Pack + names | 2 |
| D1 | Diagnostics: lineage-only predictor; nearest-genomic-neighbour predictor | Source | 2 |
| **Study B** | F1 intercept-only recalibration on k labels; F2 ridge/LR warm-start update on k labels; F3 last-layer refit (DFR-style; for LR = refit of non-protected coefficients with source-anchored penalty); **F4 = B\*: E3 edits + F2-style update**; F5 WeightLoop-style numerical editor (closed-form supervised residual fit within the edit grid); F6 Study A LLM policy without labels; **L_k**: LLM editor with support-set summaries | Equal label budget k | F1, F2, F4, F6, L_k: 1; F3, F5: 2 |

- **Primary contrast:** L vs E3 (θ_A).
- **Key secondary contrasts (S1, S2):** L vs E5, L vs C1, L vs X1 and L vs R2.
- **Inferential status.** All other arms are descriptive, with intervals but no hypothesis tests.

## 7. Editor constraints and shared post-processing

### 7.1 Edit operation
- **Allowed edits.** β′_j = s_j · β_j, with s_j ∈ {1, 0.75, 0.5, 0}, applied per *linkage block* (one multiplier per block).
- **Protected set (s_j = 1, enforced by the validator):**
  - WHO 3rd-ed. Group 1/2 variants for the study drug, after the additional grading rules;
  - all rule-derived aggregate features (Section 5.3), including the *ahpC*–*katG* compensatory feature;
  - missingness indicators.
- **Forbidden:** sign reversal; new features; direct edits to the intercept or threshold (these are set only by P); and edits to more than B blocks.
- **Budget.**
  - B is the number of blocks edited.
  - Cap: the change in total source contribution, Σ_i |Σ_j (β_j − β′_j) x_ij| / n_source, must not exceed κ.
  - Grid: B ∈ {5, 10, 20} and κ ∈ {0.1, 0.25, 0.5} logit.
  - Each editor's (B, κ) is selected on inner pseudo-target folds by that editor's own performance. L uses pilot runs (Section 12). For parity, also report every editor at the common pair (B, κ) = (10, 0.25).

### 7.2 Output contract (LLM)
- **Format.** Validated JSON. One record per block: `block_id`, `scale` ∈ grid, `evidence_ids` (from the pack), `rationale` (≤40 words, falsifiable), or `abstain`.
- **Explicit no-op.** `{"edits": []}` is valid.
- **Retries.** Invalid JSON gets one schema-repair retry only, with the identical prompt plus the validator error. If that fails, the run falls back to a no-op.
  - Retries triggered by the *content* of an edit are forbidden.
- **Validator outcomes.** Edits to protected features, out-of-grid values or budget violations are **rejected per item** (that item becomes a no-op) and counted. They are not silently corrected.

### 7.3 Deterministic and random editors
- These follow the same contract and the same validator.

### 7.4 Shared post-processing P (applied identically to every coefficient-changing arm and to B0)
1. **Intercept refit (primary).**
   - Holding the edited coefficients fixed as an offset, re-estimate β₀ by maximum likelihood on the outer fold's **source training data**. This solves Σ_i (y_i − σ(β₀′ + x_iᵀβ′)) = 0, so the mean predicted probability equals the source prevalence exactly.
   - This uses source data only, a single parameter, and involves no selection.
   - Sensitivity analysis 1: Platt (intercept + slope) on inner source out-of-fold predictions.
   - Sensitivity analysis 2: the mean-logit correction β₀′ = β₀ + Σ_j (β_j − β′_j) x̄_j. It preserves the source mean logit, not the mean probability (Jensen; see `Gemini_Critique_Assessment.md` §3.3).
2. **Threshold.**
   - Re-select the operating threshold per arm on inner source out-of-fold predictions, targeting **source specificity 0.98**. This value is contextual only; it is not a TPP claim.
   - The threshold is then locked before unsealing.
3. **Study B (P_k).** The intercept is refit by maximum likelihood on the source training data plus the support set. Support isolates get unit weight; this is pre-specified, and no weight tuning is allowed. The threshold stays source-locked.
4. **Limitation.** Under a target prevalence shift, *no* source-only correction guarantees target calibration [I]. Study A reports the Brier decomposition (Section 9) so that prevalence effects are visible and are not credited to any editor.

## 8. LLM specification, prompt freeze and nondeterminism

### 8.1 Model
- **Primary model.** One frontier API model, pinned to an exact **dated snapshot ID** (OPEN DECISION, Section 18), with the provider, region and API version recorded.
- **Recommended replicate.** One **open-weights** model run locally or on Colab, pinned by weight hash, for reproducibility. It is reported as a secondary replicate, not substituted post hoc.
- **Disclosures.** Record the training cut-off as stated by the provider. If the cut-off is after 30 Oct 2026, S4 is marked "contaminated". If the cut-off is unstated, S4 is reported as "contamination unknown".
- **Deprecation.** If the snapshot is withdrawn before the outer runs, the pre-registered fallback is the open-weights replicate, which then becomes primary, with a logged deviation. We never switch to an arbitrary newer model.

### 8.2 Prompt pre-registration
- **Prompt files.** System prompt, task template and few-shot exemplars. Exemplars may come **only** from synthetic or planted data, never from CRyPTIC.
- **Freeze.** The files are version-controlled and hashed at Freeze 2.
- **Development.** Prompt development is done on pilot pseudo-targets only (Section 12). Every version and every pilot score is logged in `prompt_log.csv`.
- **After Freeze 2.** Any edit creates a new version and makes the analysis exploratory.

### 8.3 Decoding and tools
- **Settings.** Temperature 0, or the provider minimum, with a fixed seed where supported. No tools, no browsing, no retrieval beyond the provided pack.
- **Context handling.** Context-length limits are handled by a pre-specified deterministic chunking of blocks, sorted by gene then position, with a fixed chunk size. Chunk outputs are merged by block ID.

### 8.4 Nondeterminism and primary realization
- **[I] Nondeterminism.** API models can be nondeterministic even at temperature 0. We therefore run **R = 5 complete independent realizations** per fold and per drug. Each is a fresh session with the same frozen inputs.
- **Primary realization L.** For each block, take the **median** of the 5 multipliers. Ties are broken toward the larger multiplier, which is the more conservative choice. The result is then validated and budget-clipped, with the deterministic tie-break below.
  - Budget clipping: keep the edits with the largest agreement count, then the smallest |change|.
- **Also reported:**
  - each individual realization's θ;
  - between-run agreement (Fleiss κ on block decisions);
  - the number of runs with Δ > 0.

### 8.5 Logging
- Log the prompts, raw outputs, validator decisions, token counts, cost, wall time, snapshot ID, timestamps (IST and UTC) and hashes.
- Release everything, including failures and no-ops.

## 9. Metrics

- **Primary.** Equal-lineage macro-Brier, and θ as defined in Section 3.
- **Brier decomposition.** Per lineage:
  - calibration-in-the-large (mean prediction minus prevalence);
  - the Murphy decomposition (reliability, resolution, uncertainty).
- **Safety co-primary.** Se (= 1 − VME rate) and Sp (= 1 − ME rate) at locked thresholds, per lineage, with simultaneous intervals.
- **Secondary:**
  - AUROC (clustered);
  - PR-AUC with the estimator and the prevalence printed alongside;
  - log loss;
  - calibration intercept and slope;
  - reliability plots;
  - worst-lineage Brier;
  - false-susceptible counts by WHO grade of the isolate's variants;
  - edit validity rates;
  - edit stability (bootstrap of the source data → re-edit, for deterministic arms; κ across runs for LLM arms);
  - cost.
- **Edit audit (S3).**
  - Distribution of edits across grade × consequence classes.
  - Protected-set violation attempts (rejected count).
  - Cohen's κ of the L and E3 edit sets.
  - For every edited block with published lineage-background or epistasis evidence (challenge panel), a narrative entry.

## 10. Analysis plan

### 10.1 Uncertainty
- **Paired cluster bootstrap.**
  - Within each confirmatory lineage, resample **genomic blocks** (patient-de-duplicated) with replacement: 2,000 replicates, rising to 10,000 if a Holm-adjusted p is within 0.005 of α. The seed is fixed.
  - All arms are evaluated on the same resampled isolates (paired).
  - θ is the average over lineages of the per-lineage resampled Δ, and the lineages are resampled independently.
- **Confidence intervals.** Percentile 95% CIs, with BCa as a sensitivity analysis.
  - The one-sided bootstrap p-value is the proportion of θ\* ≤ 0, with a +1 correction.
- **Site.** Site and phylogeny are crossed. A site-stratified bootstrap is reported as a sensitivity analysis.
- **AUROC.** Use clustered-ROC methods (Obuchowski 1997), or the same block bootstrap. Never use independent-sample DeLong.
- **Study B.** A hierarchical bootstrap: resample support draws (from the 50), then query blocks. Report the across-draw distribution of Δ (median, IQR, 10th–90th percentiles, and the fraction of draws with Δ > 0).
- **LLM realizations.** Inter-run variability is reported but is **not** pooled into the bootstrap for the primary realization. A sensitivity analysis treats realization as an additional resampling level.

### 10.2 What the claim covers
- **Scope.** With 2–3 confirmatory lineages, the result is a named, finite set of transfer results. It supports no claim about a "population of lineages", and no t-tests are run across folds or seeds.

### 10.3 Multiplicity
- **Two families.** Study A and Study B are distinct, separately pre-registered questions (v1 D15), so each gets its own family-wise one-sided α = 0.025.
  - **Family A:** H1-RIF and H1-INH, with **Holm** across the two.
  - **Family B:** H2-RIF and H2-INH, Holm across the two, at n = 50 only. n = 20 is secondary.
- **RIF is named "primary" for narrative and sample-size purposes.** Holm treats RIF and INH symmetrically, so a RIF null does not block an INH test.
- **Headroom no-go.** A hypothesis can be removed **before unsealing** by the pre-registered headroom rule (Section 11.1). Holm then runs over the hypotheses that remain. The removal is reported.
- **Sensitivity analysis.** Bonferroni across all four confirmatory hypotheses (one-sided 0.00625 each) is also reported.
- **Safety co-primaries.** These are intersection–union tests (every one must pass), so no α adjustment is needed.
- **Secondaries.** S1–S9 are reported with unadjusted 95% CIs and labelled *secondary*. They are never promoted to confirmatory status.

### 10.4 Superiority, equivalence and the minimum effect of interest
| Outcome | Rule (per hypothesis) |
|---|---|
| **Superior, practically important** | Holm-adjusted p < 0.025, θ̂ ≥ δ, and all success conditions (Section 11.3) met |
| **Superior, below MEI** | Holm-adjusted p < 0.025, but θ̂ < δ. Report it as statistically detectable but practically small |
| **Practically equivalent** | 90% CI entirely within (−δ, +δ) (TOST) |
| **Inferior** | Upper 95% bound < 0 |
| **Inconclusive** | None of the above. A wide interval is *not* evidence of equivalence |

### 10.5 Missing data and failures
- **Excluded isolates.** Isolates excluded by the label rules are counted, not imputed.
- **Failed LLM runs.** A failed run (API error) is retried up to 3 times for transport errors only. A persistent failure is recorded as a no-op realization and still counts in the median.

### 10.6 Legitimate positive-result paths (all pre-registered here)
1. **Equal information.** Better information is given **equally** to all arms (Section 5.4).
2. **Fair calibration** for all arms (Section 7.4).
3. **Headroom-screened endpoints.** Endpoints are screened for headroom on source-only data (Section 12), using a rule fixed in advance.
4. **Multiple confirmatory hypotheses** under Holm control (Section 10.3).
5. **Pre-specified secondary outcomes** S3 (edit audit), S4 (temporal regrading), S5 (planted-confound recovery) and S8 (cost). A Brier null combined with, for example, a significant S4 result is reportable as exactly that.

**Forbidden at every stage:**
- choosing a drug, metric, lineage, realization, budget or prompt after seeing outer test results;
- tuning on test data;
- recalibrating only the LLM arm;
- suppressing all lineage-associated features;
- treating Group 3 or unlisted variants as neutral;
- causal wording ("identified shortcuts").

## 11. Decision rules

### 11.1 Pre-test no-go (any one stops or renames the affected hypothesis)
- **Too few lineages.** Fewer than 2 confirmatory lineages for a drug after de-duplication: that drug's hypothesis becomes descriptive.
- **Unresolved duplicate overlap**, or invalid edit execution in the dry run.
- **No credible E3 comparator.** E3 fails to run, or fails its unit tests.
- **Headroom no-go.** If the source-only pilot's median H_oracle < δ for a drug and study, that hypothesis is reported as **"insufficient headroom"** and not tested (Section 12.4).
- **Uncontrolled target information.** Any is detected (audit script), for example target files present in a development directory. The affected fold is invalidated and rebuilt.

### 11.2 Stopping rules during the study
- **No interim looks** at outer test data. There is exactly one outer evaluation per fold.
- **Cost overrun.** If LLM cost reaches 80% of the pre-registered budget before Freeze 2, Tier 2 LLM arms are dropped in this order: X3, X2, X6, X5, E7. The drop is logged before any outer run.
- **Safety stop.** If the dry run on pseudo-targets shows protected-set violations getting past the validator, stop and fix the validator before Freeze 2.

### 11.3 What counts as success (research-go) for a confirmatory hypothesis
All of the following must hold:
1. **Statistical.** Holm-adjusted p < 0.025 (θ lower bound > 0).
2. **Safety.** Safety co-primaries pass in **every** confirmatory lineage.
3. **Direction.** θ̂_T > 0 in every confirmatory lineage.
4. **Runs.** At least 4 of the 5 individual realizations give θ̂ > 0.
5. **Site robustness (S9).** Excluding the dominant site does not reverse the sign of θ̂.
6. **Cost.** Cost is reported.

- **Scope of a success.** A success supports only: "in this internal, knowledge-assisted benchmark, the frozen LLM editor outperformed an equal-information deterministic editor". It does not support claims of clinical utility, causality or transportability without independent replication.

### 11.4 "No demonstrated LLM value" (from v1 D14, retained)
Conclude "no demonstrated LLM value" if any of the following holds:
- L does not beat E3, R2, E5 or C1;
- X1 (annotation-only) performs as well as L. In that case call it an "LLM feature prior", not weight reading;
- X2/X3 (masked or shuffled names) perform as well as L;
- gains appear only in planted data, in one lineage, at one site or in one run;
- any safety margin fails.

## 12. Feasibility and headroom pilot (source-only; no sealed lineage touched)

### 12.1 Principle
- **Where it runs.** All pilot computation happens inside `source_k/` for each outer fold *k*, using nested leave-one-source-lineage-out pseudo-targets.
- **Who runs it.** The pilot script is frozen at Freeze 1. Developers may run it, because it only reads `source_k/`.

### 12.2 Pseudo-targets
- **Choice.** For fold *k*, every source lineage with ≥100 independent resistant isolates is a pseudo-target P. The model trains on S_k \ {P}.
- **Expected structure.** Example: in the fold where L4 is sealed, the pseudo-targets are L2 and L3 (RIF; L3 if eligible), and L1 is used for training only.

### 12.3 Pilot statistics (per fold, P, drug)
- **H_oracle.** Approximate oracle headroom: the best ΔBrier vs B0 achievable within the allowed grid and budget, after P.
  - It is found by greedy forward block selection using pseudo-target labels, which is allowed because P is source data.
  - It is a lower bound on the true oracle and an *upper reference* for any editor.
- **H_E3.** ΔBrier vs B0 of the inner-selected E3.
- **Room** = H_oracle − H_E3.
- **Unexplained resistance.** The fraction of pseudo-target resistant isolates with no protected feature.
- **C1 effect.** The calibration-only ΔBrier.
- **Variance estimates** of the paired block bootstrap, for the power simulation (Section 13).
- **Study B quantities.** Across-draw SD of Δ for F1, F2 and F4 at n = 20 and n = 50, using pseudo-target support draws.
- **LLM pilot runs (optional, logged).** L on pseudo-targets for prompt development, and for choosing (B, κ) for the LLM.

### 12.4 Pilot decision rules (frozen at Freeze 1)
- **Veto only, never endpoint selection.**
  - For each drug and study: if the median across folds and pseudo-targets of H_oracle is < δ, declare "insufficient headroom" (Section 11.1).
  - If Room's pooled bootstrap lower bound is ≤ 0, record "low expected LLM room". The hypothesis is still tested; the label is reported up front.
- **Fold-local tuning only.** Budget (B, κ), Study B λ and the prompt version for fold *k* are chosen from fold *k*'s pseudo-targets only, by pre-specified argmin rules.
- **Power check.** If the simulated power of a hypothesis at θ = δ is < 50%, it is still tested. It is labelled "under-powered" in advance, so a null result is read correctly.

### 12.5 Residual leakage caveat (disclosed)
- **[I] Why some leakage remains.** In leave-one-lineage-out, a lineage that is sealed in fold *k* serves as a pseudo-target in other folds. Aggregating pilot statistics across folds therefore exposes developers to transfer results involving every lineage.
- **Mitigation (pre-registered default, "A"):**
  - Global decisions (endpoint order, MEI rule, margins) are fixed at Freeze 1 from public priors only: WHO 3rd-ed. Tables 4–5 and the BIG-TB README.
  - Pooled pilot results may only **veto**.
  - Tuning is fold-local.
- **Alternative ("B"; OPEN DECISION):** designate L3 as a sacrificial pilot lineage that is never confirmatory.

## 13. Sample size and power

### 13.1 Study A
- **Precision rule.** ≥203 independent resistant isolates gives ±3 pp precision at Se 0.95 (v1).
- **Power for θ.** This depends on the paired-Δ variance, which is unknown until the pilot. The pilot's bootstrap variance gives the simulated power at θ = δ (Section 12.4).
- **[I] Practical expectation.** Paired Brier differences between two similar editors have small variance. Precision is likely to be limited by the *small size of the true effect*, not by n.

### 13.2 Study B (pre-de-duplication counts; `gemini_check/studyB_calcs.txt`)
- **Support composition.** Support sets are random block samples (Section 3.3), so they preserve the target prevalence.
  - **Expected resistant isolates (computed):** RIF L1 4.1 (n = 20) / 10.2 (n = 50); RIF L4 6.8 / 16.9; RIF L2 9.0 / 22.6; INH L1 5.8 / 14.4.
  - **P(fewer than 2 resistant), triggering a redraw:** RIF L1 0.064 at n = 20 and 0.0002 at n = 50.
- **Approximate SE of a logit intercept estimated from the support set:** 0.45–0.55 at n = 20 and 0.28–0.35 at n = 50.
  - **[I]** Adaptation therefore varies substantially between draws.
- **Query sets.** After the support blocks and their 12-SNP neighbours are removed, query sets remain large (e.g. RIF L2 ≈1,800 R). The query term is therefore not the binding constraint.
- **Power.** With 50 draws, SE(θ̂_B) ≈ SD_draw / √50 plus a query term.
  - Illustration only: if SD_draw = 0.01, SE ≈ 0.0015, which can resolve δ = 0.005.
  - The actual SD_draw comes from the pilot.
- **INH counts** (pre-de-duplication): L1 175 R / 430 S; L2 2,473 / 1,869; L3 411 / 464; L4 2,664 / 3,361. After crude de-duplication the resistant counts are 163 / 2,289 / 405 / 2,634.

## 14. Timeline (student team; laptop + Colab)

Week 0 starts on the day the open decisions are resolved.

| Week | Work | Gate |
|---|---|---|
| 0 | Resolve the open decisions (Section 18); appoint the custodian; register **Freeze 1** | Freeze 1 hash registered |
| 1–2 | Custodian: download and verify MD5s; label rules; de-duplication; within-lineage SNP distances (Colab); blocks; feasibility count table; sealing. Developers: Stage 1 code (Section 16) on source folds | **Go/no-go 1:** ≥2 confirmatory lineages for RIF and/or INH |
| 3 | Features, knowledge pack (WHO 3rd-ed. xlsx, annotations, 5UHC distances), B0/B1/B2/E1–E5/C1/R1 on source folds; unit tests | Pack hash frozen |
| 4–5 | Pilot (Section 12): headroom, Study B variance, power simulation; LLM prompt development on pseudo-targets only | **Go/no-go 2:** headroom veto applied; δ value computed |
| 6 | LLM dry runs (validator, cost); Tier 2 arms where feasible; distilled-rule replica R2 written | Cost within budget |
| 7 | **Freeze 2**: prompts, snapshot, budgets, all configs, evaluation script | Freeze 2 hash registered |
| 8 | Custodian runs Study A outer evaluation once per fold | Study A tables locked |
| 9–10 | Study B: custodian releases support sets; runs; query evaluation | Study B tables locked |
| 11 | Secondary analyses (S1–S9); robustness | — |
| 12 | Report, including any null result; release code, logs and manifests | Guide sign-off |

- **Compute.**
  - LR fits take seconds to minutes on a laptop.
  - The within-lineage pairwise SNP distances (largest lineage ~10⁴ isolates → ~5×10⁷ pairs) need bit-packed blockwise computation on Colab. Feasibility is UNVERIFIED until the Stage 1 benchmark.
  - VCF_FILES.tar.gz is 1.6 GB compressed and about 13 GB uncompressed [O, release notes].
- **LLM cost.**
  - Study A: about 2 drugs × 3 folds × (L, X1, X4 + Tier 2) × 5 realizations, roughly 90–240 sessions plus pilot runs.
  - Study B: 50 draws × 2 n × folds × drugs, with **1 realization per draw** (draw variability dominates), plus 3 realizations on 10 pre-specified draws to estimate run-to-run noise.
  - The token budget is an OPEN DECISION.

## 15. Risks and mitigations

| Risk | Consequence | Mitigation |
|---|---|---|
| Little headroom (RIF ceiling; protected signal) | Null or "insufficient headroom" | INH co-confirmatory under Holm; pilot veto; secondary paths S3–S5; null reported as a finding |
| E3 is as good as the LLM | "No demonstrated LLM value" | This is a valid answer, not a failure of the study |
| WHO/CRyPTIC circularity | Inflated absolute performance | Parity in the primary contrast; X4/X5 arms; "knowledge-assisted" naming |
| LLM pretraining contamination | Hidden test knowledge | Disclose the cut-off; X2/X3/X6 controls; S4 validity gate; no claim of absence |
| Site–lineage confounding | Effect driven by one site | S9; site-held-out split; success condition 5 |
| Clonal duplicates across partitions | Optimism | Accession, subject and SNP blocking; blocks never cross partitions |
| L3 is borderline or L1 is small | Fewer confirmatory lineages | Pre-registered eligibility; descriptive reporting |
| API nondeterminism or deprecation | Irreproducible results | 5 realizations + median; open-weights replicate; pre-registered fallback |
| Cost overrun | Arms dropped | Pre-registered drop order before outer runs |
| Validator bug lets a protected edit through | Biological harm | Unit tests; dry runs; rejection counts reported |
| Leave-one-lineage-out structural leakage via the pilot | Optimistic tuning | Veto-only global use; fold-local tuning (Section 12.5) |
| Student time | Incomplete arms | Tiering; Tier 1 is enough for the confirmatory analysis |
| Prevalence shift (RIF 20–45% across lineages) | Brier differences unrelated to editing | Shared P; Brier decomposition; C1 arm |
| Planted benchmark used to tune the real pipeline | Leakage of design choices | Planted data used only for S5 |

## 16. Implementation requirements (for the Stage 1 coding agent)

1. **Repository layout.**
   - `config/` (YAML; hashed); `data_build/` (custodian scripts); `features/`; `models/`; `editors/` (`deterministic.py`, `random_edit.py`, `llm_backend/` with `stub.py`); `postprocess/` (intercept refit, threshold); `eval/` (bootstrap, metrics; the outer runner is custodian-only); `pilot/`; `tests/`; `logs/`.
2. **Never read outer test data.**
   - Every development entry point takes `fold_k` and asserts that no file from `sealed_*` is on its path.
   - An audit test scans directories for sealed lineage IDs or accessions.
   - The outer runner refuses to run without a custodian flag and the registered commit hash.
3. **Banned inputs.** Never load `PREDICTIONS`, `EFFECTS` or `WGS_PREDICTION_STRING` into features, labels or prompts. A test enforces this.
4. **Determinism.** Fixed seeds; pinned environment (`requirements.lock` or `environment.yml`); SHA-256 manifests for data, config, pack and prompts written into every output.
5. **Label builder.** Implements Section 4.2 exactly, including the censoring logic, and emits exclusion counts.
6. **De-duplication and blocks.** Section 4.3. Blocks are carried as a column. Splitters assert that blocks never cross partitions.
7. **Features.** Section 5.3, including the rule-derived aggregate features and the protected-set flag. Vocabulary and filters are fitted per fold on source data only.
8. **Edit API.** `apply_edit(beta, edits) -> beta'`.
   - The validator enforces the grid, the protected set, no sign flips, block-level multipliers and the budget (B, κ).
   - It returns a list of rejected items.
   - **Unit tests:**
     - an LR coefficient edit equals the corresponding logit offset;
     - a protected edit is rejected;
     - budget clipping is deterministic.
9. **Post-processing P.**
   - `refit_intercept(X_src, y_src, beta')` solves the offset MLE. Test: mean p equals source prevalence to within 1e-8.
   - Platt and the mean-logit correction are implemented as sensitivity options.
   - Threshold selection at a source-specificity target on inner out-of-fold predictions.
   - **P is applied by a single shared function to every arm.**
10. **LLM backend interface.**
    - `propose_edits(pack_rows, budget, schema, model_cfg) -> JSON`.
    - `stub.py` returns deterministic no-ops or rule-mimicking edits for testing.
    - Real backends are added only after the open decisions are settled.
    - Log prompts, outputs, tokens, cost and timestamps.
11. **Deterministic editor E3.** A pre-specified family plus grid search on inner pseudo-targets. E1/E2 are special cases.
12. **Pilot (development-only).** Section 12 statistics, run on `source_k/` only. Writes `pilot_summary.json` with the veto flags and fold-local selections.
13. **Metrics and bootstrap.** Section 9 / Section 10.1, paired block bootstrap. Tests: synthetic data with a known Δ.
14. **Outputs.** Machine-readable tables matching Sections 9–11. No ad hoc plots of outer data before the locked tables are produced.

## 17. Change log vs review v1 (Sections C/D of `LineageGuard_Senior_Review.md`)

| Item | v1 | v2 | Reason |
|---|---|---|---|
| Post-edit calibration | Intercept edits banned; calibration-only arm on the unedited model | **Shared source-only intercept refit P applied to every arm**; Platt and mean-logit as sensitivity analyses; per-arm inner-fold thresholds | Attenuation shifts logits downward and penalises Brier unfairly; parity (Gemini assessment §3.3) |
| Knowledge pack | WHO grades + source stats + bundle | + frozen label-free annotations (consequence, BLOSUM62, RRDR/5UHC distance, gene class) **to all arms** | Fair test of the information, with no confound |
| Deterministic comparator | Naive + grade-aware | + **E3 grade+annotation-aware (primary D\*)** | Parity with the annotations |
| INH | Gatekept secondary | **Confirmatory, Holm with RIF**; RIF named primary | More ranking headroom (BIG-TB); multiplicity-controlled |
| Headroom | Not quantified | **Source-only pilot with oracle headroom; veto rule** | Avoids an untestable endpoint without forking paths |
| Pilot | Not specified | **Nested leave-one-lineage-out on source folds; veto-only global use; fold-local tuning** | Sealing |
| Study B | k per class; generic comparators | **Random block support n = 20/50; 50 draws; B\* = E3 + update; hierarchical bootstrap** | Preserves prevalence; realistic variance |
| MEI and equivalence | 0.01 placeholder | δ rule (max(0.005, 5% of source Brier)); TOST; five outcome classes | Explicit superiority/equivalence framing |
| LLM nondeterminism | ≥5 realizations | 5 realizations, **median aggregation pre-specified**, κ reported, open-weights replicate, deprecation fallback | Reproducibility |
| Lineage blinding | Not addressed | Anonymised strata + X6 arm | Prior lineage knowledge |
| *ahpC* rule | Listed | Rule-derived **isolate-level co-presence feature, protected** | The WHO rule is isolate-dependent (WHO 3rd ed. §2) |
| Secondary paths | Ablations | **S3 edit audit, S4 temporal regrading audit, S5 planted recovery, S8 cost** | Legitimate, pre-registered value beyond Brier |
| Related work | — | + Kulkarni et al. *Nat Commun* 2025 | New adjacent comparator |
| Factual corrections | — | RRDR ≈92% Group 1/2 sensitivity (not >95%); CRyPTIC denominators | Primary-source checks |

## 18. Open decisions requiring the team or guide (resolve before Freeze 1)

1. **LLM.** Provider, exact snapshot ID, stated training cut-off, and data-use terms (no training on our prompts).
2. **Budget.** Total LLM budget (INR/US$) and token cap. Open-weights replicate: yes or no, and which model.
3. **Custodian identity** (must not be a developer).
4. **Registry:** OSF or Git tag + Zenodo.
5. **Margins:** m_Se and m_Sp (defaults 2 pp and 1 pp) and the δ rule; these need guide sign-off with a written justification.
6. **Leakage mitigation:** A (default; veto-only) or B (sacrificial L3).
7. **Mask list and blocking.** Which mask list to use for SNP distances; whether the L1-held-out fold is run.
8. **Tier 2/3 scope** given the 12-week timeline.

## 19. References (accessed or verified 10 Nov 2026, IST unless stated)

- WHO. *Catalogue of mutations in* M. tuberculosis *complex and their association with drug resistance*, 3rd ed., 30 Oct 2026, ISBN 978-92-4-012465-3. https://www.who.int/publications/i/item/9789240124653 — page and PDF read (Tables 4–5; additional grading rules; *ahpC* rule; data cut-off 5 Jul 2025).
- WHO. Same title, 2nd ed., 15 Nov 2023. https://www.who.int/publications/i/item/9789240082410 — verified in v1; RRDR statements seen via a search extract today.
- CRyPTIC Consortium; Fowler P (curator). *The CRyPTIC Consortium Dataset* v3.4.1. Zenodo, 12 Sep 2026. doi:10.5281/zenodo.22128395 — API record and release notes read.
- CRyPTIC Consortium. Epidemiological cut-off values for a 96-well broth microdilution plate… *Eur Respir J* 2022;60:2200239. doi:10.1183/13993003.00239-2022 — verified in the v1 role report (not re-opened today).
- CRyPTIC Consortium. A data compendium… 12,289 isolates… *PLoS Biol* 2022;20:e3001721 — v1.
- Tasmin M, Mohanty S, Kulkarni S, Farhat MR, Green AG. BIG-TB. bioRxiv, 2 Feb 2026. doi:10.64898/2026.01.30.702134; repository https://github.com/SAGE-Lab-UMass/Big-TB-benchmark — API and CSVs read; not reproduced.
- Fenner L et al. Effect of mutation and genetic background on drug resistance in *M. tuberculosis*. *AAC* 2012;56(6):3047–53. doi:10.1128/AAC.06460-11; PMID 22470121 — abstract read.
- Comas I et al. *Nat Genet* 2012;44:106–110. doi:10.1038/ng.1038 — v1 role report.
- Kulkarni S, Laurent S, Miotto P, Walker TM, Chindelevitch L, Nathanson CM et al. Multivariable regression models improve accuracy and sensitive grading of antibiotic resistance mutations in *M. tuberculosis*. *Nat Commun* 2025;16:2149. doi:10.1038/s41467-025-57174-1 — Crossref metadata only (Partial).
- Lin W et al. Structural basis of *M. tuberculosis* transcription and transcription inhibition. PDB 5UHC (released 12 Apr 2017) — RCSB entry metadata read. Journal details (Mol Cell 2017) UNVERIFIED today.
- Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. *PNAS* 1992;89:10915–9 — standard reference, not re-opened today.
- Takehi R, Teoh J, Zhang A, Khattab O. Sparks of Weight-Space Programming (research blog), 2 Nov 2026. https://rikiyat.github.io/blog/weight-space-programming/ — read.
- Li M et al. WeightLoop. arXiv:2611.07319, 5 Nov 2026 — read.
- Zhang E et al. LLM-Lasso. arXiv:2502.10648 (v1 15 Feb 2025; v3 12 Aug 2025) — read.
- Jeong D, Lipton ZC, Ravikumar P. LLM-Select. TMLR 2025; arXiv:2407.02694 — v1.
- Zhong, Zhou, Mottin. LLMCorr. Findings of ACL 2024 — v1.
- Yu, Wheeler, Barquist. *PLoS Biol* 2025;23(12):e3003539 — v1. Billows et al. *Bioinformatics* 2023;39(7):btad428 — v1.
- Obuchowski NA. *Biometrics* 1997;53:567–578; Riley RD et al. *Stat Med* 2021;40:4230–51; Kirichenko et al. (DFR) ICLR 2023; Sagawa et al. (Group DRO) ICLR 2020 — v1.
- TRIPOD+AI (*BMJ* 2024), TRIPOD-LLM (*Nat Med* 2025), PROBAST+AI (*BMJ* 2025) — reporting tools (v1).

*This protocol makes no claim of clinical validity, causality, breakthrough or publishability. A pre-registered null result is a valid outcome.*
