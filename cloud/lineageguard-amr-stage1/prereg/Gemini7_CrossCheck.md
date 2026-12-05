# Cross-check of Gemini (Argon) critique 7

**Inputs:** `gemini_ask/gemini_response7.md` (Gemini chat 9dd1e1953c3373c7), our `gemini_ask/prompt7.txt`, the Study G outputs (repo commit 422b16d8, `outputs/studyG/`, decoded copies in `postg_sources/studyG_outputs/`), and `StudyG_Plan_v2.md`.

**New checks this session:**
- `postg_sources/diag3.py` and `diag3_out.txt`;
- `postg_sources/ext/ext_runs_summary.txt` and the ENA run reports `ext/ena_PRJNA*.tsv`;
- Crossref and arXiv lookups in `postg_sources/crossref_g7.tsv`;
- the WHO catalogue v2 GitHub repo listing (GTB-tbsequencing/mutation-catalogue-2023);
- NCBI BioProject descriptions.

**Labels:** **A** = accepted, **P** = partly accepted, **R** = rejected, **U** = could not verify.

**Ground rules:** no model was fitted. CRyPTIC ETH labels were used only for counts. Nothing was downloaded beyond public metadata. Nobody was contacted.

---

## 1. Q8 arithmetic claims against prompt7

| # | Argon's claim | Verdict | Evidence |
|---|---|---|---|
| 8.1 | The masked L2 S carrier rate should be 201 / 2,753 = 0.073, not 201 / 3,110 = 0.065. Dividing by 3,110 "treats markers as neutral". | **P** | The 3,110 denominator is right for the design Argon itself recommends: a feature-level mask with every isolate kept in the denominator. The "neutral" charge is rejected. But **our numerator was wrong**: 24 L2 S marker carriers also carry another ethA U-missense allele, so the feature-masked carrier count is 225 and the rate is 225 / 3,110 = **0.072**. The R count is 62, not 57. Argon's 0.073 lands close by coincidence, through a different design. **Our error; fixed.** |
| 8.2 | The realised spend should use the rule-negative S denominator: 366 / 3,110 = 0.1177, which is 7.85×, not 0.105 and 7×. | **A** | s is defined on source rule-negative S (plan §6.3 line 310). With Study G's own Stage-1 denominator (`T1_cohort.csv`, L2 rule-negative S = 3,124), the spend is 366 / 3,124 = **0.117, 7.8×**. **Our error; fixed.** |
| 8.3 | The homoplasy-proxy bins sum to 1,005 S / 141 R against 998 / 140 carriers, so isolates were double-counted. | **A** | `diag3_out.txt`: 7 S and 1 R isolates have alleles in two bins. Placed once each, the bins are 647/74, 229/58, 69/6 and 53/2, summing to 998 / 140. **Our error; fixed.** |
| 8.3b | The "1 sublineage" bin holds all four markers (450 S / 32 R). | **R** | N345K and P334A each occur in **2** sublineages (`diag3_out.txt`). Only S266R and A381P (322 S / 19 R at allele level) sit in bin 1. The underlying point stands: the proxy mostly measures identity by descent, not homoplasy. |
| 8.4 | BV-BRC: 35 + 93 + 12 + 697 = 837, not 843. | **A (sum) / R (cause)** | The true independent split is **36 R / 98 S / 12 I + 697 MIC-only = 843**. Our per-PMID table dropped 6 rows with no PMID (1 R, 5 S). Argon guessed "binary records lacking SRA"; all 6 have SRA. **Our error; fixed.** |
| 8.5 | NCBI: 553 + 435 + 16 = 1,004, so 14 BioSamples are unaccounted for. | **R (not an error), clarified** | 1,004 BioSamples have an ETH antibiogram row. The other 14 match the search but have no ETH row (2 carry free-text attributes only). We had written "1,004 with antibiogram tables", which is right but now stated explicitly. |
| 8.6 | The 1,116 set did not subtract the 1 CRyPTIC overlap. | **R** | The one CRyPTIC overlap is an **intermediate** record, so it was never in the R/S counts. The total was still wrong for reason 8.4. Corrected set: **1,122 (589 R / 533 S)**. With an Illumina WGS run on ENA: **1,046 (563 R / 483 S)**. |
| 8.7 | O1/O2 contradiction: the external set is about 53% R, so π_max = 0.10 is violated. | **A** | Real counts give 563 / 1,046 = 53.8% R in the WGS subset. If Stage-1 sensitivity were 0.80 (assumption), rule-negative R ≈ 113 against 449 S, so π_rn ≈ 0.20. π_max = 0.10 would be false. |

Corrections were applied in `PostG_GapResearch.md` (new §0 Errata).

## 2. Q1: what drove the 366 L2 false rescues

| Claim | Verdict | Evidence and reasoning |
|---|---|---|
| "Tie fraction 0.573" is the tie-inclusion probability, and τ sat on a tied score tier. | **A** | Plan line 310: "call R a seeded random fraction such that the expected source spend equals s". 0.573 is that probability, not a score (the L2 τ is −1.466, `T3_folds.csv`). The prompt to me called it "score 0.573"; that is wrong. |
| So fewer than 357 marker S were rescued, and non-marker variants plus LoF / inhA-fabG1 terms supplied the rest. | **P** | Under the tier hypothesis, about 0.573 × 333 ≈ **191** of the L2 S whose only allele is a marker would be rescued in expectation, plus some of the 24 double carriers. Clade markers would then still be the **largest single source** (roughly half of 366), not a minor one. **inhA/fabG1 terms are not in B2** (B2 = B1 + rare non-synonymous ethA count, plan line 277; inhA/fabG1-U enters only at B6). That part of the claim is wrong. Whether every single-allele carrier is on the tied tier depends on Study F's rarity definition, which we did not re-read. **Status: plausible inference, unproven. Needs the per-isolate dump.** |
| At least 92 − 77 = 15 rescued L2 R came from non-missense terms; "realistically 30–45". | **P** | The ≥ 15 bound holds approximately (Study G's L2 rule-negative R is 149, ours 146). The "30–45" figure is speculation and is not used. |
| Per-isolate audit table (isolate, site, lineage, sublineage, y, each feature, clade-marker id, outer score, τ, ABOVE/TIED/BELOW, tie probability, RNG draw, rescued call) cross-tabbed over five feature strata. | **A** | Adopted as brief item (a2). No refitting is involved. |

## 3. Q2: the label-free cap (O2)

| Claim | Verdict | Evidence |
|---|---|---|
| The bound is algebraically valid given π_rn ≤ π_max. | **A** | Same derivation as ours. |
| The bound is elementary and not a publishable method. | **A** | Agreed. We never claimed new theory. |
| Blanchard, Lee & Scott 2010 exists; our bound is its degenerate worst case. | **A (exists) / P (relation)** | Verified on the JMLR site: "Semi-Supervised Novelty Detection", JMLR 11, pp. 2973–3009 (no DOI). We did not read the full text, so the "degenerate corner" relation is Argon's interpretation, **U**. |
| SACSIM 2026 needs overlapping support, which the L2 clade alleles violate. | **P** | Verified on Crossref (Qiu, Zhao & Zheng 2026, *Biometrics*, doi:10.1093/biomtc/ujag138). The abstract (Europe PMC) says it uses "a small unlabeled sample from the target population, along with minimal auxiliary information" in a semi-parametric single-index model. The overlap requirement is not stated in the abstract, so that part is **U**. **O2 is not novel as theory. Its application here was not found in the literature, and that is all we claim.** |
| A label-free π_max from the target rule-positive fraction: π_max = min(0.5, (1 − Sens_min) p_rule+ / (Sens_min (1 − p_rule+))). | **A (algebra) / P (inputs)** | The algebra holds if Stage-1 sensitivity ≥ Sens_min. It uses only p_rule+ = sens·π + (1 − spec)(1 − π) ≥ sens·π. Sens_min is an assumption. WHO's published ETO sensitivity of 74.8% (73.6–76.0) is the Study G anchor (`StudyG_Plan_v2.md` line 144, from WHO v2 Table 3), so a Sens_min of 0.70 is a defensible prior, not a measurement. Adopted for the secondary O2 analysis only. |
| O2 power on the external set is 0–3%. | **A (conclusion)** | Recomputed on the real WGS counts with an assumed Stage-1 sensitivity of 0.80 and specificity of 0.93 (N_rn ≈ 562): K = ⌊0.015 × 0.80 × 562⌋ = 6 flags, so Δsens is at most 6 / 563 = 0.0107. The sensitivity leg needs ≥ 15 rescued R (`studyH_sources/power_H_out.txt`, design effect 1.25 assumed). **Power is effectively 0. O2 becomes a secondary analysis only.** Argon's 3% figure for s = 0.03 rests on a derived precision (59%) that we do not reuse. |

## 4. Q3: clade-marker cutoffs are circular

| Claim | Verdict | Evidence |
|---|---|---|
| "≥ 50% of a sublineage with ≥ 20 isolates" was chosen after seeing four alleles, so it is post-hoc on CRyPTIC. | **A** | True. We saw the labels behind the sublineage counts (`PostG_GapResearch.md` §2.2). Any cutoff we now pick is informed by that, including tree- or kNN-based ones. Only the external test is clean. |
| Coll sublineage boundaries are arbitrary cuts, so a founder allele can escape a sublineage-share filter. | **A** | Correct in principle. A tree-based or neighbourhood criterion avoids it. |
| Routing to "indeterminate" in the binary algebra equals "not rescued"; excluding isolates biases the denominators. | **A** | Agreed. Study H keeps every isolate in the denominators. |
| Masked alleles get weight 0 in Stage 2. | **P, modified** | A fixed weight of 0 is close to treating those alleles as neutral by fiat, which our rules forbid. Study H instead **splits** each allele into a clade-restricted term and a non-clade term, both with coefficients **learned on all of CRyPTIC**. The model estimates how much a clade-restricted allele counts; nothing is set to zero. Coverage of "clade-restricted-only" isolates is reported separately. |
| Label-free alternatives: parsimony origin count m(v) on a core-SNP tree; a kNN-neighbourhood frequency in PC space. | **A** | Both are label-free. Study H's primary uses parsimony (m(v) = 1 with carrier count ≥ 10); kNN is a sensitivity analysis. Manson et al. 2017, *Nat Genet*, doi:10.1038/ng.3767: title verified on Crossref by search, author field empty in the record [C, title-level]. Farhat 2013 [C] and Coll 2014 [C] were verified earlier. |
| Why our 3.7 proxy failed. | **P** | The conceptual point is right. Its numbers are wrong (8.3b). |

## 5. Q4: FC4 specification

| Element | Verdict | Note |
|---|---|---|
| pyseer LMM on the kinship matrix from the 10,337 SNPs at 0.5–99.5%, AMR loci excluded from the kinship | **A** | The SNP matrix exists (`postg_sources/pcs_postG_out.txt`). pyseer [C]. Excluding AMR loci from kinship is sensible. |
| Firth logit with PC1–20 plus collapsed site indicators | **A** | Firth 1993, *Biometrika*, doi:10.1093/biomet/80.1.27 [C]. It directly addresses Study G's non-convergence. Price 2006 [C]. |
| Cohort: all 9,281 rule-negatives (L1–L4), unmasked and masked | **A** | 487 + 3,256 + 755 + 4,783 = 9,281 matches our counts. |
| Burden codings: binary non-clade carrier, and continuous B3 | **A, with both maskings** | The "non-clade" coding uses a post-hoc mask, so the unmasked coding is run too and both are reported. |
| Pass: β > 0 with one-sided p < 0.025 in both models, and lineage-stratified slopes positive | **A** | Adopted. |
| FC4 is a mandatory gate before external evaluation | **A** | If the signal is lineage confounding, external testing is pointless. |
| Its explanation of the non-convergence (separation; sites and plates nested in sublineage) | **P** | Plausible, but unverified without the fit log. |

## 6. Q5: external threats and power

| Claim | Verdict | Evidence |
|---|---|---|
| FIND XDR and Seq&Treat may share patients or isolates; Eldholm 2015 is one clonal outbreak. | **P / A** | Sharing is plausible but unverified; SNP deduplication handles it. Eldholm 2015 is described by Argon as a single clonal outbreak (title not re-checked this session, **U**); in BV-BRC it is MIC-only, so it is excluded from the primary. |
| Drop external isolates within ≤ 5 SNPs of CRyPTIC; collapse ≤ 2-SNP pairs; cluster at ≤ 12 SNPs for the bootstrap. | **P, modified** | Walker 2013, *Lancet Infect Dis*, doi:10.1016/S1473-3099(12)70277-3 [C] is the usual source of the 5/12 thresholds. Study H drops ≤ 2 SNPs from any CRyPTIC isolate as a probable same isolate. A sensitivity analysis excludes everything ≤ 12 SNPs from CRyPTIC. The 12-SNP clusters are used for the bootstrap. |
| WHO v2 overlap: cross-match accessions with WHO's published sample list. | **P** | The WHO v2 repo publishes ETH phenotype inputs keyed by an **internal integer sample_id** (`postg_sources/ext/who_eth_pheno.txt` header: `sample_id,phenotypic_category,phenotype,box`). We found no public map to ENA or BioSample, so **overlap cannot be checked by accession**, **U**. Indirect evidence: the WHO v2 data extraction is timestamped 2023-04-25 (repo path), while PRJNA1087582 was registered 2024-03-14 and PRJNA1160005 on 2024-09-12. FIND co-authored the catalogue, though, so earlier private sharing cannot be ruled out. Results are reported per cohort. |
| MDR enrichment raises π_rn and inhA co-selection. | **A** | Real WGS subset: 53.8% R. Genotype-only checks (genotypic MDR rate, p_rule+) are pre-registered before unblinding. |
| FIND XDR / Seq&Treat used MGIT at 5.0 mg/L or LJ at 40 mg/L. | **U** | The BioSample test standard is "missing" for 982 rows. The method and concentration must come from the trial publications before unblinding. Stratify by cohort and method. |
| Scenario 2 power 83.4% | **P** | Our recompute (two-sided 95%, design effect 1.25) gives 0.91 at p_R = 0.25, p_S = 0.010, but only 0.64 at p_S = 0.015 and 0.15 at p_R = 0.10 (`power_H_out.txt`). Argon used a one-sided α of 0.05 and an optimistic p_R. |
| Margin justification from the "WHO TPP ≥ 90–95% specificity for second-line drugs" | **R** | The WHO 2024 TPP (`role4-who-tpp2024.md`, line 1244, diagnostic specificity versus phenotypic DST) asks for **≥ 98%** DST specificity. Our −0.03 margin stays anchored on Kulkarni 2025's ETH trade-off (−3.7 pp), as in Study G. |
| **Missed by Argon:** Seq&Treat run types | **new finding** | PRJNA1160005 has 726 WGS, 2,203 AMPLICON and 76 OTHER runs (822 nanopore). Only Illumina WGS runs are used. All 378 labelled Seq&Treat samples have one. The 75 labelled PRJNA650381 samples have nanopore-only WGS and are excluded from the primary (pipeline mismatch). |

## 7. Q6: the missed techniques, each checked

| Technique | Verification | Verdict for Study H |
|---|---|---|
| Group DRO (Sagawa, Koh, Hashimoto & Liang) | arXiv 1911.08731 [arXiv-verified]; the ICLR 2020 venue was not checked | **A in spirit**: τ = the maximum over lineages of each lineage's quantile (worst-group calibration). We do not train with group DRO. |
| REx (Krueger et al.) | arXiv 2003.00688 [arXiv-verified]; ICML 2021 not checked | Background only. |
| Conformal risk control (Angelopoulos et al.) | arXiv 2208.02814 [arXiv-verified] | Background only. |
| Hierarchical conformal (Lee, Barber & Willett) | arXiv 2306.06342 [arXiv-verified] | **P**: clades as sampling units motivates the cluster bootstrap. We do not implement it. |
| Weighted conformal under shift (Tibshirani et al. 2019) | arXiv 1904.06019 [arXiv-verified] | Already discussed. |
| "Out-of-support abstention": mask variants whose target frequency exceeds source by > 10× | Concept, no citation | **P**: the same idea as our clade-restricted split. The 10× cutoff is arbitrary and not adopted. |
| GEMME (Laine, Karami & Carbone 2019) | doi:10.1093/molbev/msz179 [C] | **P**: label-free. Allowed only as a pre-specified sensitivity feature, not in the primary, because of the multiplicity of features already tried. Its claim to be "top-ranked on prokaryotic DMS" is **U**. |
| ESM-1v masked marginals | bioRxiv doi:10.1101/2021.07.09.450648 [C]; NeurIPS venue **U** | Already tested in effect (ESM-2 LLR, B4 lost in Study F). Not added. |
| Lipton 2018 BBSE; Garg 2022 ATC (ours, previously unverified) | arXiv 1802.03916 and 2201.04234 [arXiv-verified] | Background. |

## 8. Q7: the PGFR design

| Element | Verdict |
|---|---|
| A two-part paper: (1) transparent report of the pre-registered LOLO failure; (2) a locked rule frozen on all of CRyPTIC, tested once externally | **A** |
| Clade mask with weight 0 | **P, modified** to the split clade-restricted / non-clade terms (§4) |
| Continuous B6 score; no B2 | **A** (it avoids the 57% tie block). B6 is fixed by argument, not selected on CRyPTIC labels. |
| τ = the maximum over L1–L4 of each lineage's (1 − s) quantile of rule-negative S scores, with s = 0.012 | **P**: we use s = 0.010. The external specificity leg tolerates at most 7 false rescues among 483 S (`power_H_out.txt`), so the FPR must stay near 1%. The value is fixed before any external label. |
| E1 pAUC [0.90, 1] versus null and versus unmasked B2, then E2 binary IUT | **P**: re-ordered. H1 is the within-rule-negative AUROC (better powered; see `power_H1_out.txt`). H2 is masked versus unmasked. H3 is the binary IUT. |
| The order of operations: housekeeping → FC4 gate → freeze and tag → genotype → dedup → lock predictions → unblind once | **A** |
| The claims for pass and fail outcomes | **P**: the wording is kept non-causal. "Genuine, lineage-independent determinant" is softened to "lineage-adjusted association". |

## 9. Summary

**Accepted:**
- the denominator fix (8.2);
- the double-count fix (8.3);
- the BV-BRC sum (8.4);
- the π_max conflict (8.7);
- the tie-probability reading;
- the per-isolate table;
- the bound's validity and lack of novelty as theory;
- O2 power ≈ 0 externally;
- the circularity of the cutoffs;
- the arbitrary Coll boundaries;
- keeping isolates in the denominators;
- the FC4 spec and gate;
- the two-part paper;
- continuous scoring without B2;
- the order of operations.

**Partly accepted:**
- the masked carrier rate (our numerator was wrong; the "neutral" charge is wrong);
- non-marker drivers of the 366 (the markers are still likely the largest source; inhA/fabG1 is not in B2);
- the SACSIM and Blanchard relations;
- the π_max-from-p_rule+ formula (Sens_min assumed);
- weight-0 masking (changed to split terms);
- dedup thresholds;
- WHO overlap (not checkable by accession);
- Scenario 2 power (optimistic);
- s = 0.012 (we use 0.010);
- the E1/E2 order;
- GEMME (sensitivity only).

**Rejected:**
- all four markers in bin 1;
- "14 NCBI unaccounted" as an error;
- the CRyPTIC-overlap subtraction;
- the 30–45 LoF figure;
- the WHO TPP 90–95% specificity justification.

**Unverified:**
- the MGIT/LJ media and concentrations for the FIND trials;
- the full-text theorems of SACSIM and Blanchard;
- the conference venues of the arXiv papers;
- GEMME's benchmark rank.
