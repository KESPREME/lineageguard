# LineageGuard-AMR: post-Study-G gap analysis and research

**Written:** 14 Nov 2026 (IST). **Corrected:** 14 Nov 2026 (IST) after the Gemini 7 cross-check; see §0 Errata. **Author of this note:** Grok (research assistant to Nipun Gupta and Moksh Maheshwari). No AI is a paper author.

**Status of every CRyPTIC ETH number below:** post-hoc. ETH labels were viewed in Studies A–G. Nothing on CRyPTIC ETH can be confirmatory any more. Counts in §2 use labels only as descriptive counts; no outcome model was fitted or tested to choose a design. Sealed INH/RIF labels were not touched. Nobody was contacted. No external account was created and no reads were downloaded.

**Sources and scripts** (all under `postg_sources/`):
- Study G outputs, read from the repo `nipun-gupta/tmp-7983f18cbb93bd4d` at commit `422b16d8` through the Origin file tool. Decoded copies of five tables are in `studyG_outputs/`.
- `diag_postG.py` → `diag_postG_out.txt`, `B_sublineage.csv`, `C_variants.csv`; `diag2.py` → `diag2_out.txt` (descriptive counts).
- `pcs_postG.py` → `pcs_postG_out.txt`, `genotype_pcs20.csv` (label-free genotype PCs).
- `crossref_postg.tsv`, `crossref_postg_queries.tsv`, `epmc_eth.txt` (literature checks).
- `ext/` (external data scouting; summary in `ext/ext_summary.txt`).

Citation tags: **[C]** = DOI resolved on Crossref this session, with matching first author, year and title. **[U]** = not verified. No full text was opened this session unless stated.

---

## 0. Errata (added after the Gemini 7 cross-check, 14 Nov 2026 IST)

These were our errors. All are corrected in place below. Evidence: `postg_sources/diag3.py` and `diag3_out.txt`, `postg_sources/ext/ext_runs_summary.txt`.

1. **Homoplasy-proxy bins double-counted 7 S and 1 R** (isolates whose alleles fall in different bins). The true unique counts are 998 S / 140 R.
2. **BV-BRC independent binary counts were 36 R / 98 S, not 35 R / 93 S.** Our per-PMID table dropped 6 rows that have no PMID (1 R, 5 S).
3. **The external set is 1,122 binary isolates (589 R / 533 S), not 1,116 (588 R).** With an Illumina WGS run it is 1,046 (563 R / 483 S).
4. **The realised L2 spend was 0.117 on the rule-negative-S denominator (7.8×), not 0.105 (7×).** We had divided by all L2 S.
5. **The masked L2 S carrier rate is 0.072, not 0.065.** 24 marker carriers also carry a second allele.
6. **We did not say that our rule-negative counts use CRyPTIC PREDICTIONS calls,** not Study G's per-fold Stage 1.

The "1,004 of 1,018" NCBI figure was not an error: 1,004 BioSamples have an ETH antibiogram row. The single CRyPTIC overlap is an intermediate, so it was never in the R/S counts.

---

## 1. Study G in one paragraph

G1 failed on its specificity leg. Pooled Δsens +0.0703 [0.0378, 0.1304] cleared the +0.01 margin. Pooled Δspec −0.0447 [−0.0850, −0.0308] missed the −0.03 margin. Both pooled figures equal simple counts: 102 rescued R of 1,451 R, and 413 rescued S of 9,241 S. G2a and G2b were not tested (fixed sequence). FC1–FC3 passed. FC4 failed because no genome-wide adjustment ran.

Per fold (`T3_folds.csv`, `T8_forest.csv`):

| Target | Rung | Source spend | Rescued R / R | Rescued S / S | Δsens | Δspec |
|---|---|---|---|---|---|---|
| L2 | B2 | 0.015 | 92 / 622 | 366 / 3,481 | +0.148 | −0.105 |
| L3 | B3 | 0.015 | 5 / 52 | 10 / 783 | +0.096 | −0.013 |
| L4 | B3 | 0.015 | 5 / 777 | 37 / 4,977 | +0.006 | −0.007 |

**The failure is one fold.** L3 and L4 stayed inside the −0.03 specificity margin. L2 alone gave 366 of the 413 false rescues (89%) and 92 of the 102 true rescues (90%).

---

## 2. Gap analysis: why specificity did not transfer

### 2.1 The L2 target has three times the uncatalogued ethA missense carriage in susceptibles

Rule-negative isolates, catalogue-F excluded (`diag_postG_out.txt` §A). These counts use CRyPTIC's own PREDICTIONS calls as the rule, not Study G's per-fold de-leaked Stage 1, so they differ slightly from Study G's `T1_cohort.csv` (e.g. L2 rule-negative S 3,110 here vs 3,124 there; R 146 vs 149):

| Lineage | Rule-neg S | S carriers (rate) | Rule-neg R | R carriers (rate) | Unlabelled carrier rate |
|---|---|---|---|---|---|
| L1 | 457 | 104 (0.228) | 30 | 16 (0.533) | 0.246 |
| L2 | 3,110 | 558 (0.179) | 146 | 77 (0.527) | 0.195 |
| L3 | 733 | 35 (0.048) | 22 | 6 (0.273) | 0.054 |
| L4 | 4,681 | 301 (0.064) | 102 | 41 (0.402) | 0.072 |

When L2 is the target, the source (L3+L4) S carrier rate is 0.062, against 0.179 in L2: a 2.9-fold jump. The jump is visible **without labels**: the unlabelled carrier rate among L2 rule-negatives is 0.195, against 0.054 and 0.072 in the sources. A label-free shift alarm would have flagged this fold before any label was read.

### 2.2 Most of the L2 excess is four clade-marker alleles

An allele is called **clade-marker-like** here if it is carried by ≥ 50% of the isolates of some sublineage with ≥ 20 cohort isolates. This definition uses genotypes and sublineage calls only, no phenotype. Four ethA U-missense alleles qualify (`C_variants.csv`):

| Allele | Rule-neg carriers | S | R | Main sublineage | Share of that sublineage carrying it |
|---|---|---|---|---|---|
| S266R | 292 | 280 | 12 | lineage2.2.3 | 0.972 |
| N345K | 105 | 93 | 12 | lineage1.2.2 | 1.000 |
| A381P | 49 | 42 | 7 | lineage2.2.1 | 0.761 |
| P334A | 36 | 35 | 1 | lineage2.2.2 | 0.796 |

- In L2, **357 of 558 S carriers (64%)** carry one of these alleles, against 20 of 77 R carriers.
- Masking these four alleles at the feature level (isolates stay in the denominator), the L2 S carriers of any other ethA U-missense allele number 225, because 24 marker carriers also carry a second allele. The L2 S carrier rate becomes 225 / 3,110 = 0.072, against the source rate of 0.062. The matching R count is 62 of 146 (`diag3_out.txt`). (An earlier version said 201 / 3,110 = 0.065; that ignored the 24 double carriers.)
- None of the four occurs in L3 or L4. The source-trained model had never seen them.
- At sublineage level, lineage2.2.3 has 280 of 285 rule-negative S as carriers (`B_sublineage.csv`).

**What we missed.** A label-blind clade-marker filter was proposed before Study G: Gemini's round-4 critique, `FailureAnalysis_AtoF.md` §3.4 and Rank 3, and `LitReview_Biology.md` item 7. It was never built into the Study G rescue features. That is our error, not bad luck.

**Caveat.** The L2 rescue was not only ethA missense. 92 R were rescued in L2, but only 77 L2 rule-negative R carry an ethA U-missense allele. B2's other terms (truncating-LoF and related features) also fired. The per-isolate scores are not in the outputs, so we cannot split the 366 false rescues by feature. That needs a per-isolate dump (§4, item O0).

### 2.3 Threshold-quantile shift

The plan set τ as the (1 − q) quantile of source rule-negative S scores, with seeded tie-breaking (tie fractions 0.57, 0.60 and 0.39). A source quantile is only valid on the target if the S score distributions match. §2.1 shows they do not in L2. The realised L2 spend, on the same denominator as s (rule-negative S), was 366 / 3,124 = 0.117 with Study G's Stage 1 (366 / 3,110 = 0.118 with the PREDICTIONS-based count), about 7.8 times the 0.015 source spend. (An earlier version divided by all 3,481 L2 S and said 0.105, seven times; that mixed denominators.) That is more than the 2.9-fold carrier-rate ratio alone predicts, consistent with the extra B2 terms in §2.2. This is a covariate-shift failure of an inductive threshold. It is not a tuning failure.

### 2.4 Site and plate effects

The L2 rule-negative S carrier rate varies by site from 0.008 (site 20, 119 S) to 0.280 (site 02, 511 S) (`diag_postG_out.txt` §E). Site 08 gave 96 false rescues and site 02 gave 73 (`T7_sites.csv`). Sites differ in sublineage mix, so we cannot separate site from clade with these counts. Nothing here shows a plate artefact. We did not check by plate design this session.

### 2.5 FC4 can be run: genome-wide genotypes are in the downloaded tables

The cloud agent reported "no genome-wide genotype PCs available". In fact `data_g/MUTATIONS.parquet` (CRyPTIC v3.4.1) covers 3,909 genes and 53,984 isolates, which is genome-wide. Its handoff may not have included this 1 GB file.

Label-free PCs computed this session (`pcs_postG_out.txt`):
- 11,289 L1–L4 ETH-cohort isolates.
- 396,949 distinct non-indel variant keys, of which 10,337 have a frequency of 0.5–99.5%.
- PC1–20 explain 0.817 of the variance of that matrix; PC1 alone explains 0.343.
- 98.6% of PC1–10 variance lies between sublineages.

These PCs, or a kinship matrix built from the same SNPs, make a pyseer-style LMM or a PC-adjusted logit possible for FC4. pyseer is Lees 2018 [C, verified earlier].

### 2.6 Pre-registered sensitivity analyses were not reported

Plan §6.5 pre-registered four sensitivity analyses:
- G1 at s = 0.01 and s = 0.02;
- the label-free target-quantile threshold (C13);
- expected-value tie credit;
- the wild bootstrap.

`StudyG_DevResult.md` reports only the wild bootstrap, which it calls unstable (274 of 500 draws unusable). The other three are missing. They cannot rescue G1, but they are pre-registered and must be reported. C13 is directly informative about the §2.3 failure.

### 2.7 A label-free homoplasy proxy does not look protective

As a check on an idea from `FailureAnalysis_AtoF.md` §3.4, we counted isolates by how many sublineages carry each allele. Each isolate is placed once, in the bin of its most widespread allele (`diag3_out.txt`). An earlier version counted 7 S and 1 R twice (isolates with two alleles in different bins), giving 1,005 S / 141 R instead of the true 998 S / 140 R.

| Sublineages carrying the allele | S isolates | R isolates |
|---|---|---|
| 1 | 647 | 74 |
| 2 | 229 | 58 |
| 3–4 | 69 | 6 |
| 5+ | 53 | 2 |

Bins 1 and 2 hold the four clade-marker alleles (S266R and A381P sit in one sublineage; N345K and P334A in two), so this proxy mostly measures identity by descent, not independent origins.

Alleles seen in five or more sublineages are mostly in susceptibles. A crude sublineage-count proxy is therefore not a resistance prior here. A proper tree-based homoplasy count might behave differently, but we looked at labels to learn this, so any homoplasy feature is now post-hoc on CRyPTIC.

---

## 3. Techniques from the literature

### 3.1 Neyman–Pearson (NP) classification

- Tong, Feng & Li 2018, *Sci Adv*, doi:10.1126/sciadv.aao1659 [C]. The NP umbrella algorithm picks an order statistic of held-out class-0 scores so that P(type-I error > α) ≤ δ. It needs n ≥ log δ / log(1 − α) class-0 points. At α = 0.015 and δ = 0.05 that is 199. Our source rule-negative S counts are 3,843 or more per fold, so n is not the problem.
- Tong, Feng & Zhao 2016, *WIREs Comput Stat*, doi:10.1002/wics.1376 [C] (survey). Scott & Nowak 2005, *IEEE Trans Inf Theory*, doi:10.1109/tit.2005.856955 [C].
- Qiu, Zhao & Zheng 2026, *Biometrics*, doi:10.1093/biomtc/ujag138 [C], "Shift-adjusted Neyman–Pearson classifiers via single index modeling (SACSIM)". This is NP under distribution shift. Abstract not opened, so its assumptions are unverified for our setting.
- **Limit for us.** The NP guarantee holds for the distribution the class-0 sample came from. Study G's τ was already a source quantile. Under lineage shift, NP alone repeats the Study G failure.

### 3.2 Conformal, Mondrian and covariate-shift thresholds

- Vovk, Gammerman & Shafer, *Algorithmic Learning in a Random World*, 2nd ed. 2022, doi:10.1007/978-3-031-06649-8 [C] (Mondrian / group-conditional conformal).
- Angelopoulos & Bates 2023, *Found Trends ML*, doi:10.1561/2200000101 [C]. Barber, Candès, Ramdas & Tibshirani 2023, *Ann Stat*, doi:10.1214/23-AOS2276 [C]. Bates et al. 2023, *Ann Stat*, doi:10.1214/22-AOS2244 [C] (conformal p-values for outliers, a one-class analogue of FPR control).
- Tibshirani, Barber, Candès & Ramdas 2019, "Conformal prediction under covariate shift", NeurIPS [U, no Crossref DOI].
- **Limits for us.**
  - Mondrian-by-lineage needs labelled S from the target lineage, which LOLO forbids.
  - Weighted conformal needs a bounded likelihood ratio between target and source covariates. The L2 clade-marker alleles have zero source support (§2.2), so the weights are unbounded on exactly the isolates that caused the failure.
  - Neither fixes Study G as it stands.

### 3.3 Target-unlabelled adaptation

- Saerens, Latinne & Decaestecker 2002, *Neural Comput*, doi:10.1162/089976602753284446 [C] (prior-shift EM). Prior shift is not our problem: the shift is in S-class covariates.
- Lipton, Wang & Smola 2018, BBSE, ICML [U]. Garg et al. 2022, ATC, ICLR [U]. Podkopaev & Ramdas 2021, label-shift conformal, UAI [U] (Crossref search did not find it).
- Blanchard, Lee & Scott 2010, "Semi-supervised novelty detection", JMLR [U, no DOI]. This is the closest theory to the bound below.

**A simple label-free bound that fits our structure** (our derivation; elementary, not claimed as new theory):
- Rule-negatives are mostly S: 93.8–97.9% by lineage (§2.1).
- Every rescued S is a flagged isolate, so rescued S ≤ flags.
- If the share of R among target rule-negatives is at most π_max, then S_target ≥ (1 − π_max) × N_ruleneg.
- Capping flags at s × (1 − π_max) × N_ruleneg therefore guarantees Δspec ≥ −s **deterministically**, with no target labels and no exchangeability assumption. The only assumption is the π_max bound.
- This is the C13 target-quantile idea with a prevalence correction.

**Cost, illustrated with already-viewed counts.** These numbers are post-hoc.
- With s = 0.015 and π_max = 0.10, the caps are 43 (L2), 10 (L3) and 64 (L4) flags: 117 in total. Δspec ≥ −117 / 9,241 = −0.013.
- G1's sensitivity CI lower bound sat at about 54% of its point estimate. By the same ratio, Δsens LB > 0.01 needs a point of about 0.02, about 29 R among 117 flags: precision near 25%.
- For comparison, the R share is 12% among all L2 rule-negative carriers and 22% among L2 carriers of a non-marker allele (62 R, 225 S).
- **Honest expectation: the specificity leg would pass by construction; the sensitivity leg is uncertain to unlikely.**

### 3.4 Genome-wide lineage adjustment

- Price et al. 2006, *Nat Genet*, doi:10.1038/ng1847 [C] (PCA). Lippert et al. 2011, *Nat Methods*, doi:10.1038/nmeth.1681 [C] (FaST-LMM). Zhou & Stephens 2012, *Nat Genet*, doi:10.1038/ng.2310 [C] (GEMMA).
- Lees et al. 2018, pyseer, doi:10.1093/bioinformatics/bty539 [C]. Earle et al. 2016, doi:10.1038/nmicrobiol.2016.41 [C]. Lees & Bentley 2016, *Nat Rev Microbiol*, doi:10.1038/nrmicro.2016.82 [C].
- Farhat et al. 2013, phyC, doi:10.1038/ng.2747 [C].
- CRyPTIC tables allow genotype PCs and kinship (§2.5). The one caveat: an ethA burden that is collinear with a clade (S266R ≈ lineage2.2.3) will be absorbed by PCs or kinship. That is the right behaviour for an association check, and it is why FC4 matters.

### 3.5 Structure-aware variant effect

- Cheng et al. 2023, AlphaMissense, *Science*, doi:10.1126/science.adg7492 [C]. Its released predictions cover the human proteome. We found no released EthA (M. tuberculosis) scores. Treat it as **not available** for us unless someone shows otherwise [U].
- Lin et al. 2023, ESM-2, *Science*, doi:10.1126/science.ade2574 [C]. Meier et al. 2021, ESM-1v, bioRxiv doi:10.1101/2021.07.09.450648 [C]. Frazer et al. 2021, EVE, *Nature*, doi:10.1038/s41586-021-04043-8 [C].
- Green, Tasmin, Vargas & Farhat 2026, *eLife*, doi:10.7554/elife.109450 [C]: structural context predicts resistance effect. This is prior art for our B6 structural features.
- Fernandes-Machado et al. 2026, bioRxiv, doi:10.64898/2026.04.16.718980 [C; abstract read]. It maps EthA substitution hotspots onto a structural model, finds three clusters including ligand-binding pockets, gives five scoring criteria, and functionally tests D58G. This is prior art for structure-ranked EthA substitutions.
- Liu et al. 2026, *Biomolecules*, doi:10.3390/biom16091333 [C]: flexible peripheral segments modulate EthA activity.
- Our own data: B4 (ESM-2) did not beat B2 in Study F, and B6 was within 1 SE of B3 in Study G (L3 0.706 vs 0.692; L4 0.640 vs 0.635).

### 3.6 Biology (EthA / EthR / MshA)

- EthA activation of ETH: Baulard 2000, doi:10.1074/jbc.M003744200 [C]; DeBarber 2000, *PNAS*, doi:10.1073/pnas.97.17.9677 [C]; Vannelli 2002, doi:10.1074/jbc.m110751200 [C].
- EthR repression: Willand 2009, *Nat Med*, doi:10.1038/nm.1950 [C]; Blondiaux 2017, *Science*, doi:10.1126/science.aag1006 [C].
- mshA / mycothiol: Vilchèze 2008, *Mol Microbiol*, doi:10.1111/j.1365-2958.2008.06365.x [C].
- Clinical isolate genetics: Morlock 2003, doi:10.1128/AAC.47.12.3799-3805.2003 [C]; Brossier 2011, doi:10.1128/aac.01030-10 [C]; Wang 2026, *Front Cell Infect Microbiol*, doi:10.3389/fcimb.2025.1725219 [C].
- Phenotype noise: Chen 2025, *BMC Microbiol*, doi:10.1186/s12866-025-04388-4 [C] reports that LJ DST underestimates prothionamide resistance. ETH labels are noisy near the breakpoint, which favours MIC-aware endpoints.
- Implication: a loss of EthA function plausibly confers resistance, but a fixed clade allele in susceptibles (S266R in 280 S) is weak evidence of loss of function. Routing such alleles to "indeterminate" matches the catalogue's "uncertain significance" grading **without** calling them neutral.

### 3.7 Recent ETH prediction papers (2023–2026)

- Kulkarni et al. 2026, *Nat Commun*, doi:10.1038/s41467-026-72225-x [C]: CNNs quantify MIC.
- Westhead et al. 2025, *Microb Genom*, doi:10.1099/mgen.0.001592 [C]: gnomonicus on 2,663 samples.
- Pruthi et al. 2024, *Sci Rep*, doi:10.1038/s41598-024-77947-w [C].
- Tasmin et al. 2026, BIG-TB benchmark, bioRxiv doi:10.64898/2026.01.30.702134 [C].
- Europe PMC searches (`epmc_eth.txt`) found no paper that uses leave-one-lineage-out evaluation for ETH or reports a lineage-shift-guarded specificity bound. A search hit list is not proof of absence. This is **not found**, not "novel".

---

## 4. External ETH-phenotyped data (public metadata only)

Nothing was downloaded beyond metadata, and nothing needed an account. Downloading reads still needs the user's OK under our rules.

| Source | ETH-phenotyped with reads | Overlap with CRyPTIC | Independent, usable |
|---|---|---|---|
| BV-BRC genome_amr, evidence = Laboratory Method | 11,638 genomes (88,600 more records are computational predictions) | 10,795 (92.8%) by run or BioSample | 843: 36 R / 98 S / 12 I binary (with SRA); 697 MIC-only (559 Farhat 2019 Peru, agar dilution, PRJNA343736; 138 Eldholm 2015 Argentina outbreak) |
| NCBI BioSample antibiograms ("M. tuberculosis" AND ethionamide) | 1,018 BioSamples, 1,016 SRA-linked, 1,004 with an ETH antibiogram row (the other 14 have no ETH row) | 1 (an intermediate, so not in the R/S counts) | ETH 553 R / 435 S / 16 I. FIND XDR trial PRJNA1087582: 290 R / 216 S. Seq&Treat Phase II PRJNA1160005: 231 R / 147 S. Others are small. |
| NCBI SRA PRJNA343736 | 1,118 SRA records | not checked by run | reads for the Farhat 2019 set, by BioSample |
| GenTB | site responds (HTTP 200) | not scouted | not scouted |
| TB Portals | needs signup | excluded | excluded |

Sources: BV-BRC API queries (`ext/part_*.json`, `ext/bvbrc_eth_genomes.json`); NCBI E-utilities (`ext/ncbi_bs_eth.xml`); overlap by `WGS_SAMPLES.parquet` run and sample accessions (`ext/bvbrc_overlap_out.txt`). PMIDs were resolved on Europe PMC: 35944070 is the CRyPTIC GWAS 2022, 35989319 Dreyer 2022, 31086182 Farhat 2019, 29358649 Coll 2018.

**Unchecked risks:**
- Overlap with the WHO catalogue v2 training set. If FIND isolates trained the catalogue, the rule baseline is optimistic there.
- The same isolate filed under two accessions. Check with SNP distance after genotyping.
- Test method and critical concentration. The NCBI records mostly say "missing".

**Size of the clean external set:** 988 binary (NCBI) + 134 binary (BV-BRC) = 1,122 isolates (589 R / 533 S), plus up to 697 MIC-only. Restricted to samples with an Illumina WGS run on ENA: 1,046 isolates (563 R / 483 S); the 75 PRJNA650381 samples have only nanopore WGS, and one BV-BRC sample has no Illumina WGS run (`postg_sources/ext/ext_runs_summary.txt`). An earlier version said 1,116 / 588 R, from a per-PMID table that dropped 6 BV-BRC rows without a PMID (1 R, 5 S). The R count among catalogue-negatives is **unknown** until genotyping. If catalogue sensitivity were about 0.80, as in CRyPTIC, there would be roughly 100–120 rule-negative R. That is an assumption, not a measurement.

---

## 5. Ranked options

Expected gain is our honest guess. "Novel?" compares against §3, with any found prior art named.

| Rank | Option | Expected gain | Novel? | Post-hoc risk | Needs |
|---|---|---|---|---|---|
| **O0** | **Housekeeping (do first).** Report the pre-registered §6.5 sensitivity analyses (s = 0.01/0.02, C13 target-quantile, EV tie credit). Dump per-isolate L2 scores to split the 366 false rescues by feature. Re-run FC4 with genome-wide PCs and a pyseer LMM from `MUTATIONS.parquet`. | Restores completeness. FC4 may pass or fail; either is informative. | No | Low (pre-registered, or a falsification check) | Cloud agent only |
| **1** | **External confirmation.** Freeze on all CRyPTIC L1–L4: model, features, clade-marker routing (O3), and the label-free flag cap (O2) with π_max set from published or CRyPTIC-all values. Then evaluate once on the FIND XDR + Seq&Treat + BV-BRC non-CRyPTIC sets. Report Δsens/Δspec against the WHO v2 rule with pre-set margins. | The only route to a confirmatory, honest positive. Power is unknown until rule-negative R are counted. Plausibly 40–60%; this is a guess. | Not found in the literature: a LOLO-developed, lineage-shift-guarded ETH rescue confirmed on independent trial data | Low, if frozen and tagged before any external label is read; genotyping first, labels last | User OK to download public SRA reads (no signup); compute for about 1,100 genomes (cloud agent) |
| **2** | **Label-free specificity cap** (§3.3) as the threshold rule, with NP-umbrella flavour on the source side for the π_max bound. | Specificity leg passes by construction. Sensitivity gain is probably small (illustrated: needs about 25% precision among capped flags). | The bound is elementary. Its use for catalogue-anchored rescue under lineage shift was not found in the literature. | High on CRyPTIC (designed after seeing G). Low if used only in option 1. | None |
| **3** | **Clade-marker routing.** Alleles carried by ≥ 50% of a sublineage (label-free, computed on all genotypes including unlabelled target) are routed to "indeterminate", not rescued and not called neutral. Coverage is reported. | Removes 333 of 558 L2 S carriers (60%) from the rescue pool at the feature level; L2 S carrier rate falls from 0.179 to 0.072 in §2.2 counts. | Lineage-marker masking is known (Coll et al. 2014 SNP barcode, *Nat Commun*, doi:10.1038/ncomms5812 [C]). Three-way output with coverage for ETH rescue was not found. | High on CRyPTIC (found by looking at L2 S carriers) | None |
| **4** | **MIC-aware endpoint** (interval-censored log2 MIC) for the association arm (`FailureAnalysis` Rank 3), PC/LMM-adjusted, inhA/fabG1-wt subset. | Association claim only. Smaller, more defensible question. | Low to moderate (Farhat 2019 GWAS on MIC exists) | Moderate | None |
| **5** | Mondrian or weighted conformal thresholds | Little. Unbounded weights on unseen clade alleles; Mondrian needs target labels. | No | — | Not recommended as primary |
| **6** | Structure / PLM features (AlphaFold RSA, ESM, EVE) | Small. B6 within 1 SE in G; B4 lost in F. Prior art: Green 2026 eLife and Fernandes-Machado 2026. | No | Moderate | — |

**Recommended path:** O0 now. Then O1 with O2 + O3 frozen inside it, pending the user's OK for public reads. O4 runs in parallel as a modest association paper section. On CRyPTIC, O2 and O3 can only be reported as **post-hoc exploratory** numbers.

**What we can say today:** the rare ethA missense signal survives three falsification checks, and Study G's specificity failure is explained by lineage-specific allele carriage visible without labels. Both are descriptive, post-hoc findings, not a positive confirmatory result.

---

## 6. Things we did not do

- No model was fitted. No ETH result was re-run.
- No external reads were downloaded and no account was created.
- WHO catalogue training overlap was not checked.
- GenTB was not scouted in depth.
- The abstracts of SACSIM 2026 and Green 2026 were not opened this session.
