# RESEARCH_v7: next direction after the v5.1 and v6.0 nulls

Prepared 2 Dec 2026 (IST) by Grok Bot (research assistant). No AI is an author. Nobody was contacted, nothing was downloaded, and no sign-up was made. No sealed outer label and no custodian key was touched. No model was fitted. No v6 held-out clade (T′) label was read for this note.

Status: research proposal for a Neon (High) review. Nothing here is locked. Every number below comes from a file named beside it.

---

## 0. Where we stand (from files on the box)

**v5.1** closed null: 0 of 11 pairs passed the headroom screen (`PLAN_v5.1.lock`, `pilot_v51/screen_v51.json`).

**v6.0** closed null on 2 Dec 2026: 1 of 11 passed, and the plan needed at least 3 (`v6/screen_v60.json`, lock `PLAN_v6.0.lock`). The gate was zero-shot AUROC in [0.58, 0.88], nAUPRC in [0.15, 0.85], and an augmented gap of at least 0.10. All values are 5-seed medians.

| Pair | AUROC | nAUPRC | Gap | Reading |
|---|---|---|---|---|
| Kp cefoxitin | 0.761 | 0.551 | 0.157 | headroom (PASS) |
| Kp piperacillin-tazobactam | 0.548 | 0.068 | 0.138 | the catalogue barely ranks isolates; labels add a lot |
| Kp cefepime | 0.863 | 0.737 | 0.089 | some headroom |
| Kp tetracycline | 0.780 | 0.715 | 0.061 | moderate |
| Kp meropenem | 0.899 | 0.782 | 0.049 | near saturation |
| Kp imipenem | 0.934 | 0.832 | 0.035 | saturated |
| Kp tobramycin | 0.917 | 0.863 | 0.027 | saturated |
| Kp amikacin | 0.847 | 0.649 | 0.017 | low AUROC but no label gain |
| Kp gentamicin | 0.972 | 0.954 | 0.001 | saturated |
| Sa ciprofloxacin | 0.966 | 0.951 | −0.001 | saturated |
| Sa erythromycin | 0.995 | 0.969 | 0.019 | saturated |

In plain words, choosing *which isolates to label* cannot show much gain when gene presence already predicts the label. A new direction has to change *what is predicted* or *what information is used*, not only *which isolates are labelled*.

**Already done, so these can't be the novelty:** the CRyPTIC TB LineageGuard work (clade and lineage hold-out, Studies A–H, mostly vetoed or null, see `paper/FACTS.md`). Also the lineage-aware AL design on Yu et al. data (v1–v6). A null-result or headroom-screen paper is option (a); the LineageGuard clade-holdout paper is option (b).

## 1. What is on the box (checked 2 Dec 2026)

| Asset | Count | Source |
|---|---|---|
| Kp AMRFinderPlus outputs (v6 run) | 2,259 files (2,257 with ≥1 hit) | `pilot_v51/amrfinder/tsv/kp_*` |
| Sa AMRFinderPlus outputs | 1,617 files | `pilot_v51/amrfinder/tsv/sa_*` |
| Assemblies (Kp + Sa clade genomes) | 3,876 | `pilot_v51/assemblies/fna` |
| Panaroo gene presence/absence matrix | Kp 3,205 × 14,349; Sa 3,796 × 6,061 | `pilot_v51/cache_*/pan_matrix.npy` |
| Core SNP matrix (subsampled) | Kp 3,205 × 20,000; Sa 3,796 × 20,000 | `pilot_v51/cache_*/snp_matrix.npy` |
| Yu et al. metadata incl. raw MIC string, sign, unit, method, platform, standard, year | Kp and Sa | `data/AMR_prediction/metadata/*_checkm.tsv` |
| E. coli | 3 assemblies only; Mendeley Rtab/VCF; no AMRFinderPlus | `assemblies/`, `data/mendeley_ecoli/` |

**A clean development partition exists.** In the Kp split files, 856 genomes are `training`/`val` in **every** drug split and never in any `clade_k`, so they are never in a v6 held-out clade. 777 of them are in the pan matrix. None has an AMRFinderPlus output or an assembly on the box (`v7/desc_stats_dev856.json`). We call this set **dev-856**.

**Labels beyond the 11 pairs.** Among the 2,259 annotated Kp genomes, the metadata carries phenotypes for about 20 drugs, each with ≥1,200 labelled genomes, mostly MIC. Examples: ciprofloxacin 1,805, SXT 1,754, ceftazidime 1,692, ceftriaxone 1,556, levofloxacin 1,431 (counts of non-missing labels only, no outcomes read; script output 2 Dec). Sa MIC coverage is thin, e.g. erythromycin 135 MIC rows of 1,433 labelled.

## 2. Descriptive stats computed for this note (no model, no T′ labels)

Scripts: `v7/desc_stats.py`, `v7/desc_stats_dev856.py`, `v7/desc_stats_trainval.py`, plus an inline mechanism count. Outputs: `v7/desc_stats_*.json`.

**2.1 Label-free (all annotated genomes).** Kp: carbapenemase gene in 841 of 2,259 genomes; blaOXA-1 in 637; blaTEM in 1,174; any ompK35/36 POINT call in 1,276; plasmid AmpC (DHA/CMY/ACT/FOX/MOX) in only 46; ≥2 blaSHV gene hits in 50; blaSHV on ≥2 contigs in 45. Kp AMR rows by method: EXACTX 33,481, BLASTX 27,798, ALLELEX 9,864, POINTX 6,920, PARTIALX 1,167, INTERNAL_STOP 686, PARTIAL_CONTIG_ENDX 586, POINTN 83.

**2.2 Labels are stale under current CLSI breakpoints (dev-856 only).** We re-read each recorded MIC interval (sign + value) under the old and the current CLSI breakpoints. Rows: MIC methods only.

| Drug (Kp) | MIC rows | Category changes, old → current | Uncategorisable under current (censored interval straddles the breakpoint) |
|---|---|---|---|
| Gentamicin (≤4/≥16 → ≤2/≥8) | 662 | 123 (18.6%) | 3 (0.5%) |
| Tobramycin (≤4/≥16 → ≤2/≥8) | 514 | 97 (18.9%) | 0 |
| Amikacin (≤16/≥64 → ≤4/≥16) | 560 | 157 (28.0%) | 191 (34.1%) |
| Pip-tazo (≤16/≥128 → ≤8/≥32) | 598 | 142 (23.7%) | 0 |

The recorded phenotype matches the **old** CLSI reading in 450/454 (gentamicin), 440/455 (tobramycin), 448/455 (amikacin) and 424/427 (pip-tazo) dev-856 rows. It matches the current reading in only 393, 372, 140 and 341. Most rows are CLSI 2017.

Breakpoints verified: aminoglycosides, CLSI M100-Ed33 (2023), from the CLSI AST News Update 2023 and Schuetz et al. 2025, *J Clin Microbiol*, doi:10.1128/jcm.01623-23. Pip-tazo, CLSI M100-S32 (2022), from Tamma et al. 2023, *Clin Infect Dis*, doi:10.1093/cid/ciac688, and the FDA recognition page.

So the v6 models, like most published models on BV-BRC labels, learn a boundary that CLSI has since moved. The "saturated" aminoglycosides are saturated against the old boundary only.

**2.3 Cross-drug phenotype redundancy (dev-856; recorded R vs S; best single other drug, balanced accuracy, n, n_R).** Cefoxitin: ertapenem 0.904 (156, 130), meropenem 0.860 (464, 229). Pip-tazo: amoxicillin-clavulanate 0.962 (132, 86), tobramycin 0.796 (375, 258). Cefepime: amoxicillin-clavulanate 0.886 (137, 83), tobramycin 0.800 (352, 238). Tetracycline: best 0.632 (SXT). These are phenotype-only and label-only. They say nothing yet about what a phenotype adds *on top of* the genome.

**Not computable without new data.** Unexplained-resistance rates (R with no catalogue determinant) on dev-856 need AMRFinderPlus on those 856 genomes, and their assemblies are not on the box.

---

## 3. Ranked candidate directions

Score = novelty × chance of a positive pre-registered result × feasibility on the box. All are scored honestly. P(+) is our judgement, not a measured probability.

### Rank 1 — D1: Breakpoint-portable genomic AST: interval-censored MIC models under clade hold-out and breakpoint revision

- **Closest prior work (verified):**
  - Shuaibu 2026, Zenodo dataset and code, doi:10.5281/zenodo.23279195. Interval-censored likelihood vs bound substitution, deletion and dichotomising, on 5,584 BV-BRC Kp genomes and 41 drugs, with random K-fold and leave-one-study-out. Only the deposit description was read; the manuscript is **UNVERIFIED** (not found).
  - Aselstyne et al. 2026, bioRxiv, doi:10.64898/2026.06.28.734076. Relabels NCBI AST data to current CLSI MIC breakpoints, with up to a 19% label swap.
  - Batisti Biffignandi et al. 2024, *Microb Genom*, doi:10.1099/mgen.0.001222. Kp MIC regression vs classification; drops the censoring signs.
  - Nguyen et al. 2018, *Sci Rep*, doi:10.1038/s41598-017-18972-w. Kp MIC panel, XGBoost, ±1 dilution accuracy.
  - Lipworth et al. 2024, medRxiv, doi:10.1101/2024.05.15.24307162. Interval regression of gene effects on E. coli MIC; association, not prediction under shift.
  - Elseifi et al. 2026, *mSphere*, doi:10.1128/msphere.00647-26. Review that recommends treating censored MICs as censored.
  - Yu et al. 2025, *PLoS Biol*, doi:10.1371/journal.pbio.3003539. Lineage-biased sampling confounds AMR ML; this is our data source.
- **Gap:** No paper found (in the sources we reached) that tests whether a model trained once on censored MICs under **old** breakpoints predicts the **current** category under **phylogenetic clade hold-out**. Nor did we find one that compares it with (i) a binary model on the recorded old labels and (ii) a binary model retrained on relabelled rows, which must drop the rows that can't be categorised (34.1% for amikacin in dev-856).
- **Hypothesis:** An interval-censored AFT/ordinal gradient-boosted model on AMRFinderPlus features keeps the uncategorisable rows as intervals. Thresholded at the current CLSI breakpoint, it beats both binary baselines on the current-breakpoint category under clade hold-out. This is association-based prediction, not a causal claim.
- **Pairs:** Kp gentamicin, tobramycin, amikacin and pip-tazo (all four have verified CLSI revisions and ≥18% relabelling in dev-856). Sa is excluded because MIC coverage is too thin.
- **Pre-registerable primary metric:** balanced accuracy of R (current CLSI R breakpoint) vs not-R on held-out-clade isolates whose MIC interval is categorisable under the current breakpoint. Equal weight per (pair, clade) cell, using the 3 largest eligible clades as in v6.
  - H1 (gatekeeper): censored model − old-label binary model ≥ +0.05, with a one-sided paired test across cells.
  - H2 (the methodological claim): censored model − relabelled binary model ≥ +0.02 and p < 0.05 (intersection-union over the 4 pairs, or a pooled test, to be fixed at lock).
  - Secondary: interval-censored log-likelihood vs an intercept-only null, essential agreement (±1 dilution) on uncensored rows, and very major errors.
- **Cheap headroom check (no evaluation test set):**
  - Label-only part, done (§2.2): relabelling share ≥10% in all 4 pairs, and ≥1 pair with ≥20% uncategorisable rows.
  - Model part, run after lock on dev-856 only: pan-matrix features (777 genomes), inner grouped CV. Proceed only if (censored − relabelled binary) ≥ 0.01 on dev.
- **Risk of null:** H1 is very likely positive, and partly by construction, so it shows that relabelling matters, not that the method is new. H2 is a genuine test, with moderate P(+) of about 0.4–0.6 by our judgement. Further risks:
  - The "uncategorisable" rows sit mostly at low MICs, which biases the test set toward resolvable isolates. This must be reported.
  - The recorded MIC panels end at different concentrations by platform (BD Phoenix vs Vitek), so censoring is platform-dependent.
- **Feasibility:** high. MICs and AMRFinderPlus outputs for the clade genomes are on the box. No new data is needed for the clade evaluation. The dev check uses the pan matrix.
- **Novelty:** moderate. The censored likelihood is not new (Shuaibu 2026), and neither is relabelling (Aselstyne 2026). The combination of breakpoint-revision transfer and clade hold-out was not found. A wider search is still needed (Scholar/IEEE blocked in past sessions).

### Rank 2 — D2: Genome-plus-one-test (genome-guided selective AST) for the headroom drugs

- **Closest prior work (verified):**
  - Inda-Díaz et al. 2026, *mBio*, doi:10.1128/mbio.03431-25. A transformer predicts unmeasured AST from a partial AST panel plus patient data, with conformal uncertainty. It uses **no genome**.
  - Hagerman et al. 2025, arXiv:2502.14919 (GenoARM). RL selects which **genes** to test by PCR. It does not choose phenotypic tests.
  - Tharmakulasingam et al. 2022, IEEE Access 10:113073–113085, multilabel AMR with missing labels. Reference read in the GenoARM bibliography only; DOI **UNVERIFIED**.
  - Active feature acquisition survey, arXiv:2502.11067 (seen in a search listing, not opened, **UNVERIFIED** metadata).
- **Gap:** No paper found that combines WGS genotype with **one** measured phenotype of a *different* drug to predict a headroom drug under clade hold-out. Nor one that asks, per isolate, *which* phenotypic test the genome model should request (active feature acquisition with phenotypes as features).
- **Hypothesis:** For Kp cefoxitin and pip-tazo (v6 headroom), AMRFinderPlus features plus one companion phenotype beat both genome-only and companion-only models. The companion is fixed in advance from dev-856 (cefoxitin → meropenem, 0.860 single-drug balanced accuracy, n = 464; pip-tazo → tobramycin, 0.796, n = 375; minimum n ≥ 300).
- **Pre-registerable primary metric:** nAUPRC on T′ (v6 definition), with an intersection-union test over the 2 pairs. Genome+companion − max(genome-only, companion-only) ≥ +0.05, with a one-sided paired test across (clade, seed) cells. Secondary: per-isolate adaptive choice of companion vs the fixed companion (exploratory).
- **Cheap headroom check (no evaluation test set):**
  - Label-only part, done (§2.3): companion-only balanced accuracy ≥ 0.75 for both pairs.
  - Model part, after lock, on dev-856 with pan features: the conditional gain of the companion given the genome ≥ 0.03 nAUPRC in inner CV.
- **Risk of null:** moderate. The companion phenotype may only re-encode the genes the model already sees (e.g., carbapenemase → both drugs). Correlated errors from the same AST panel or platform can inflate the gain, so platform-stratified results are required. Reviewers may also call it "obvious"; the per-isolate test-choice arm is where the novelty lives.
- **Feasibility:** high. Phenotypes for about 20 drugs are already in the metadata for the annotated genomes.
- **Novelty:** moderate–high (not found in the sources reached).

### Rank 3 — D4: AST measurement-noise ceiling: are "saturated" pairs at the reproducibility limit?

- **Closest prior work:**
  - Nguyen et al. 2018 (±1 dilution accuracy, verified above).
  - Elseifi et al. 2026, *mSphere* (phenotype quality and platform variability, verified).
  - Patrini et al. 2017, label-noise forward correction, arXiv:1609.03683 (verified).
  - ISO 20776-2 and CLSI M23 essential-agreement conventions (not fetched, **UNVERIFIED** for exact wording).
- **Gap:** No paper found that splits clade-hold-out errors of a catalogue model into near-breakpoint errors (within ±1 doubling dilution, inside MIC reproducibility) and far errors (likely missing mechanisms). Nor one that uses this split to say which pairs still have *learnable* headroom.
- **Hypothesis:** In the v6-saturated pairs (gentamicin, tobramycin, imipenem), most residual errors sit within ±1 dilution of the breakpoint. In pip-tazo and cefoxitin, most sit far from it, where mechanisms are missing.
- **Primary metric:** the share of errors within ±1 dilution vs the share expected from the MIC distribution alone, per pair, with a bootstrap CI. Success: a pre-specified contrast (e.g., ≥ 0.20 higher share in saturated than in headroom pairs).
- **Headroom check:** label-only, on dev-856. The share of MIC rows within ±1 dilution of the current and old breakpoints (cheap; not yet computed).
- **Risk:** low risk of a null finding, but this is a descriptive or diagnostic paper. It strengthens D1 and D3 rather than standing alone. It needs per-isolate predictions (a modelling run, dev status).

### Rank 4 — D3: Dosage- and context-aware β-lactamase features for pip-tazo (and cefoxitin)

- **Closest prior work (verified):**
  - Royer et al., *Antimicrob Agents Chemother*. Kp pip-tazo resistance often comes with IS26-mediated blaSHV-1 amplification on an IncFIB(K)_Kpn3 plasmid (PTnSHV-L). DOI inferred from the supplement as 10.1128/aac.01682-25; PMC13148056 read.
  - Kp pip-tazo heteroresistance through β-lactamase copy number, *JAC-AMR* 2024, doi:10.1093/jacamr/dlae057 (abstract seen via search, not opened).
  - Schechter et al. 2018, *mBio*, doi:10.1128/mbio.00583-18.
  - Hansen et al. 2019, *J Antimicrob Chemother*, doi:10.1093/jac/dkz349.
  - Hubbard et al. 2020, *Nat Commun*, doi:10.1038/s41467-020-18668-2 (from the Royer reference list).
  - Edwards et al. 2022, *Microb Genom*, doi:10.1099/mgen.0.000789.
  - Davies et al. 2020, *Antimicrob Agents Chemother*, doi:10.1128/aac.02026-19 (E. coli co-amoxiclav: copy number and promoter explain much of the discordance).
- **Gap:** These are mechanism studies. We found no clade-hold-out predictive test of assembly-derived dosage and context features (blaSHV hits/contigs, blaSHV promoter POINTN, OXA-1, TEM, IS26 adjacency, IncFIB(K) replicon) added to catalogue presence/absence for Kp pip-tazo.
- **Hypothesis:** Adding these features raises pip-tazo zero-shot nAUPRC (v6: 0.068) under clade hold-out.
- **Primary metric:** zero-shot nAUPRC on T′, with features − catalogue-only ≥ +0.05.
- **Headroom check (label-free, done):** only 50 of 2,259 Kp genomes have ≥2 blaSHV hits, and 80 have a blaSHV promoter-type POINTN call. Assemblies collapse tandem amplifications, and BV-BRC assemblies carry no read depth. So **headroom from copy number is probably small**. OXA-1 (637 genomes) and TEM (1,174) are already catalogue features.
- **Risk of null:** high. IS26 and replicon calls need the ISfinder and PlasmidFinder databases, which are **new downloads** and need the user's OK. Copy number really needs reads, which would also be new data.

### Rank 5 — D5: Cross-species transfer (Kp → E. coli) for the same drug classes

- **Prior:** Hu et al. 2024, *Brief Bioinform*, doi:10.1093/bib/bbae206 (multi-species benchmark). Cheon et al. 2026, *Brief Bioinform*, doi:10.1093/bib/bbag451.
- **Blocker:** needs AMRFinderPlus on the E. coli assemblies (4,155 IDs listed in `data/assembly_ids/E_coli_available_ids.txt`; only 3 assemblies on the box). This is a **new download, needing the user's OK**. Not ranked higher, for that reason.

---

## 4. Recommendation for the Neon round

1. Lead with **D1**, with **D4** as its diagnostic companion. It uses the v6 numbers honestly: the "saturated" aminoglycosides become a target once the current breakpoint is applied, and pip-tazo is both a breakpoint-revision pair and a headroom pair.
2. Keep **D2** as the second study. It is the most novel framing and connects back to AL: acquiring the right *test*, not the right *isolate*.
3. D3 only if the user approves the database downloads. D5 only with an OK for the E. coli assemblies.
4. Status rule: every v7 run on the Yu clades is a **pre-registered development result**, because the v6 screen already saw those labels (v6 §0). A confirmatory claim needs fresh data. KlebNET-GSP AMRgenopheno (https://klebnet.org/amrgenopheno/; its size was seen in a search summary only, **UNVERIFIED**) or the NCBI AST browser would be candidates, and both **need the user's OK**.

## 5. Coverage limits

- Searched with WebSearch and WebFetch, plus Europe PMC for DOI checks (`v7/epmc_v7.txt`). Crossref rate-limited us (429).
- Google Scholar, IEEE Xplore, Scopus and WoS were not searched. "Not found" means not found in the sources reached.
- Not opened: the Shuaibu manuscript (not found), the AFA survey arXiv:2502.11067, and the dlae057 full text.
