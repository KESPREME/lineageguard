# RESEARCH_v3_ADDENDUM

Date of this check: 21 November 2026, Asia/Kolkata (IST). This addendum records verified follow-up on PLAN_v3. It does not replace PLAN_v3, change a frozen split, or report any active-learning result. No real AST labels were used in the timing work. Unlisted catalogue variants remain uncertain; they are never treated as neutral. No test-set tuning, causal claim, or clinical-validation claim is made. Google Scholar and IEEE Xplore searches are still incomplete (see §1.7). Nothing in this file has been sent to anyone.

## 1. Previously unverified items

### 1.1 AMRFinderPlus runtime (now measured)

Installed on this box with micromamba from bioconda, environment `/workspace/lineageguard/al_redesign/amrfinder_env`.

- Software version: 4.2.7
- Database version: 2026-10-29.1, downloaded from the official NCBI Pathogen Detection FTP tree (`https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/`) into `/workspace/lineageguard/al_redesign/amrfinder_db/latest`. No account was created.

Three public *E. coli* BV-BRC assemblies were downloaded with `limit(10000)` so every contig was retrieved (the API default of 25 contigs truncates these genomes). Nucleotide lengths match the BV-BRC `genome_length` field exactly:

| Genome ID | Length (nt) | Contigs |
|---|---:|---:|
| 562.48346 | 5,399,739 | 225 |
| 562.48349 | 5,337,373 | 218 |
| 562.48348 | 5,397,571 | 229 |

Command (nucleotide search plus point mutations): `amrfinder -n <fasta> -O Escherichia --threads {1|8} -d <db>`. `--plus` was not used. Wall times were measured with `time.perf_counter` on this box, 21 November 2026, 09:26:01–09:27:30 IST. `/usr/bin/time` is not installed on the box. Peak RSS was not reliably recorded (only the parent process was sampled). The eight-thread runs followed the one-thread runs on the same files, so they may be slightly helped by page cache.

| Genome | Threads | Wall (s) | Report rows (identical at 1 and 8 threads) |
|---|---:|---:|---:|
| 562.48346 | 1 | 22.834 | 7 |
| 562.48349 | 1 | 22.234 | 5 |
| 562.48348 | 1 | 22.235 | 7 |
| 562.48346 | 8 | 7.416 | 7 |
| 562.48349 | 8 | 7.418 | 5 |
| 562.48348 | 8 | 7.015 | 7 |

Mean wall: 22.43 s at 1 thread; 7.28 s at 8 threads (about 3.1×, not 8×). One-thread hits included the point mutation `gyrA_S83L` (method POINTX), which is the behaviour `--organism Escherichia` is meant to enable.

Official wiki “Running AMRFinderPlus” (page last edited 26 March 2026): `--threads` “defaults to 4 on hosts with >= 4 cores”; “Setting this number higher than the number of cores … may cause `blastp` to fail. Using more than 4 threads may speed up searches with nucleotide sequences, but will have little effect if only protein is used.” The same page describes BLAST and HMMER; it does not document a GPU mode. Treat AMRFinderPlus as CPU-only on the evidence of that page and of the `--threads` flag.

Logs: `/workspace/lineageguard/al_redesign/logs/amrfinder_timing/`.

### 1.2 `--organism` point-mutation support, mapped to the 24 eligible pairs

Two official sources were used.

1. The installed database’s own list, `amrfinder -l -d …/2026-10-29.1`, 32 tokens: `Acinetobacter_baumannii`, `Bordetella_pertussis`, `Burkholderia_cepacia`, `Burkholderia_mallei`, `Burkholderia_pseudomallei`, `Campylobacter`, `Citrobacter_freundii`, `Clostridioides_difficile`, `Corynebacterium_diphtheriae`, `Enterobacter_asburiae`, `Enterobacter_cloacae`, `Enterococcus_faecalis`, `Enterococcus_faecium`, `Escherichia`, `Haemophilus_influenzae`, `Helicobacter_pylori`, `Klebsiella_oxytoca`, `Klebsiella_pneumoniae`, `Neisseria_gonorrhoeae`, `Neisseria_meningitidis`, `Pseudomonas_aeruginosa`, `Salmonella`, `Serratia_marcescens`, `Staphylococcus_aureus`, `Staphylococcus_epidermidis`, `Staphylococcus_pseudintermedius`, `Streptococcus_agalactiae`, `Streptococcus_pneumoniae`, `Streptococcus_pyogenes`, `Vibrio_cholerae`, `Vibrio_parahaemolyticus`, `Vibrio_vulnificus`. `Mycobacterium_tuberculosis` is **not** in this list.

2. The NCBI wiki “Curated organisms” (last edited 26 March 2026; typo “Klebsiella penumoniae” is on that page). An “X” in “Mutational resistance” is the curators’ claim of relatively good coverage of phenotypically informative point mutations. The wiki marks mutational resistance “X” for *Escherichia*, *Salmonella*, *Klebsiella pneumoniae*, *Staphylococcus aureus*, and *Streptococcus pneumoniae*. *Mycobacterium tuberculosis* is listed in the table but with **no** “X” in any coverage column.

The official running page states that `--organism` “is only used where we have organism specific curation,” and that point-mutation screening requires that flag (rRNA mutations are not screened from protein-only input).

Mapping to PLAN_v3 organism–drug pairs: every species among the 24 pairs with ≥3 eligible clades (*E. coli*, *S. enterica*, *K. pneumoniae*, *S. aureus*, *S. pneumoniae*) has both an `--organism` token and a wiki mutational-resistance “X”. The secondary TB arm does **not** have `--organism` support in database 2026-10-29.1; WHO-catalogue rules remain the right primary catalogue for that arm.

### 1.3 Assembly availability outside the *E. coli* BV-BRC subset

Public BV-BRC genome API, no login: `https://www.bv-brc.org/api/genome/?in(genome_id,(…))`. A record with a `genome_length` of at least 1 Mb was counted as an available assembly. Failed batches: 0. Raw unique IDs in the Yu et al. metadata tables:

| Species | Unique IDs | BV-BRC records with length ≥ 1 Mb | Missing | Missing pattern |
|---|---:|---:|---:|---|
| *E. coli* | 5,836 | 4,155 | 1,681 | all 1,681 start with `ERR` |
| *K. pneumoniae* | 3,204 | 3,042 | 162 | PATRIC-style IDs with no current record (e.g. 573.129) |
| *S. enterica* | 3,924 | 3,764 | 160 | PATRIC-style IDs |
| *S. aureus* | 3,796 | 3,481 | 315 | PATRIC-style IDs |
| *S. pneumoniae* | 7,188 | 6,480 | 708 | PATRIC-style IDs |

The informative denominator is the Yu clade-split file (`train_test_split_<drug>.tsv`), not the raw metadata table. Counts below are split IDs that currently have a BV-BRC assembly. *E. coli*–ciprofloxacin is 2,896 / 4,576 (63.3%), matching the earlier BV-BRC subset size exactly (1,680 split IDs are the `ERR` genomes). Other candidate pairs are near 90%:

| PLAN_v3 candidate | Split n | With BV-BRC assembly | Fraction |
|---|---:|---:|---:|
| *E. coli*–ciprofloxacin | 4,576 | 2,896 | 0.633 |
| *K. pneumoniae*–gentamicin | 3,058 | 2,777 | 0.908 |
| *S. enterica*–ciprofloxacin | 3,580 | 3,230 | 0.902 |
| *K. pneumoniae*–meropenem | 2,668 | 2,435 | 0.913 |
| *S. aureus*–erythromycin | 2,500 | 2,255 | 0.902 |
| *S. pneumoniae*–erythromycin | 3,663 | 3,295 | 0.900 |
| *S. pneumoniae*–penicillin | 2,545 | 2,288 | 0.899 |
| *E. coli*–ampicillin | 3,416 | 2,830 | 0.829 |
| *S. enterica*–ampicillin | 3,844 | 3,467 | 0.902 |
| *K. pneumoniae*–tetracycline | 1,758 | 1,587 | 0.903 |
| *S. enterica*–tetracycline | 2,938 | 2,651 | 0.902 |

One *E. coli* split must not be used as an AMRFinderPlus pair without another assembly source: `amoxicillin_clavulanate` is 0 / 1,680. The separately named `amoxicillin_clavulanic_acid` split is 2,870 / 2,870. Those two files are not interchangeable.

Unique assemblies to annotate if the six confirmatory pairs use *S. pneumoniae*–erythromycin as pair 6: **14,508**. If pair 6 is penicillin instead: **13,501**. Adding a seventh and eighth pair as *E. coli*–ampicillin plus *K. pneumoniae*–tetracycline raises the union to **15,615**. *K. pneumoniae* gentamicin and meropenem already overlap (2,380 shared of 2,832 union).

These counts are “assembly present in BV-BRC today.” They are not a recompute of “eligible clades with pool ≥ 250” after dropping missing IDs. Borderline clades should be re-counted before freeze. Sequence download must use `limit(10000)` (or equivalent); the default 25-document page is not a complete genome.

### 1.4 IEEE BIBM 2026 page limit and deadline

Official CFP: `https://www3.cs.stonybrook.edu/~bibm2026/callforpaper2026.html`, also pointing at `https://ieeebibm.org/BIBM2026/`. Verified by fetching that page on 21 November 2026.

- Full papers: up to 8 pages, IEEE 2-column, **including** the main text, references, and appendices.
- Double-blind; no author names or affiliations in the submission.
- Full-paper submission: 5 July 2026.
- Notification: 25 September 2026.
- Camera-ready: 25 October 2026.
- Conference: 1–4 December 2026, Dallas, TX, USA.

As of 21 November 2026, the main-track deadline, notification date, and camera-ready date have all passed. BIBM 2026 is not a live submission target for this project. A 2027 CFP, if any, was not fetched and is unverified.

### 1.5 Doolan 2026 peer-review status

BIROn record `https://eprints.bbk.ac.uk/id/eprint/57934/`, fetched 21 November 2026: Doolan, Lita (2026), “When resistance tests disagree: discordance-directed inference in Mycobacterium tuberculosis complex drug resistance.” Item type: Monograph (Working Paper). Publisher line: Birkbeck, University of London. Status on the record: **(Unpublished)**. Date deposited: 24 September 2026, 15:50 (timezone not stated on the page). The record does not list a journal, a peer-review event, or an acceptance. Treat it as an unpublished working paper, not as a peer-reviewed article.

### 1.6 Sen 2009 D-optimality wording

Full text read from PMC2666524 (Sen, Johannes, and Broman, *Genetics* 181, DOI 10.1534/genetics.108.094607). Verbatim criterion:

> “D-optimality criterion: This criterion maximizes the determinant of the information matrix, det(J), or equivalently (det(J)) 1/ k, where k is the number of parameters. It minimizes the volume of the joint confidence ellipsoid of all the parameters. It is the most popular design criterion because it makes full use of the information matrix and is not affected by orthogonal reparameterizations of the parameter.”

They also use a c-optimality criterion (inverse of a contrast variance). PLAN_v3’s residualised log-det term is a D-criterion of that kind applied to catalogue-uncertain columns, not a result proved in Sen 2009. Sen 2009 studies selective genotyping and phenotyping in QTL experiments, not AMR label acquisition.

### 1.7 Google Scholar and IEEE Xplore (retried, still not usable)

Retried from this box on 21 November 2026 with a standard browser User-Agent.

- Google Scholar (`scholar.google.com/scholar?q=active+learning+antimicrobial+resistance+genome+phenotype+lineage`): HTTP 403, “your computer or network may be sending automated queries.” Saved: `lit/audit/gs_retry_2026-11-21.html`.
- IEEE Xplore HTML search: HTTP 200, but the visible page is chrome plus a captcha hook and contains **no search hits**. The REST `/rest/search` GET returned HTTP 405. Saved: `lit/audit/ieee_retry_2026-11-21.html` and `.json`.

PLAN_v3 kill criterion K8 remains open. Do not say “first” or that the literature was exhaustively searched.

## 2. Improvements and techniques (only sources actually read)

Adopt / do-not-adopt decisions below are for PLAN_v3 execution, not claims of empirical gain. Image-domain papers are evidence about algorithm behaviour, not about bacterial genomes.

### 2.1 Worth adopting

**A. Cold-start first batch: coverage or typicality, not committee uncertainty.** Hacohen, Dekel, and Weinshall, “Active Learning on a Budget: Opposite Strategies Suit High and Low Budgets,” ICML 2022, arXiv:2202.02794 (read). They argue that typical, high-density points are preferable at low label budgets and atypical or uncertain points at high budgets, and they introduce TypiClust: self-supervised features, cluster into `|L|+B` clusters, query the most typical example from the `B` largest uncovered clusters. Typicality is the inverse mean distance to *K* neighbours (*K*=20 in their experiments). Yehuda, Dekel, Hacohen, and Weinshall, “Active Learning Through a Covering Lens,” NeurIPS 2022, arXiv:2205.11320 (read), name the same cold-start failure of uncertainty sampling and propose ProbCover, which greedily maximises probability coverage of δ-radius balls in a representation space.

Reason: PLAN_v3 budgets start at 10 labels. The first target batch is exactly the cold-start regime those papers study. LICA already has a facility-location coverage term; the change is to **down-weight or drop BALD and mechanism disagreement on round 0**, and optionally add a TypiClust-style typicality rule on the tree or unitig geometry (not an ImageNet embedding). A TypiClust or ProbCover arm, using genomic distances, is a fair extra baseline. These papers do not study distribution shift or AMR; any transfer is a hypothesis.

**B. Conformal risk control for the false-susceptible rate, calibrated only on acquired target labels.** Angelopoulos, Bates, Fisch, Lei, and Schuster, “Conformal Risk Control,” arXiv:2208.02814v4 (read). The method controls `E[ℓ(C(X),Y)] ≤ α` for a monotone loss, and the paper’s worked examples include bounding the false-negative rate. Section 4.1 extends the guarantee under a known, bounded likelihood-ratio shift, and under covariate shift when `p(y|x)` is unchanged; for arbitrary shift it gives a total-variation degradation bound, not a free lunch.

Reason: if resistant is the positive class, FSR is a false-negative loss and is in scope for CRC. Calibration must use **target-domain** acquired labels, or a declared target calibration split, never the held-out test set and never source labels alone (lineage shift is not a demonstrated `p(y|x)`-invariant covariate shift, and the likelihood ratio is not known). With n on the order of 10–100 the bound is conservative and some rounds will abstain often. Use this as a **secondary reporting and abstention layer**, not as the acquisition objective, and pre-declare α.

**C. Tree-aware covariates or residualisation, already standard in microbial GWAS.** Lees, Galardini, Bentley, Weiser, and Corander, “pyseer: a comprehensive tool for microbial pangenome-wide association studies,” *Bioinformatics* 34:4310, 2018, DOI 10.1093/bioinformatics/bty539, PMC6289128 (read). pyseer adjusts for population structure with MDS of a distance matrix, with a phylogeny in the manner of phylogenetic regression, or with a linear mixed model (FaST-LMM) whose kinship can come from variants or from a tree. It also includes a lineage-effect procedure that the paper attributes to Earle et al. 2016 (that Earle paper was not re-read here).

Reason: PLAN_v3 already uses the tree for facility location and a residualised D-term. Adding phylogenetic PCs or a kinship-derived block as covariates, or residualising catalogue features against the tree, is consistent with this literature and can be a pre-declared feature-block ablation. Do not silently replace the LightGBM committee with an LMM as the only predictor.

**D. Pair-level primary inference, with a secondary random-effects summary.** Keep the PLAN_v3 rule: the inferential unit is the organism–drug pair. As a **secondary** summary only, a random-effects mean of the pair-level nAUPRC-AULC contrasts is reasonable. This is ordinary meta-analytic practice, not a novelty claim, and no extra paper is cited for it. Do not pool raw AUPRC across pairs with different prevalence.

### 2.2 Not worth adopting as a primary mechanism

**Label-shift correction (BBSE / EM prior adjustment) as the target refit.** Lipton, Wang, and Smola, “Detecting and Correcting for Label Shift with Black Box Predictors,” ICML 2018, arXiv:1802.03916 (read). BBSE estimates the target label marginal from a black-box confusion matrix under the assumption that `p(x|y)` is the same in source and target (label shift / anticausal factorisation). Lineage shift is a change in genomic background, so `p(x|y)` is expected to change. BBSE’s assumption is therefore not a safe default. Locked target weights *W* chosen on source pseudo-target simulations should stay primary. A BBSE or Saerens-style prior adjustment may appear only as a **named sensitivity check**, with the violated assumption stated. Do not estimate the prior from held-out target test labels.

### 2.3 Not adopted without a new, pre-declared experiment

Deep self-supervised embeddings from TypiClust/ProbCover were learned on images. No genomic SSL method was read and verified in this pass, so they are not adopted as default features. Hierarchical mixed-model **prediction** across drugs (sharing strength in the classifier, as opposed to the secondary meta-analysis in D) was not grounded in a paper read here and is left out of the confirmatory design.

## 3. Practical consequences for PLAN_v3

- K1 (AMRFinderPlus + assemblies): on the evidence in §1, the six confirmatory species–drug pairs can proceed, restricted to IDs with a current BV-BRC assembly, after a clade-pool recount. Drop *E. coli* `amoxicillin_clavulanate` as an AMRFinderPlus pair. Keep WHO catalogues for TB.
- Add a frozen first-round policy (A) and a frozen FSR conformal/abstention rule (B) to the protocol before any confirmatory run.
- Annotation wall time for ~14,500 unique assemblies is now the large one-off cost (see COMPUTE_PLATFORMS.md), not an unknown.
- Novelty language is unchanged in kind: partly novel as a **question and evaluation design**, not “first.” Closest prior work remains BASS-GWAS (locus mapping, not phenotype AL under lineage shift), active domain-adaptation methods (mostly vision), and genomic-selection design (CDmean). TypiClust, ProbCover, and CRC are additional close methods for pieces of the pipeline, not for the full AMR-under-lineage-shift task. K8 is still open.

## 4. File index for this check

- Assemblies: `/workspace/lineageguard/al_redesign/assemblies/`
- AMRFinderPlus timings: `/workspace/lineageguard/al_redesign/logs/amrfinder_timing/`
- Organism list: `/workspace/lineageguard/al_redesign/logs/amrfinder_organisms.txt`
- Assembly ID lists: `/workspace/lineageguard/al_redesign/data/assembly_ids/`
- Split-level assembly table: `/workspace/lineageguard/al_redesign/data/pair_assembly_availability_splits.tsv`
- Scholar / Xplore retries: `/workspace/lineageguard/al_redesign/lit/audit/gs_retry_2026-11-21.html`, `ieee_retry_2026-11-21.html`
