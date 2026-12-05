### 1. Overstated vs. Under-Credited Claims

* **Overstated — (a) "Pre-specified locked-model one-shot protocol":** Calling this "partly novel" will irritate reviewers. You never executed the external test (halted at Bridge 2), and your protocol lived in a private git repository with pre-freeze development runs and a pipeline amendment (A47) committed one minute before Bridge 2. That is commendable internal research hygiene, not methodological novelty.
* **Overstated — (b) "Lineage-aware ETH split":** A post-hoc Fitch-parsimony split + worst-lineage quantile threshold cannot be claimed as a methodological contribution when the frozen Fitch mask flagged only `N345K` and missed `S266R` (9 parsimony origins, driving 163 of 366 Lineage 2 false rescues).
* **Under-credited — (c) & (e) Citable empirical contributions you dismiss as "not novel":**
1. **Mechanistic decomposition of LOLO rescue failure (c):** Proving that machine learning (ML) "rescue" of WHO catalogue-negative ethionamide (ETH) isolates fails an Intersection-Union Test (IUT) under Leave-One-Lineage-Out (LOLO) evaluation because uncatalogued clade-restricted `ethA` alleles (`S266R`, `N345K`, `A381P`, `P334A`) act as proxy lineage markers is your strongest finding.
2. **Interaction of ENA coordinate-sorted FASTQ streaming with variant filters (e):** While Kulma et al. (2026, *Zenodo* preprint; confidence: Medium, user-supplied preprint) noted non-random read order in aligned ENA submissions, quantifying how 60x-capped streaming drops target breadth to 47–77% and interacts with fraction-of-supporting-reads (`FRS` at 0.9) to erase true indels (Bridge 1 vs. Bridge 2) is a concrete, citable bioinformatics audit.



### 2. Missing Prior Work for (a)–(e)

* **(a) Population-structure confounding in bacterial AMR ML:**
* *Hicks, Wheeler, Sánchez-Busó, Rakeman, Harris, & Grad, 2019, PLoS Computational Biology (Confidence: High):* Showed AMR ML sensitivity/specificity trade-offs are heavily distorted by lineage and phenotype distributions across cohorts.
* *Moradigaravand, Palm, Farewell, Mustonen, Warringer, & Parts, 2018, PLoS Computational Biology (Confidence: High):* Benchmark evaluating population structure versus pan-genome features in bacterial resistance prediction.


* **(b) MTBC lineage barcodes, homoplasy counting, and neutral `ethA` diversity:**
* *Coll, McNerney, Guerra-Assunção, et al. (Clark), 2014, Nature Communications (Confidence: High)* and *Napier, Campino, Merid, et al. (Clark), 2020, Genome Medicine (Confidence: High):* Defined the 62-SNP and 90-SNP MTBC barcodes using $F_{ST}$ and phylogeny; reviewers will ask why you used ad-hoc Fitch parsimony instead of sublineage $F_{ST}$ or barcode correlation.
* *Manson, Cohen, Abeel, et al. (Earl), 2017, Nature Genetics (Confidence: High)* and *Coll, Phelan, Hill-Cawthorne, et al. (Clark), 2018, Nature Genetics (Confidence: High):* Established phylogenetic convergence/homoplasy testing alongside tree-aware GWAS in *M. tuberculosis*.
* *Brossier, Veziris, Truffot-Pernot, Jarlier, & Sougakoff, 2011, Antimicrobial Agents and Chemotherapy (Confidence: High):* Foundational clinical study characterizing extensive polymorphic variation in `ethA`, `ethR`, and `inhA`.


* **(c) WHO catalogue rules and rare-variant ML:**
* *Walker, Miotto, Köser, et al., 2022, The Lancet Microbe (Confidence: High):* The WHO MTBC mutation catalogue baseline.
* *Laurent, Phelan, Chindelevitch, Walker, Cirillo, et al. (Köser), 2025, Microbiology Spectrum (Confidence: High)* and *Hermans, Phelan, Sorrentino, et al. (Anthony), 2026, Microbiology Spectrum (Confidence: High):* Essential recent papers proving that evaluating or supplementing the WHO catalogue requires strict application of expert grading rules (loss-of-function, epistasis, edge cases).
* *Chen, Doddi, Royer, et al. (Farhat), 2019, EBioMedicine (Confidence: High)* and *Green, Yoon, Chen, et al. (Farhat), 2022, Nature Communications (Confidence: High):* Key deep/statistical models leveraging rare variants beyond standard catalogues.



### 3. Is "Pre-Specified" Defensible? Exact Wording

Do not use "pre-registered" or unqualified "pre-specified" in the title or abstract. Private git tags can be rewritten prior to publication, development runs preceded Freeze 1, and Amendment A47 was committed one minute before Bridge 2. Use this exact phrasing:

> *"We executed an internally locked, gate-audited evaluation using hash-versioned analysis plans committed prior to fold and bridge execution. Because commits resided in a private repository prior to submission and included documented pre-freeze development runs and a pre-bridge pipeline amendment (A47), we distinguish this internal auditing protocol from public pre-registration."*

### 4. Optimal 5-Page IEEE Structure

* **What to cut:** Compress Studies A–F into a single paragraph and one summary row in Table I (details in supplementary material). Cut speculative external-test claims. Keep Study H's `pyseer`/Firth (`FC4`) results to three sentences showing that genuine polygenic `ethA` signal exists (`beta` = 2.50, SE 0.14) even though out-of-lineage classification fails.
* **Section Outline:**
* **I. Introduction (0.75 p):** ETH catalogue sensitivity gap; why pooled cross-validation masks lineage confounding; paper contributions.
* **II. Gate-Audited Protocol & Cohort (1.0 p):** CRyPTIC v3.4.1 ETH data, WHO 2nd ed. Stage-1 baseline, LOLO split, IUT gate (`dSens` lower bound above +0.01, `dSpec` lower bound above -0.03), and Bridge QC gates (`G1`–`G5`).
* **III. Primary Finding: LOLO Rescue Collapse (1.25 p):** Study G results (`dSens` +0.070, `dSpec` -0.045), Lineage 2 false-rescue concentration (366/413, 163 from `S266R`), and one-paragraph summary of Studies A–F failure modes.
* **IV. Post-Hoc Homoplasy Split (Study H) & Streaming Genotyping Audit (1.25 p):** Why Fitch parsimony caught `N345K` but missed 9-origin `S266R`; `FC4` association versus classification threshold failure; Bridge 1 vs. Bridge 2 ENA coordinate-sorted FASTQ truncation and `G5` halt (98/105 vs. 98% threshold).
* **V. Discussion (0.75 p):** Why statistically significant association (`FC4`) fails diagnostic specificity under lineage shift; implications for hybrid catalogue+ML diagnostics.


* **Figures/Tables (Max 3):**
* **Table I:** Gated evaluation summary: Studies A–F (condensed), Study G (LOLO by lineage L2/L3/L4), and Study H.
* **Fig. 1:** Two-panel diagnostic: (A) Study G LOLO false-rescue breakdown by lineage and `ethA` allele; (B) Variant homoplasy count vs. susceptibility proportion showing why `S266R` evades parsimony filtering.
* **Table II:** Bridge 1 vs. Bridge 2 genotyping audit (`G1`–`G5`, coordinate-sorted breadth loss 47–77%, `FRS` indel dropout).



### 5. Proposed Titles

1. *Why Machine Learning Rescue of Catalogue-Negative Ethionamide Resistance Fails Across Mycobacterium tuberculosis Lineages: A Gate-Audited Study*
2. *Lineage Confounding and Bioinformatic Pitfalls in Out-of-Lineage Machine Learning Rescue for Tuberculosis Ethionamide Resistance*
3. *When Statistical Association Fails Diagnostic Specificity: A Gated Audit of Catalogue-Negative Ethionamide Resistance Prediction in Tuberculosis*

* **Recommendation:** **Pick Title 1.** It immediately tells the editor the pathogen, drug, clinical task, failure mechanism, and rigorous audit framing.

### 6. Top 5 Reviewer Attacks & Honest Answers

1. **"Every primary study (A–G) and Bridge 2 failed; why publish a collection of negative student experiments?"**
* *Answer:* In-sample and pooled CV studies report optimistic ETH rescue gains (+9.4pp sensitivity), encouraging clinical deployment. Our contribution is an empirical demonstration and allele-level mechanism showing why those gains collapse into false positives under unseen lineages.


2. **"Halting a 1,046-isolate external test over 98/105 (93.3% vs. 98% G5 bar) is self-defeating—just run the external test!"**
* *Answer:* Preserve the primary `G5` halt to honor the protocol, **but run and report the 1,046-isolate external test in the manuscript explicitly labeled as an unblinded post-hoc sensitivity analysis**. Refusing to show the external numbers looks evasive; showing both satisfies everyone.


3. **"Study H is post-hoc data dredging after seeing Study G, and its Fitch filter still missed `S266R`."**
* *Answer:* Concede upfront. Frame Study H strictly as a post-hoc stress test proving that even evolutionary homoplasy filtering fails when neutral sublineage alleles (`S266R`) exhibit multiple apparent tree origins.


4. **"Why build a custom 60x-capped bwa-mem streaming pipeline instead of using CRyPTIC's Clockwork/Minos (`Hunt et al., 2022, Nature Communications; confidence: High`)?"**
* *Answer:* State candidly that targeted streaming was designed to avoid downloading terabytes of full WGS FASTQs on undergraduate compute infrastructure, which exposed the undocumented ENA coordinate-sorted FASTQ truncation hazard.


5. **"You used the WHO 2nd edition catalogue when the 3rd edition (Oct 2026) is out, and the A47 commit / crash rerun looks suspicious."**
* *Answer:* Note that locks predated the 30 Oct 2026 release, add a two-sentence check verifying how `S266R`, `N345K`, `A381P`, and `P334A` are graded in the 3rd edition, and publish the exact input/code SHA-256 hashes proving the quoting bug crashed before any metric computation.