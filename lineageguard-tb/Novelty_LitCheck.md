# LineageGuard-AMR: literature novelty check

**Date of this check:** 11 November 2026, Asia/Calcutta (IST).  
**Project:** LineageGuard-AMR (Nipun Gupta and Moksh Maheshwari; guide Dr. A Robert Singh).  
**Question:** which of the project's claimed or planned contributions are already in the literature, which are only partly covered, and which still look novel?  
**Standard:** truth only. No citation is invented. A source is marked **verified** only if a primary page, abstract, or full text was opened (this check, or an earlier project check on 10–11 November 2026 that is named below). Anything not opened is **unverified**. Search non-discovery is not proof that a paper does not exist. The project must not claim to be “first.”

Working notes and scraped pages for this check are in `litcheck_2026-11-11/`. This report supersedes informal novelty remarks in earlier panels for publication framing; it does not reopen Study A/B/C results or unseal held-out labels.

---

## 0. What is being judged

The project predicts *M. tuberculosis* drug resistance (RIF, INH, EMB and others) from WGS variants with penalised logistic regression, evaluated leave-one-lineage-out (L1–L4; L1 is descriptive). A frozen LLM editor proposes bounded weight multipliers. WHO-catalogue Group 1/2 variants and *ahpC* are protected. Planned Study D adds few-label target-lineage adaptation (*k* = 10–100 labels) with equal-information baselines, calibration-preserving acceptance (macro-Brier/ECE), and an edit-provenance audit.

The six claims below are the ones a paper would actually be tempted to make. Each later receives a verdict: **already done**, **partially done**, or **appears novel** (candidate gap only).

| ID | Claim |
|---|---|
| C1 | Leave-one-lineage-out (L1–L4) evaluation of a WGS TB resistance predictor, including a catalogue-informed penalised logistic regression. |
| C2 | A frozen LLM writes bounded post-fit weight multipliers for that predictor, with WHO Group 1/2 and *ahpC* protected. |
| C3 | Catalogue-constrained or knowledge-constrained modelling of TB resistance (WHO catalogues, CRyPTIC, TB-Profiler, Mykrobe, and similar). |
| C4 | Few-label (*k* = 10–100) target-lineage adaptation of a genomic resistance model, with equal-information baselines, calibration-preserving acceptance, and edit-provenance audit (Study D). |
| C5 | A pre-registered, gated evaluation framework (headroom veto, target-trained ceiling, equal-information comparators, sealed labels) for LLM-guided editing. |
| C6 | The empirical finding that a catalogue-based penalised LR already transfers across major lineages with little loss. |

---

## 1. Executive verdict

No individual ingredient is new. Leave-one-major-lineage-out TB evaluation, catalogue-constrained resistance prediction, LLMs used on the WHO mutation catalogue, LLM-guided feature or penalty design, post-hoc LLM correction, LLM-written weight editing in biology, and few-shot adaptation of TB resistance models all exist.

The only defensible remainder is a **narrow, empirical, evaluation contribution**:

> A pre-registered, leakage-audited test of whether a frozen, catalogue-constrained LLM coefficient editor improves a TB logistic model under sealed leave-one-lineage-out evaluation beyond equal-information deterministic editors and equal-label statistical adapters, while protecting established determinants and preserving calibration.

That combination was not found as an exact duplicate in this check. That is a candidate gap, not a proof of priority, and not a new general algorithm. It does not support a “first LLM weight editing in biology or genomics” claim, a “first few-shot TB AMR model” claim, or a clinical-utility claim.

Study A/B/C development work already showed little headroom for RIF and INH under the project's own gates. A publication should lead with an honest benchmark or a carefully controlled Study D, not with a promised “awesome score.”

---

## 2. Theme 1 — TB/AMR machine learning under lineage or population shift, and leave-lineage-out evaluation

**Verdict for C1: already done** as an evaluation design. LineageGuard can reuse and extend it; it cannot present LOLO TB evaluation, or L1–L4 holdouts, as a new benchmark.

### 2.1 Closest overlap: BIG-TB

**Tasmin, Mohanty, Kulkarni, Farhat and Green**, *BIG-TB: A benchmark for prediction and interpretability of sequence-based machine learning using Mycobacterium tuberculosis genomes*, bioRxiv preprint, posted 2 February 2026. DOI [10.64898/2026.01.30.702134](https://doi.org/10.64898/2026.01.30.702134). Opened: bioRxiv API abstract in this check; author page/abstract also opened in the 10 November novelty audit. Status: preprint; no later peer-reviewed version was verified here.

**Reported:** a curated set of more than 17,000 genomes with resistance phenotypes and canonical variants; two tasks (phenotype prediction and attribution to known resistance variants); DNA foundation models did not outperform the authors' best simple DNA baselines in the evaluated setting.

The **current official repository**, [github.com/SAGE-Lab-UMass/Big-TB-benchmark](https://github.com/SAGE-Lab-UMass/Big-TB-benchmark/), was opened on 11 November 2026. The README section “Lineage-Aware Robustness Evaluation” states, in so many words, that the project provides “a lineage-aware protein evaluation using leave-one-major-lineage-out splits,” with held-out test sets defined by top-level *M. tuberculosis* lineages 1–4. Training uses the remaining lineage-annotated isolates. The same repository documents Evo2 lineage-holdout training and evaluation scripts for `HELDOUT_LINEAGE=1, 2, 3, and 4`.

Repository-reported mean held-out-lineage AUCs (README table, not independently reproduced) include approximately:

- Rifampicin: lineage ~0.960–0.963 (original protein benchmark ~0.961–0.969)
- Isoniazid: lineage ~0.903–0.922 (original ~0.907–0.920)
- Ethambutol: lineage ~0.898–0.905 for CNN/regression

These figures are author-reported on a living README (latest opened commit dated 4 November 2026). They are not a journal version of record. They already show that, for RIF and INH, leave-one-major-lineage-out performance can stay very close to random-split performance. That is direct prior art for C1 and for C6.

### 2.2 Lineage-aware TB predictors (not necessarily LOLO)

**Billows, Phelan, Xia, Peng, Clark and Chang**, *Feature weighted models to address lineage dependency in drug-resistance prediction from Mycobacterium tuberculosis genome sequences*, *Bioinformatics*, 10 July 2023. DOI [10.1093/bioinformatics/btad428](https://doi.org/10.1093/bioinformatics/btad428), PMID 37428143. Full text opened 10 November 2026.

**Reported:** 18,396 MTBC isolates; stratification, feature selection and feature weighting (including `ranger` split-selection weights) to reduce lineage dependency, with comparable predictive performance. Lineage-specific models sometimes had greater sensitivity than a global model. This is prior art for lineage-aware *weighting*, not for LLM post-fit editing of logistic coefficients, and not a substitute for a sealed LOLO editor experiment.

Related later work from the same group, **Pruthi, Billows et al.**, *Scientific Reports*, 2024, DOI [10.1038/s41598-024-77947-w](https://doi.org/10.1038/s41598-024-77947-w), PMID 39511309, uses large-scale WGS and statistical/ML characterisation of resistance mutations. EuropePMC metadata were opened; the full text was not re-opened in this check.

**Hao, Wu, Peng, Zhou, Li and Zou**, *Whole-genome sequencing reveals lineage-associated drug resistance and enables machine learning-based prediction in Mycobacterium tuberculosis clinical isolates*, *Frontiers in Microbiology*, 21 July 2026. DOI [10.3389/fmicb.2026.1828991](https://doi.org/10.3389/fmicb.2026.1828991), PMID 42558575. Abstract and publisher page opened 11 November 2026.

**Reported:** 160 clinical isolates from Kashi, Xinjiang; catalogue-based mutation profiling; enrichment of MDR strains in Lineage 2; ML prediction of RIF, INH and streptomycin resistance. This supports the existence of lineage-associated resistance patterns. It is a small local cohort. The opened abstract does not describe leave-one-lineage-out evaluation.

**Yu, Wheeler and Barquist**, *Biased sampling driven by bacterial population structure confounds machine learning prediction of antimicrobial resistance*, *PLOS Biology*, 16 December 2025. DOI [10.1371/journal.pbio.3003539](https://doi.org/10.1371/journal.pbio.3003539). Full article opened 10 November 2026.

**Reported:** more than 24,000 genomes, five non-TB pathogens, 6,740 models, and engineered pathological sampling. Larger sample size did not remove extreme biases in those scenarios. The authors explicitly note that some lineage-predictive associations may reflect real biology. This is strong prior art for the *problem* of population-structure confounding, not a TB LOLO editor study, and not a licence to treat every lineage-associated feature as a removable shortcut.

**Kulkarni, Green, Mann et al.**, *Convolutional neural networks quantify antibiotic resistance in Mycobacterium tuberculosis with diagnostic-grade accuracy and predict treatment response*, *Nature Communications*, 24 April 2026 (version of record 30 June 2026). DOI [10.1038/s41467-026-72225-x](https://doi.org/10.1038/s41467-026-72225-x). Primary article opened 10 November 2026.

**Reported:** CNN MIC models using WHO-selected loci, amino-acid properties and lineage barcodes. Adding lineage improved cross-validated accuracy for several drugs, decreased it for a small/skewed pyrazinamide set, and did not significantly change RIF/INH accuracy. This is a direct warning against a strict “biology versus lineage” dichotomy. Cross-validation benefit is not the same as unseen-lineage generalisation.

### 2.3 Other TB ML papers checked (weaker overlap)

- **Pal and Mohanty**, *Machine learning-based approach for identification of new resistance associated mutations from whole genome sequences of Mycobacterium tuberculosis*, *Bioinformatics Advances*, 2025. DOI [10.1093/bioadv/vbaf050](https://doi.org/10.1093/bioadv/vbaf050), PMID 40125545. PubMed abstract opened. Independent CRyPTIC test set; SHAP; comparison with the WHO catalogue; discovery of candidate new markers. Not LOLO editing.
- **Thankamani, C L B and Doss**, *Machine learning-based analysis of drug resistance mutations in Mycobacterium tuberculosis*, *PLOS ONE*, 2026. DOI [10.1371/journal.pone.0352863](https://doi.org/10.1371/journal.pone.0352863), PMID 42430436. Metadata/search hit opened; full text not opened in this check.
- **Cen et al.**, *An explainable artificial intelligence framework reveals mutations associated with drug resistance in Mycobacterium tuberculosis*, *Biosafety and Health*, 2025. DOI [10.1016/j.bsheal.2025.11.001](https://doi.org/10.1016/j.bsheal.2025.11.001), PMID 41541062. Metadata opened; full text not opened.
- **Yurtseven et al.**, *Machine learning and phylogenetic analysis allow for predicting antibiotic resistance in M. tuberculosis*, *BMC Microbiology*, 2023. DOI [10.1186/s12866-023-03147-7](https://doi.org/10.1186/s12866-023-03147-7), PMID 38124060. PubMed record opened; this uses phylogeny as a predictive ingredient, not a sealed LOLO editor test.
- **Peng, Zhou, Li et al.**, *Algorithmic Determinants of Performance Heterogeneity in Whole-Genome Sequencing-Based Prediction of Drug Resistance in Mycobacterium tuberculosis: A Systematic Review and Meta-Analysis*, *Microorganisms*, 18 August 2026. DOI [10.3390/microorganisms14081824](https://doi.org/10.3390/microorganisms14081824), PMID 42655168. PubMed abstract opened. Pooled tool-level sensitivity 0.930 and specificity 0.962 for first-line drugs; the authors warn that tool-category differences cannot be treated as causal. Context for catalogue/ML/hybrid tools, not a competing editor.

A quoted web search for “leave-one-lineage-out” also surfaced a ResearchGate snippet of **Paganini et al.**, *Predicting clinical outcome of Escherichia coli O157:H7 infections using explainable machine learning*, *Microbial Genomics*, December 2025, DOI [10.1099/mgen.0.001591](https://doi.org/10.1099/mgen.0.001591), PMID 41406010. The opened PubMed abstract describes phylogeny-informed cross-validation, not TB, and not a resistance-phenotype editor. Whether the full paper uses a formal leave-one-lineage-out split is **unverified** (the PDF was not opened). It is not TB AMR prior art.

**PubMed search note:** a query on “leave-one-lineage-out” tuberculosis resistance returned only two hits, neither of which was a LOLO ML evaluation (one was paediatric WGS epidemiology). The phrase is rare in titles and abstracts. BIG-TB's README is still explicit. Absence from PubMed title search is not absence from the literature.

---

## 3. Theme 2 — LLM-guided or LLM-written weight or model editing

**Verdict for C2: partially done.** LLM-written or LLM-guided weight editing is now a recognised 2026 topic, including in biology. Catalogue-grounded LLMs already exist for the WHO TB mutation catalogue. What was not found is the exact LineageGuard operator: a frozen LLM proposing bounded, sign-safe, catalogue-protected coefficient multipliers on a fitted TB logistic model for sealed lineage transfer, tested against an equal-information deterministic editor.

### 3.1 Closest biological overlap: WeightLoop

**Li, Li, Zhao, Zhang, Zhang, Xu, Zang, Leung and Li**, *WeightLoop: Weight-Space Programming with Experimental Feedback*, arXiv:2611.07319, submitted 5 November 2026, 07:36:51 IST. [https://arxiv.org/abs/2611.07319](https://arxiv.org/abs/2611.07319), [HTML](https://arxiv.org/html/2611.07319v1), DOI [10.48550/arXiv.2611.07319](https://doi.org/10.48550/arXiv.2611.07319). Full HTML and PDF opened 10–11 November 2026. Preprint; peer review not established.

**Reported (author numbers, not reproduced):** a fixed LLM writes a reusable bounded editor; measured support outcomes then select persistent updates, with a no-op if validation does not improve. Biological experiments are offline replay of public cellular functional screens, not TB and not lineage shift. Neural readout weights, ridge coefficients and XGBoost leaves are edited. In the single-round neural experiment the process starts with 25 target labels and uses 75 more support labels. Edited mean ranking utility improved over the unchanged model in seven of eight endpoint–budget settings, and over random edits in all eight; it did not beat a full 100-label refit in most settings. One of eight settings was worse than identity.

**Implication:** a broad “first LLM weight editing in biology or genomics” claim is not tenable. WeightLoop is supervised adaptation with observed outcomes and a validation gate. It is *not* zero-label TB lineage transfer, and it is not catalogue-constrained. It is mandatory close prior art for any Study D write-up, because Study D also gives the editor a small labelled support set.

### 3.2 Other November 2026 weight-space programming papers

These were found in the arXiv API on 11 November 2026. Unless noted, only title, authors, date and identifier were verified from the API record; the full text was not opened in this check.

| Paper | Authors | arXiv / date | Opened? | Relevance |
|---|---|---|---|---|
| Sparks of Weight-Space Programming (blog, not arXiv) | Takehi, Teoh, Zhang, Khattab | Author page, 2 Nov 2026, [rikiyat.github.io/blog/weight-space-programming](https://rikiyat.github.io/blog/weight-space-programming/) | Full blog opened 10–11 Nov | Feasibility of raw-weight reading/writing; not biology |
| Weight-Space Programming of DNABERT-2 (blog) | Weimin Wu | 3 Nov 2026, [author page](https://weiminwu2000.github.io/blog/weight-space-programming-dnabert2.html) | Full note opened 11 Nov | Genomic language-model WSP with labelled sequences; not TB isolate AST |
| Exploring Weight-Space Programming | Hu, Tang, Li, Zhu, Feng, Zhang, Chen, Hu | 2611.09382, 6 Nov 2026 | Abstract and HTML opened 10–11 Nov | Heterogeneous gains, six of 16 trajectories are no-ops; not genomics |
| Can an LLM Actually Reason … or is it just memorization on steroids? | Ahmed | 2611.08070, 5 Nov 2026 | HTML opened 11 Nov | Audit of WSP; memorisation risk |
| SWEET: Mitigating Spurious Feature Reliance in LLM Reasoning via Weight Editing | Fu, Zhao, Korakakis, Ding, Szpruch, Zhang | 2611.10974, 7 Nov 2026 | Abstract opened 11 Nov | Training-free weight edits to suppress spurious reasoning features in LLMs, using 20 counterfactual pairs. Conceptually close to “shortcut suppression,” but the model being edited is an LLM reasoner, not a TB classifier, and the method is not catalogue-constrained AMR prediction |
| Weight-space programming for auditing clinical decision networks | Nusrat and Nusrat | 2611.05341, 3 Nov 2026 | API metadata only | Clinical-network WSP; not TB. Full claims unverified |
| Weight-Space Programming for Medical Imaging | Lindholz et al. | 2611.12066, 9 Nov 2026 | API metadata only | Medical imaging; not TB. Full claims unverified |
| Mixed Signals: Weight-Space Programming for EEG and ECG | Varam, Najafi, Atienza | 2611.13758, 10 Nov 2026 | API metadata only | Biosignals; not TB. Full claims unverified |
| Several other 3–10 Nov WSP preprints (robots, games, quantum circuits, policies, diffusion, physics) | various | see arXiv API log | metadata only | Shows a fast-moving methods wave, not TB prior art |

**Take-home:** by 11 November 2026, “LLM writes or edits weights” is no longer a rare idea. SWEET in particular is about suppressing spurious features by weight editing, which is conceptually adjacent. None of the opened or title-verified records is a catalogue-protected TB lineage-transfer editor.

### 3.3 Related but different LLM interventions

- **Zhong, Zhou and Mottin**, *Harnessing Large Language Models as Post-hoc Correctors* (LLMCorr), Findings of ACL, August 2024. DOI [10.18653/v1/2024.findings-acl.867](https://aclanthology.org/2024.findings-acl.867/). Proceedings record opened 10 November 2026. Training-free LLM *output* correction, including molecular tasks; not persistent weight editing; uses available labels or validation context.
- **Hakemi, Akhtar, Hassan and Mian**, *Single-weight Model Editing for Post-hoc Spurious Correlation Neutralization*, arXiv:2501.14182, 2025. v2 HTML opened 10 November 2026. Post-hoc shortcut intervention on a target model, but the localisation step fine-tunes an auxiliary copy. Not label-free in the sense the deck once implied, and not TB.
- **Lee, Yang et al.**, *Knowledge-Driven Feature Selection and Engineering for Genotype Data with Large Language Models* (FREEFORM), AMIA Joint Summits on Translational Science Proceedings 2025:250–259, 10 June 2025. [PMC12150712](https://pmc.ncbi.nlm.nih.gov/articles/PMC12150712/); preprint [arXiv:2410.01795](https://arxiv.org/abs/2410.01795). Reviewed text opened 10 November 2026. LLM feature selection/engineering on human genotype tasks, especially low-data settings. Not AMR lineage transfer, and not post-fit coefficient editing of a frozen TB model.
- **Jeong, Lipton and Ravikumar**, *LLM-Select: Feature Selection with Large Language Models*. arXiv:2407.02694, revised 17 April 2025. Abstract opened 11 November 2026. The opened arXiv comments field states: “Published in Transactions on Machine Learning Research (TMLR), April 2025.” The TMLR landing page itself was not opened, so the venue is verified only via that arXiv comment, not via the journal HTML. The method uses feature names and a task description, with no look at downstream training data. Pre-fit selection, not post-fit TB weight editing.
- **Zhang, Goto, Sagan et al.**, *LLM-Lasso: A Robust Framework for Domain-Informed Feature Selection and Regularization*, arXiv:2502.10648, 15 February 2025. arXiv/OpenAlex record opened; full text not re-opened in this check. LLM-informed penalties *before* fitting, not post-hoc edits of a frozen AMR model.
- **Capstick, Krishnan and Barnaghi**, *AutoElicit: Using Large Language Models for Expert Prior Elicitation in Predictive Modelling*, arXiv:2411.17284. arXiv record opened; full text not re-opened. Prior elicitation, not TB editor evaluation.
- **Maiwald, Jedryszek, Draye, Schölkopf, Morris and Crook**, *Decode-gLM*, bioRxiv, opened v3 posted 25 January 2026, DOI [10.1101/2025.10.31.685860](https://doi.org/10.1101/2025.10.31.685860). Abstract opened 10 November 2026. SAE interpretation, contamination audit and activation steering of genomic language models, including an aminoglycoside-resistance feature. Activation steering, not LLM editing of a TB phenotype predictor.

### 3.4 LLMs already used on TB or AMR knowledge (not weight editing)

- **Testagrose, Pandey, Serajian, Marini, Prosperi and Boucher**, *Leveraging large language models to predict antibiotic resistance in Mycobacterium tuberculosis* (LLMTB), *Bioinformatics* 41(Suppl 1):i40–i48, 15 July 2025. DOI [10.1093/bioinformatics/btaf232](https://doi.org/10.1093/bioinformatics/btaf232), PMC12261485. Full PMC text opened 10 November 2026. A trained transformer/BERT resistance predictor on CRyPTIC genomes. Direct TB/LLM prediction already exists. It is not a general-purpose LLM editing another predictor, and it is not a LOLO editor study.
- **Moreno-Molina, Suresh, Colman and Rodwell**, *Benchmarking generative AI tools for interpretation of the WHO TB mutation catalogue*, *BMC Digital Health* 4:8, published 9 February 2026. DOI [10.1186/s44247-025-00225-w](https://doi.org/10.1186/s44247-025-00225-w), PMID 41777857. Publisher page and PubMed abstract opened 11 November 2026. A preprint version appeared as *Facilitating User Interaction with the Tuberculosis Mutation Catalogue using AI Tools*, bioRxiv 25 April 2025, [10.1101/2025.04.25.650567](https://www.biorxiv.org/content/10.1101/2025.04.25.650567v1) (abstract page opened).

  **Reported:** four generative models (Gemini 2.5 Pro, ChatGPT 4.1, Perplexity AI, DeepSeek R1) were benchmarked on general questions, mutation retrieval, and application of catalogue grading rules to novel mutations. This is natural-language access to the WHO catalogue, not coefficient editing, and the authors state it is not a clinical usability trial. It is still direct prior art that “LLM + WHO TB catalogue” is already published.

- Other AMR/LLM papers (gene classification, knowledge graphs, phenotypic agents) remain relevant only at a distance: Yoo, Shin and Rosen, BioNLP 2025, DOI [10.18653/v1/2025.bionlp-1.21](https://aclanthology.org/2025.bionlp-1.21/); Yang et al., *npj Antimicrobials and Resistance*, 22 October 2026, DOI [10.1038/s44259-026-00287-4](https://doi.org/10.1038/s44259-026-00287-4); Giske et al., *Journal of Clinical Microbiology*, 17 October 2024, DOI [10.1128/jcm.00689-24](https://doi.org/10.1128/jcm.00689-24). These were opened or verified in the 10 November audit. None is isolate-level TB weight editing.

---

## 4. Theme 3 — Catalogue-constrained or knowledge-constrained TB resistance models

**Verdict for C3: already done.** Using WHO mutation catalogues, protecting established resistance variants, and combining catalogues with statistical or machine-learning models is standard practice. LineageGuard's protection of Group 1/2 and *ahpC*, and its rule that Group 3 and unlisted variants must not be treated as neutral, are sound design choices. They are not a new modelling paradigm.

### 4.1 The catalogues themselves

- **WHO**, *Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance*, 2nd ed., 15 November 2023 (corrigenda linked 17 January 2024). Official page opened 10 November 2026: [https://www.who.int/publications/i/item/9789240082410](https://www.who.int/publications/i/item/9789240082410). The opened page reports more than 52,000 isolates, 67 countries, 13 medicines and more than 30,000 variants. The accompanying spreadsheet was not re-audited in this check.
- **WHO**, *Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance, 3rd ed.*, 30 October 2026. Official page opened 11 November 2026: [https://www.who.int/publications/i/item/9789240124653](https://www.who.int/publications/i/item/9789240124653), ISBN 978-92-4-012465-3. **Verified wording:** the third edition draws on paired WGS and phenotypic DST from more than 71,000 clinical isolates from over 75 countries, with expanded evidence for newer and repurposed medicines (including bedaquiline, linezolid, delamanid, pretomanid and cycloserine), updated methods, and an enhanced interpretation framework. The page states that the Graded Mutation List must be applied together with the catalogue's additional grading rules, ideally through validated bioinformatics workflows. This matches the project's “additional grading rules” language. The PDF and graded-mutation spreadsheet were not re-parsed in this check; isolate-level overlaps with CRyPTIC were not independently resolved here.

The 2021 first edition was not re-opened in this check. It is treated as a known predecessor of the opened 2nd and 3rd editions, not as a freshly verified source.

### 4.2 Catalogue and tool-based predictors

Established rule or hybrid tools (TB-Profiler, Mykrobe, GenTB, and related catalogue engines) are the ordinary baseline for genomic TB DST. This check did not re-open the original TB-Profiler or Mykrobe method papers; their existence as catalogue-driven predictors is not in doubt, but those original citations are **not re-verified here** and should be pulled from the primary papers if cited in a manuscript.

Papers that *were* opened or abstract-verified and that already combine catalogues with ML or ensembles include:

- **Chen, Zhang, Liang et al.**, *Advantages of updated WHO mutation catalog combined with existing whole-genome sequencing-based approaches for Mycobacterium tuberculosis resistance prediction*, *Genome Medicine*, 26 March 2025. DOI [10.1186/s13073-025-01458-0](https://doi.org/10.1186/s13073-025-01458-0). Primary article opened 10 November 2026. Catalogue and WGS-tool comparison/ensemble, without an LLM editor.
- **Kulkarni et al.**, *Nature Communications*, 2026, already cited in §2.2: WHO-selected loci as model inputs.
- **Pal and Mohanty**, 2025, already cited: SHAP-recovered mutations compared with the WHO catalogue.
- **Peng et al.**, 2026 systematic review, already cited: rule-based, machine-learning and hybrid WGS tools all exist and are already used for first-line TB drugs.
- **Gröschel et al.**, *GenTB: A user-friendly genome-based predictor for tuberculosis resistance powered by machine learning*, *Genome Medicine*, 2021. DOI [10.1186/s13073-021-00953-4](https://doi.org/10.1186/s13073-021-00953-4), PMID 34461978. PubMed record opened in a related search; full text not re-opened in this check.
- **Serajian, Han and Boucher**, *Genomic Diagnostics for Drug-Resistant Mycobacterium tuberculosis: Computational Prediction of Antimicrobial Resistance*, bioRxiv, 25 May 2026. DOI [10.64898/2026.05.25.727578](https://doi.org/10.64898/2026.05.25.727578). bioRxiv API abstract opened. A survey of catalogue-based tools versus de novo machine learning. Confirms the two-class landscape the project sits in.
- **Serajian, Lotfollahi, Green, Smith, Marini, Prosperi and Boucher**, *Scalable machine learning improves resistance prediction and identifies novel determinants in Mycobacterium tuberculosis* (AURA), bioRxiv, 29 April 2026. DOI [10.64898/2026.04.25.720842](https://doi.org/10.64898/2026.04.25.720842). Abstract opened. De novo pangenome-scale ML on 12,185 isolates for 13 drugs, motivated in part by the limits of predefined catalogues.

CRyPTIC remains the main public genotype–phenotype resource. The 2022 compendium and the later v3.4.1 release (announcement 12 September 2026, Zenodo DOI [10.5281/zenodo.22128395](https://zenodo.org/records/22128395), opened 10 November 2026) include lineage and catalogue-derived prediction tables alongside measured phenotypes. Catalogue-derived columns must not silently replace measured labels, and catalogue contributor overlap can make absolute performance optimistic. That circularity is a limitation of LineageGuard's own cohort, already noted in the results chapter, not a novelty.

---

## 5. Theme 4 — Few-shot or few-label domain adaptation for genomic resistance prediction

**Verdict for C4: partially done.** Few-shot adaptation of TB resistance models already exists. The closest paper is MuseAMR (Liu et al., medRxiv, July 2026), which fine-tunes a deep multimodal model with small local or new-drug label sets. Few-shot meta-learning for AMR *gene/mechanism* classification also exists. What was not found is LineageGuard's planned Study D package: few-label *target-lineage* adaptation of a frozen, catalogue-protected logistic model by bounded post-fit edits, judged by calibration-preserving macro-Brier/ECE acceptance against equal-information statistical adapters, with an edit-provenance audit.

### 5.1 Closest overlap: MuseAMR

**Liu, Zhu, Wang, Li, Wang and Yang**, *Robust AI Framework for Comprehensive Tuberculosis Drug Resistance Profiling with Rapid Adaptability*, medRxiv preprint, posted 22 July 2026. DOI [10.64898/2026.07.20.26358475](https://doi.org/10.64898/2026.07.20.26358475), full text [https://www.medrxiv.org/content/10.64898/2026.07.20.26358475v1.full-text](https://www.medrxiv.org/content/10.64898/2026.07.20.26358475v1.full-text). Full text opened 11 November 2026. The page states that the article is a preprint and has not been peer-reviewed. No later journal version was found in this check.

**Reported:** MuseAMR is a multimodal, multi-label deep-learning framework trained on 10,886 isolates and externally validated on 18,334 isolates from six global regions. It predicts individual-drug and composite (MDR/pre-XDR) phenotypes, and is compared with WHO catalogue-based prediction. To address regional distribution shifts, the authors fine-tune with 10% or 50% of local samples (few-shot local recalibration). For emerging drugs (bedaquiline, delamanid, linezolid) they transfer the pretrained backbone using *k* = 5 or *k* = 20 resistant isolates, matched with susceptible isolates at a 1:5 ratio, and compare this with training from scratch. During regional fine-tuning, embedding, residual and gating layers were frozen; cross-attention and classifier layers remained trainable. The authors explicitly cite regional transportability and lineage dependency, including Billows 2023, as persistent barriers. They report F1/sensitivity-style gains; Brier and ECE were not the primary acceptance metrics in the opened text. Leave-one-lineage-out evaluation was not described.

**Why this matters:** a paper cannot say “few-shot adaptation of TB WGS resistance models has not been done.” MuseAMR already does few-shot adaptation, including at *k* = 5 and *k* = 20 resistant isolates, which sits inside Study D's planned *k* = 10–100 range. The remaining distinction is real but narrower:

- MuseAMR adapts a deep multimodal network by fine-tuning, mainly for *regional* shift and *new drugs*.
- Study D would adapt a frozen, interpretable, catalogue-protected logistic model by bounded coefficient edits, for *target-lineage* shift, against equal-information statistical adapters, with calibration-preserving acceptance and an edit audit.

If Study D is written up, MuseAMR must be cited and, if feasible, used or honestly contrasted as a comparator family (fine-tuning versus post-fit bounded edits).

### 5.2 Other few-shot or transfer AMR work

- **Nair, Saha, Satish, Sai, Srikanth and Das**, *Few-Shot Meta Learning for Antimicrobial Resistance Prediction from Genomic Sequences*, 2026 11th International Conference on Machine Learning Technologies (ICMLT), conference dates 20–22 May 2026. IEEE Xplore: [https://ieeexplore.ieee.org/document/11689419/](https://ieeexplore.ieee.org/document/11689419/). Abstract and author list opened 11 November 2026. The full PDF was not purchased and is **unverified** beyond the abstract.

  **Reported in the opened abstract:** few-shot classification of *novel AMR mechanisms* using k-mer Token-CNN encodings and several meta-learning families. MetaOptNet with a ridge classifier reached about 91% in a 3-way 3-shot setting. Cross-database adaptation from MEGARes to CARD and NDARO reached 95–96% for 5-shot adaptation. This is gene or mechanism classification across AMR databases, not isolate-level TB phenotype prediction, and not lineage hold-out of a catalogue-constrained LR.

- **Duroux, Meyer, Visonà and Beerenwinkel**, *Generalizable machine learning models for rapid antimicrobial resistance prediction in unseen health care settings*, *GigaScience*, 2026. DOI [10.1093/gigascience/giaf156](https://doi.org/10.1093/gigascience/giaf156), PMID 41553357. EuropePMC abstract opened 11 November 2026. The problem is generalisation of MALDI-TOF plus ML resistance models to unseen hospitals or time periods, not WGS TB lineage few-shot editing.

- **Wakhare, Sheikh, Mahale, Patil, Bhilegaonkar and Gulhane**, *AI-driven drug resistance profiling in tuberculosis patients: A transfer learning approach*, *Indian Journal of Tuberculosis*, December 2025 (epub 29 November 2025). DOI [10.1016/j.ijtb.2025.11.021](https://doi.org/10.1016/j.ijtb.2025.11.021), PMID 41402011. PubMed abstract opened. Transfer learning fuses CXR CNN features, genomic mutation encoders and clinical variables. It is not few-label lineage adaptation of a WGS logistic model.

- **WeightLoop** (§3.1) remains the closest *editing* analogue: 25 + 75 labelled outcomes, support-set validation, and an explicit no-op. It is not TB and not lineage shift.

No opened source combined all of: few labels from a held-out *M. tuberculosis* lineage, post-fit bounded edits of a catalogue-protected LR, equal-information statistical baselines, and macro-Brier/ECE acceptance with an edit-provenance audit. That package is the candidate Study D gap. It is an application and evaluation gap, not a new learning theory result.

---

## 6. Verdicts on the six claims

| ID | Claim | Verdict | Why | What a paper may still say |
|---|---|---|---|---|
| C1 | LOLO (L1–L4) evaluation of a WGS TB resistance predictor, including catalogue-informed penalised LR | **Already done** | BIG-TB's current repository already runs leave-one-major-lineage-out on lineages 1–4 and reports high RIF/INH AUCs. Billows already treats lineage dependency. Hao documents lineage-associated resistance without LOLO. Yu documents population-structure confounding more generally. | LineageGuard can say it *uses* a sealed, leakage-audited LOLO protocol on an interpretable LR, not that it introduces LOLO TB evaluation. |
| C2 | Frozen LLM writes bounded post-fit weight multipliers, with WHO Group 1/2 and *ahpC* protected | **Partially done** | WeightLoop already does LLM-written bounded persistent edits of biological predictors with labelled feedback. WSP, SWEET, LLMCorr, FREEFORM, LLM-Select, LLM-Lasso and Moreno-Molina cover neighbouring pieces (weight editing, output correction, feature priors, catalogue QA). No opened paper does this exact catalogue-protected TB coefficient editor under sealed LOLO. | Defend only the *combination and the controlled test*, never “first weight editing in biology/genomics.” |
| C3 | Catalogue- or knowledge-constrained TB resistance models | **Already done** | WHO catalogues (2023 and the opened 2026 3rd edition), TB/WGS tools, Chen 2025, Kulkarni 2026, Pal 2025 and Peng 2026 already instantiate this. | The project's protection rules and refusal to zero unlisted variants are good practice, not a new method class. |
| C4 | Few-label target-lineage adaptation (*k* = 10–100) with equal-information baselines, calibration-preserving acceptance, and edit-provenance audit | **Partially done** | MuseAMR already does few-shot TB resistance adaptation at *k* = 5 and 20 resistant isolates, plus regional fine-tuning. Nair et al. 2026 do few-shot AMR mechanism meta-learning. WeightLoop does labelled biological weight editing. The Study D *package* (lineage shift, frozen LR, bounded edits, equal-info statistical adapters, Brier/ECE gate, provenance audit) was not found as a duplicate. | Study D is the strongest planned incremental study, but only if MuseAMR and equal-label adapters are cited and compared, and only if the result (positive or null) comes from sealed data. |
| C5 | Pre-registered gated framework for LLM-guided editing (headroom veto, ceiling, equal-info comparators, sealed evaluation) | **Partially done** / modest candidate | Pre-registration, calibration checks, ablations and early stopping exist widely. This exact ordered gate set for a TB LLM editor was not found. The development run already used the gates to block false-positive claims. | Publishable as a methods/benchmark contribution if described modestly. Not a high-impact algorithmic novelty on its own. |
| C6 | Catalogue-based penalised LR already transfers across major lineages with little loss | **Already done** as a qualitative finding | BIG-TB's lineage-holdout AUCs for RIF and INH are already high and close to in-distribution figures. WHO 3rd edition reports strong Group 1+2 sensitivity by lineage (figures quoted in the protocol from the catalogue; the underlying tables were not re-extracted in this check). | A careful, calibration-aware, circularity-qualified measurement on this cohort can still be reported. It is not a new discovery that catalogue models are strong for RIF/INH. |

---

## 7. Defensible novelty claims (honest list)

These are the claims that still look defensible after this check. They are written so they can be pasted into a paper only after the corresponding experiment has actually been run on the pre-registered terms. None of them is a promise of a large score.

1. **Primary (evaluation, not a new algorithm).** We provide a pre-registered, leakage-audited, equal-information test of whether a frozen, catalogue-constrained LLM coefficient editor improves a penalised logistic TB-resistance model under sealed leave-one-lineage-out evaluation, relative to a deterministic editor given the same knowledge pack, while protecting WHO Group 1/2 variants and *ahpC* and preserving calibration.

2. **Study D, if run as specified.** We test few-label target-lineage adaptation (*k* in a pre-registered 10–100 range) of that frozen model by bounded post-fit edits, against equal-information statistical adapters (including warm-started ridge or logistic updates and recalibration) at the same label budget, and we accept an edit only if macro-Brier and calibration (for example ECE) stay within pre-specified margins. We audit edit provenance. We position this against MuseAMR-style fine-tuning and WeightLoop-style labelled editors, rather than claiming to introduce few-shot TB AMR adaptation.

3. **A gated reporting standard.** We use a pre-registered headroom veto, a target-trained ceiling, equal-information and random-edit controls, and a single sealed evaluation, so that small or selective development improvements cannot be presented as a positive LLM result. A null under these gates is a valid benchmark finding.

4. **A qualified robustness measurement, not a new method.** Within this internal cohort, and after stating WHO–CRyPTIC circularity, we quantify how much (or how little) transfer error remains once established catalogue determinants are protected. For RIF and INH this may mainly confirm what BIG-TB and the WHO catalogue already suggest. For a drug with demonstrated headroom it would be more informative.

**Claims that should not be made:**

- “First LLM-guided weight editing in biology, genomics, or AMR.”
- “First leave-one-lineage-out TB resistance benchmark.”
- “First catalogue-constrained TB resistance model.”
- “First few-shot or few-label genomic AMR or TB resistance model.”
- “The LLM discovered causal resistance mechanisms.”
- “Clinical validation,” “diagnostic-grade,” or WHO TPP compliance, unless an independent clinical evaluation exists (it does not).
- Any numerical improvement that has not been produced on sealed, pre-registered outer folds.
- A general claim that lineage signal is a harmful shortcut that should always be removed.

---

## 8. Suggested target venues

Venue choice should follow the evidence that is actually in hand. Study A/B/C development results, as already recorded in the project, are mostly nulls or “insufficient headroom” for RIF and INH. That is compatible with a careful methods or benchmark paper. It is not compatible with a high-impact “major accuracy gain” pitch.

**Best fit if the paper is an honest benchmark or a controlled editor evaluation (including a null):**

- *Bioinformatics*
- *Microbial Genomics*
- *npj Antimicrobials and Resistance*
- *PLOS Computational Biology*
- *BMC Genomics* or *BMC Bioinformatics*
- *Briefings in Bioinformatics* (especially if the gated protocol is the lead)
- *GigaScience* or *NAR Genomics and Bioinformatics*, if the emphasis is a reusable, audited benchmark and code

**Possible if Study D is completed as pre-registered, with real incremental value over MuseAMR-style fine-tuning and equal-label adapters, on a drug that has headroom:**

- *Genome Medicine*
- *mSystems*

That bar is high. MuseAMR already occupies the “few-shot TB resistance adaptation” narrative in preprint form.

**Workshops and preprints:** ISMB/ECCB, MLCB, or a methods workshop are appropriate for the protocol and for a first public preprint. A bioRxiv or medRxiv preprint should be posted before journal submission, and it should cite WeightLoop, MuseAMR, BIG-TB, Billows, Moreno-Molina, WHO 3rd edition, and the WSP papers.

**Not appropriate without substantially stronger, independently evaluated evidence:** *Nature*, *Nature Medicine*, *Cell*, *The Lancet* and similar clinical journals. There is no independent clinical evaluation, the endpoint is a research ECOFF phenotype, and the main first-line drugs currently show little editorial headroom.

A split is reasonable: a short benchmark/null report on the gated zero-label and ceiling results, and a separate Study D paper if that study is authorised and completed.

---

## 9. Verification ledger

“Opened” means a primary page, official HTML, repository README, abstract, or full text was retrieved and read for this check or in the named earlier project audit. It does not mean the result was reproduced.

| Source | Opened? | When / how |
|---|---|---|
| Tasmin et al., BIG-TB, bioRxiv 2026 | Yes, abstract | bioRxiv API, 11 Nov 2026; also 10 Nov audit |
| BIG-TB official README (lineage-holdout section and AUC table) | Yes | GitHub page scrape, 11 Nov 2026 |
| Billows et al., *Bioinformatics* 2023 | Yes, full text | 10 Nov 2026 audit (PMC) |
| Yu, Wheeler and Barquist, *PLOS Biology* 2025 | Yes, full article | 10 Nov 2026 audit |
| Kulkarni et al., *Nature Communications* 2026 | Yes, full article | 10 Nov 2026 audit |
| Hao et al., *Frontiers in Microbiology* 2026 | Yes, abstract and publisher page | 11 Nov 2026 |
| Chen et al., *Genome Medicine* 2025 | Yes, primary article | 10 Nov 2026 audit |
| Pal and Mohanty, *Bioinformatics Advances* 2025 | Yes, PubMed abstract | 11 Nov 2026 |
| Peng et al., *Microorganisms* 2026 | Yes, PubMed abstract | 11 Nov 2026 |
| WHO 2nd edition catalogue page | Yes | 10 Nov 2026 audit |
| WHO 3rd edition official page (30 Oct 2026; >71,000 isolates, >75 countries) | Yes | Official HTML, 11 Nov 2026 |
| WHO 3rd edition PDF and graded-mutation spreadsheet | No in this check | Unverified beyond the official landing page |
| CRyPTIC v3.4.1 Zenodo / announcement | Yes | 10 Nov 2026 audit |
| Li et al., WeightLoop, arXiv:2611.07319 | Yes, full HTML and PDF | 10–11 Nov 2026 |
| Takehi et al., Sparks WSP blog | Yes, full post | 10–11 Nov 2026 |
| Wu, DNABERT-2 WSP note | Yes, full note | 11 Nov 2026 |
| Hu et al., arXiv:2611.09382 | Yes, abstract and HTML | 10–11 Nov 2026 |
| Ahmed, arXiv:2611.08070 | Yes, HTML | 11 Nov 2026 |
| Fu et al., SWEET, arXiv:2611.10974 | Yes, abstract | 11 Nov 2026 |
| Other Nov 2026 WSP preprints listed in §3.2 | Metadata only (arXiv API) | Full texts unverified |
| Zhong et al., LLMCorr, Findings of ACL 2024 | Yes, proceedings record | 10 Nov 2026 audit |
| Lee, Yang et al., FREEFORM, AMIA 2025 | Yes, reviewed PMC text | 10 Nov 2026 audit |
| Jeong et al., LLM-Select, arXiv comments say TMLR April 2025 | Yes, arXiv abstract | 11 Nov 2026; TMLR HTML not opened |
| Zhang et al., LLM-Lasso, arXiv:2502.10648 | Record opened | Full text not re-opened, 11 Nov 2026 |
| Testagrose et al., LLMTB, *Bioinformatics* 2025 | Yes, full PMC text | 10 Nov 2026 audit |
| Moreno-Molina et al., *BMC Digital Health* 2026 | Yes, publisher page and PubMed abstract | 11 Nov 2026 |
| Liu et al., MuseAMR, medRxiv 2026 | Yes, full text | 11 Nov 2026 |
| Nair et al., ICMLT 2026 few-shot AMR | Yes, IEEE Xplore abstract and author list | 11 Nov 2026; full PDF not opened |
| Duroux et al., *GigaScience* 2026 | Yes, EuropePMC abstract | 11 Nov 2026 |
| Wakhare et al., *Indian J Tuberc* 2025 | Yes, PubMed abstract | 11 Nov 2026 |
| Serajian et al. survey and AURA preprints, 2026 | Yes, bioRxiv API abstracts | 11 Nov 2026 |
| Original TB-Profiler and Mykrobe method papers | Not re-opened | Do not treat those citations as freshly verified |
| Paganini et al. *Microbial Genomics* 2025 full PDF | No | LOLO wording remains unverified; abstract opened |
| Google Scholar database export; Semantic Scholar API; OpenReview HTML | Not obtained | Scholar used only via ordinary web search; Semantic Scholar was HTTP 429 on 10 Nov; OpenReview presented a browser check |

---

## 10. Search methods and limits

Searches were run on 11 November 2026 (IST) on arXiv (API), bioRxiv and medRxiv (API), PubMed (E-utilities), EuropePMC, OpenAlex (title filters; free-text OpenAlex search was too loose and was not relied on), Crossref (selected DOIs), official WHO and GitHub pages, and ordinary web/research search. This is not a systematic review and not an exhaustive Google Scholar export.

Representative queries included leave-one-lineage-out / leave-one-major-lineage-out / lineage-held-out tuberculosis; BIG-TB; Billows lineage weighting; WeightLoop and “weight-space programming”; LLM weight editing; LLM-Lasso, LLM-Select, FREEFORM, AutoElicit, LLMCorr; WHO mutation catalogue (including the 2026 3rd edition); TB-Profiler / Mykrobe / CRyPTIC; few-shot or domain-adaptation antimicrobial resistance or tuberculosis; MuseAMR / “rapid adaptability” TB; and “generative AI” WHO TB mutation catalogue.

Limits: some publisher pages block automated fetches; the IEEE full text was paywalled; the WHO 3rd edition PDF and mutation spreadsheet were not parsed; OpenReview and Semantic Scholar could not be used exhaustively; preprint servers and repositories change. A paper posted in an unindexed venue, a thesis, or a repository README that was not found could still exist. Therefore this report may support conservative framing. It may not support a priority or “first” sentence.

---

## 11. Practical implication for the project

The literature does not prevent publication. It does constrain what can be claimed, and it shows where a good score would have to come from.

- For RIF and INH, strong catalogue and LOLO baselines already exist (WHO 3rd edition; BIG-TB lineage-holdout AUCs). The project's own development gates found little editorial headroom. A paper on those drugs should expect to be a careful benchmark or a null, not a breakthrough accuracy story.
- The live incremental question is whether, on a drug or setting with demonstrated headroom, a catalogue-constrained post-fit editor (LLM or deterministic) beats equal-information alternatives under sealed LOLO, and whether few-label lineage adaptation (Study D) adds anything over ordinary statistical updates and over MuseAMR-style fine-tuning.
- Those results have to be earned on untouched held-out data. The literature review cannot create them.
