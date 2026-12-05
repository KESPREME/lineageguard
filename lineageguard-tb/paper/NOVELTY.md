# LineageGuard-AMR: novelty and literature check (Phase 1 of the IEEE paper)

Checked 15 Nov 2026 (IST) by Grok (research assistant). No AI is a paper author. Nobody was contacted. No sealed label was opened.

**Method.** Europe PMC REST searches (logs: `lit2/epmc1.txt`, `lit2/epmc2.txt`), web search, and full-text checks through Europe PMC (`lit2/ft_PMC*.xml`). Every reference was checked against Crossref, DataCite, arXiv, Zenodo or the WHO page this session (`lit2/bib_log.tsv`, `lit2/xref*.jsonl`). Our own numbers are in `FACTS.md`.

**Limits.** This was a targeted search, not a systematic review. Google Scholar was not queried directly. Journal sites (BMC, MDPI) blocked direct fetches, so full text came from Europe PMC. "No prior work found" means none in what we searched. It does not mean none exists. The Argon review has not been done yet; the prompt is `/workspace/gemini_ask/prompt9.txt`.

---

## 0. Two framing facts that limit every claim

1. **"Pre-registered" needs a qualifier.** Our plans were pre-specified as git-tagged, hash-locked files in a private repo (for example `studyG-plan` fce8a199, `studyH-plan`/A45). They were not deposited in a public registry: the registry choice is still unset (`Results_Chapter.md` §1.2). Protocol v2 is still a draft, Freeze 1 final and guide sign-off are pending, and amendment A18 records dev runs made before Freeze 1. Safe wording: "internally pre-specified, hash-locked analysis plans with a public amendment log". Do not write "registered" or "pre-registered" without that qualifier.
2. **Nothing was externally validated.** Study H's external test was never run, because bridge 2 failed G5. Study H's design was chosen after we had seen CRyPTIC ETH labels (`StudyH_Plan_v1.md` §0). Every CRyPTIC ETH number is post-hoc or development-only.

---

## 1. Verdict table

| # | Candidate claim | Verdict | Closest prior work (verified) | What is actually ours |
|---|---|---|---|---|
| a | Pre-registered, locked-model, one-shot external-validation protocol for TB AMR ML | **Partly novel** (the concept is not new; we found no TB-AMR-ML instance) | Gallitto et al. 2025, *GigaScience* ("registered models"); Hofman et al. 2023, arXiv (pre-registration for predictive modelling); Kleppe et al. 2023, *Nat Mach Intell* (predefined validation protocols); TRIPOD+AI 2024; PROBAST+AI 2025. TB evaluations exist but are not pre-registered model tests: Hall & Coin 2022 (independent dataset), CRyPTIC 2024 (external set of 15,239), TB-Bench 2026 (external 1,199), BIG-TB 2026 (lineage-informed split). SMARTT 2022 is a registered WGS-guided treatment trial, not an ML-model validation | Gated, hash-locked plans with one-shot stopping rules, applied end to end, with every failure reported (A/B vetoes, C G0, D equivalence, F, G G1, bridge 1, bridge 2 G5). Europe PMC found 0 hits for TB + resistance + machine learning + (preregistered OR pre-registered OR preregistration) in abstracts (`epmc2.txt`) |
| b | Lineage-aware / lineage-split decision rule for ethionamide (ethA etc.) | **Partly novel as a method combination; not novel as biology; unvalidated** | Merker et al. 2020, *Genome Med*: MIC-tested ethA M1R, S266R and G413D, and only M1R tested resistant (to PTO) (full text, PMC7060619). Maitre et al. 2022, *Microorganisms*: ethA G124D, S266R and 768_del_g are phylogenetic SNPs "with no impact on ETH susceptibility" (full text, PMC9316172). Billows et al. 2023 (lineage-weighted and lineage-specific RF models). Kulkarni et al. 2026 (lineage given as a CNN input). Farhat et al. 2013 (phylogenetic convergence). Oppong et al. 2019 (lineage-specific GWAS). Mahé et al. 2019 (tool performance varies by lineage) | A Fitch-parsimony clade-restriction split of *uncatalogued* ethA non-synonymous alleles inside a catalogue-rescue score, plus a worst-lineage τ (max of lineage 0.99 quantiles). **Caveat:** the frozen Fitch rule flags only N345K. S266R, the largest L2 false-rescue source (163 of 366), has 9 inferred origins, so it stays in the convergent term (`lock.json`; Part1 A2–A3). The split therefore does not remove the main known L2 marker |
| c | Two-stage catalogue + ML "rescue" of catalogue-negative isolates, and its cross-lineage specificity failure | **Architecture not novel; the pre-specified LOLO negative result is partly novel** | Mahé et al. 2019 (ML on catalogue-detected markers beats the tools for several drugs). Kulkarni et al. 2025, *Nat Commun* (regression catalogue vs SOLO: ETH +9.4 pp sensitivity, −3.7 pp specificity; the authors say the metrics are in-sample and optimistic). Chen et al. 2025 (WHO catalogue + tool ensemble). Saliba et al. 2025 (GAM + ML; ETH specificity falls slightly). CRyPTIC 2024 (k-mer MIC; ETH sensitivity < 90% and specificity < 95% on the external set). GenTB 2021; Chen 2019 (rare variants). Yu et al. 2025 (population-structured sampling confounds AMR ML) | Study G: pre-specified IUT under leave-one-lineage-out. The sensitivity gain held (Δsens +0.070 [0.038, 0.130]) but specificity did not (Δspec −0.045 [−0.085, −0.031]). One fold drove the failure (L2: 366 of 413 false rescues), and that fold's false rescues trace to clade-marker ethA alleles absent from the source lineages. We found no TB paper reporting rule-negative rescue under LOLO with this failure decomposition. The mechanism (phylogenetic SNPs cause false positives) is already known (Merker 2020, Maitre 2022) |
| d | Lineage-confounding check with pyseer LMM + Firth logit on PCs for TB AMR features | **Not novel** (standard methods; already used in TB) | Lees et al. 2018 (pyseer). Libiseller-Egger et al. 2020, *PLoS Comput Biol* (FaST-LMM via pyseer on TB resistance). CRyPTIC 2022 GWAS (LMMs on 10,228 genomes). Farhat et al. 2019 (LMM burden GWAS). Earle et al. 2016 (lineage effects). Lai & Ioerger 2020. Firth 1993; Price et al. 2006 (PCA) | Using both models as a pre-specified *gate* before external testing (FC4) is good practice, not a contribution. FC4 is post-hoc-informed. It shows association after structure adjustment, not causation and not transfer |
| e | Streamed/capped targeted read genotyping that reproduces CRyPTIC calls | **Not novel as a method; a small engineering note at most** | CRyPTIC clockwork/Minos (Hunt et al. 2022, *Genome Biol*); TB-Profiler (Coll 2015, Phelan 2019); Mykrobe (Bradley 2015, Hunt 2019); rasusa random subsampling (Hall 2022); GenTB 2021 (depth effects on sensitivity). **Kulma 2026 (Zenodo preprint)** reports that the first reads of archive FASTQs from aligned submissions are not a random sample, which is our bridge-1 failure mode, in human data | TB-specific evidence: 3 of 100 bridge-1 runs were genome-ordered, and capping their first reads cut breadth to 47–77%. A cheap order check fixed that in-sample. On bridge 2, concordance was high on QC-passing isolates (G1 1,633/1,640; G2 144/145; G3 98/98; G4 15/15), **but the gate failed on G5 (98/105)**. Do not call the pipeline "validated" |

Summary: 0 claims are clearly novel, 3 are partly novel (a, b, c) and 2 are not novel (d, e). The strongest honest contribution is **a pre-specified, gated evaluation that reported its negative results**, with **c** as the main empirical finding.

---

## 2. Closest prior work, per claim (what each one did and did not do)

**a. Pre-specified evaluation**
- Gallitto et al. 2025 propose depositing the finalised model before external validation, and note that pre-registered external validation is "sparse" in predictive modelling (fetched passage, PMC12077397). That is the general idea behind our A45 lock.
- Hofman et al. 2023 give a two-phase pre-registration template for predictive modelling.
- Kleppe et al. 2023 call for predefined validation protocols, including a declaration of any prior look at the external cohorts.
- None of these is about TB AMR. The TB evaluations we found (Hall & Coin 2022; CRyPTIC 2024; TB-Bench 2026; BIG-TB 2026; Mahé 2019) all use independent or lineage-split data, but none reports a locked model, hashed predictions and a one-shot stopping rule.
- Our weakness: the registry is internal. Bridge 2 stopped the external test, so the "one-shot external validation" was specified but never executed.

**b. Lineage-aware rule for ETH**
- That ethA S266R and similar alleles are lineage markers rather than resistance determinants is already published (Merker 2020; Maitre 2022). We must cite both and must not present the L2 clade-marker finding as a discovery.
- Lineage-aware ML for TB resistance is also published (Billows 2023; Kulkarni 2026; Oppong 2019).
- What we found nothing on: a label-free, parsimony-based clade-restriction split *inside* a catalogue-rescue model with a worst-lineage threshold. This is narrow, it was designed post-hoc, and it is untested externally.

**c. Catalogue + ML rescue**
- Augmenting catalogue calls with ML or regression is established (Mahé 2019; Kulkarni 2025; Chen 2025; Saliba 2025).
- Kulkarni 2025's ETH trade-off (+9.4 pp sensitivity, −3.7 pp specificity) is the published anchor that our −0.03 margin came from.
- Our new piece is the evaluation design: a rescue restricted to catalogue-negatives, tested by intersection-union under leave-one-lineage-out with site-cluster bootstrap. The failure was pinned to one target lineage and to source-absent clade alleles. Yu 2025 shows the same general confounding in other species.

**d. Structure adjustment**
- pyseer LMM, LMM-based TB GWAS and Firth/PC adjustment are all standard. Report FC4 as a robustness check.

**e. Genotyping**
- CRyPTIC's own pipeline is clockwork with Minos adjudication. Our Study H plan originally named clockwork as the primary genotyper (`StudyH_Plan_v1.md` line 155); the streamed bwa-mem/bcftools pipeline came in through later amendments. A reviewer will ask why we did not use clockwork.
- Kulma 2026 anticipates the read-order pitfall. Cite it, and frame our order check as applying a known safeguard.

---

## 3. Recommended safe phrasing

- "We report a pre-specified, hash-locked, gated evaluation of catalogue-plus-ML rescue for ethionamide resistance across *M. tuberculosis* lineages, including all failed gates."
- "Under leave-one-lineage-out evaluation on CRyPTIC, the rescue stage increased pooled sensitivity (Δsens +0.070, 95% CI 0.038–0.130) but failed the pre-specified specificity margin (Δspec −0.045, 95% CI −0.085 to −0.031). The failure was concentrated in the lineage 2 target fold."
- "Most lineage 2 false rescues carried ethA alleles that mark sublineages, consistent with earlier reports that ethA S266R is a phylogenetic marker [Merker 2020; Maitre 2022]."
- "After structure adjustment (pyseer LMM; Firth logit with 20 genotype PCs), uncatalogued convergent ethA non-synonymous variation remained associated with ethionamide resistance in rule-negative isolates. This is an association in post-hoc-informed development data."
- "A streamed, depth-capped targeted genotyping pipeline reproduced CRyPTIC variant calls at 99.6% overall and 99.3% in five ETH genes on QC-passing isolates of an unseen bridge set. The pre-specified QC-pass gate failed (93.3% vs 98%), so the planned external evaluation was not run and Study H is reported as exploratory."
- "Plans were pre-specified in a version-controlled repository; they were not deposited in a public registry."

## 4. Claims to avoid

- "First pre-registered…" or "first lineage-aware…" claims: not supported. The concept exists, the search was targeted, and our registry was not public.
- "Externally validated", "clinically validated", or "generalises to new populations".
- "The split rule fixes lineage 2 false positives." The Fitch mask flags only N345K and S266R stays in.
- "Discovered lineage-specific ethA markers." These are already published.
- "FC4 shows the signal is not lineage confounding" or "…shows these variants cause resistance". It shows association after adjustment, on post-hoc data.
- "The pipeline is validated." Bridge 2 failed G5, and bridge 1 failed G2.
- "Outperforms the WHO catalogue." Study F's primary failed, and Study G's G1 failed.
- Any use of the pre-audit Study F numbers (ΔAUROC +0.042, Δsens −0.079).
- Using WHO 2nd-edition grading without saying that the 3rd edition was published on 30 Oct 2026 and was not used.
- Calling the G5 threshold "too strict" as a reason to discount the failure. We may say it was set without a pilot estimate of the QC-failure rate, but the verdict stands.

---

## 5. Uncertain or still open

- Google Scholar was not searched, and IEEE Xplore was not searched separately. A TB-AMR paper with a public pre-registration could exist in venues outside Europe PMC.
- TB-Bench 2026 and BIG-TB 2026 are preprints. We have their abstracts and have not checked their full methods for any pre-specified protocol.
- Study F confidence intervals and the Study E/E2 numbers have not been re-read from repo outputs (see `FACTS.md` §6).
- A47 timing: repo commit 06891766 ("Record Study H amendment A47 before bridge 2") is stamped 2026-11-14T19:09:32Z = 15 Nov 00:39:32 IST. The bridge-2 batch finished at 16:20:06 IST after 56,388 s of wall time, so it started at about 00:40 IST (derived). The commit therefore came about 1 minute before the run. We did not diff the committed file against the box draft.
- The verdicts await Argon's critique (prompt9).

## 6. Key references (all verified; keys are in `refs.bib`)

WHO catalogue 1st ed. 2021 (`who2021catalogue`), 2nd ed. 2023 (`who2023catalogue`) and 3rd ed. 2026 (`who2026catalogue3`); Walker 2022 (`walker2022who`); CRyPTIC 2022 compendium and GWAS (`cryptic2022compendium`, `cryptic2022gwas`); CRyPTIC 2018 NEJM; CRyPTIC 2024 k-mer; Hall & Coin 2022; TB-Profiler (`coll2015tbprofiler`, `phelan2019tbprofiler`); Mykrobe (`bradley2015mykrobe`, `hunt2019mykrobe`); Mahé 2019; GenTB 2021; Kouchaki 2019; Chen 2019; Green 2022; Kuang 2022; Kulkarni 2025 and 2026; Chen 2025; Saliba 2025; Billows 2023; Yu 2025; BIG-TB 2026; TB-Bench 2026; Peng 2026; Merker 2020; Maitre 2022; Oppong 2019; Farhat 2013, 2016 and 2019; Coll 2018; Libiseller-Egger 2020; Lai 2020; Lees 2018 (pyseer); Earle 2016; Lippert 2011; Firth 1993; Price 2006; Fitch 1971; FastTree 2 (Price 2010); Coll 2014 barcode; Minos (Hunt 2022); rasusa (Hall 2022); BWA-MEM (Li 2013); SAMtools/BCFtools (Danecek 2021); TRIPOD+AI; PROBAST+AI; Kleppe 2023; Gallitto 2025; Hofman 2023; Kulma 2026; SMARTT 2022.
