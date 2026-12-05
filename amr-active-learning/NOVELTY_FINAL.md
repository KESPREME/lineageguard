# Final novelty verdict — LineageGuard-AL (PLAN_v4)

Updated 21 Nov 2026 (IST) after the Neon (High) critique of PLAN_v3 (`NEON12_CROSSCHECK.md`) and the earlier PLAN_v2 critique. Earlier audit: `lit/NOVELTY_AUDIT_LOG.md` (15–17 Nov 2026). New metadata: Crossref and arXiv, 21 Nov 2026, recorded in `NEON12_CROSSCHECK.md` and `refs.bib`.

**Coverage limits (apply to every verdict):** Google Scholar and IEEE Xplore were blocked on 21 Nov 2026 and **not searched**. Semantic Scholar answered 1 of 16 queries in the earlier pass. Scopus/WoS not searched. Wu 2010 and Nashaat 2018 were read at abstract level only. Every "no prior found" means "not found in the sources we reached". Neon’s own search list is not a substitute for K8.

No AL result exists yet.

---

## 1. What changed versus the v2 and v3 verdicts

- **Active Domain Adaptation** is now treated as the closest *problem class*. PLAN_v2 cited CLUE but omitted the rest of ADA (AADA, TQS, EADA, S3VAADA, LAMDA, SDM, de Mathelin et al. 2022). These papers select a labelled target subset under distribution shift. They are almost all deep vision methods and were not found applied to isolate-level AMR phenotype prediction. CLUE is now a confirmatory baseline (H3).
- More genomic-selection design papers were verified (Rincent 2017; Akdemir 2015, 2021; Ou 2019; Fernández-González 2023; Chen 2024; Jin 2004). CDmean is now a confirmatory baseline.
- Neon asked to downgrade C3 to "not novel". We do **not** fully downgrade: the tools are standard, the catalogue-restricted, prediction-oriented use under bacterial lineage shift was still not found. Wording is tighter.
- C1 no longer uses the word "benchmark" unless 6–8 pairs actually run.
- C4 is slightly stronger because the primary catalogue is now a frozen external database, not a source-label screen.
- BASS-GWAS remains the closest AMR phenotyping method.

**Added after the Neon (High) review of PLAN_v3 (21 Nov 2026):**

- Two conformal-prediction AMR papers exist on *non-WGS* modalities: Corvelo Benz et al. 2025 (MALDI-TOF + knowledge graphs; *J. Comput. Biol.*, DOI 10.1177/15578666251396558, Crossref verified) and Inda-Díaz et al. 2026 (patient-level AST plus clinical data, combined with conformal prediction; *mBio* 17(2), DOI 10.1128/mbio.03431-25, Crossref and abstract verified). They are close as conformal AMR, not as WGS-to-AST active learning under lineage shift. Standard CRC is therefore not a novelty claim, and was already invalid as a formal guarantee on acquired, also-refitted labels.
- Feedback-shift and non-exchangeable conformal methods (Fannjiang et al. 2022; Farinhas et al., arXiv:2310.01262, ICLR 2024 per the arXiv comment; Barber et al. 2023; Tibshirani et al. 2019) and Farquhar, Gal and Rainforth 2021 (LURE; ICLR 2021 Spotlight per the arXiv comment) are comparators or caveats, not closer AMR phenotype-AL papers.
- Lees et al. 2020 (mBio, DOI 10.1128/mBio.01344-20) is a pangenome-regression paper cited for the tree-aware control; it is not an active-learning method. The “sequence reweighting” implementation is not locked until that text is read.
- Doolan 2026 is now verified as an unpublished BIROn working paper, not a peer-reviewed article (https://eprints.bbk.ac.uk/id/eprint/57934/, fetched 21 Nov 2026).
- Neon cited BAIT as arXiv:2106.15324. That identifier is Beck et al., a different paper. BAIT remains Ash et al., arXiv:2106.09675.
- Component verdicts are otherwise unchanged. Cold-start coverage, TypiClust/ProbCover, committee BALD, facility location, and random-effects summary are not novelty claims.

---

## 2. Closest papers (v4)

| # | Paper (status) | Method | Data | Evaluation | How PLAN_v4 differs |
|---|---|---|---|---|---|
| 1 | Helekal et al. 2026, BASS-GWAS (bioRxiv, full text read) | Bayesian adaptive design, EIG over a lineage-adjusted whole-genome regression; batches of 4–20 | N. gonorrhoeae, 800 isolates/drug at 10% R | Recovery of known loci vs random | Locus mapping, not held-out-lineage *prediction*; no external catalogue; random is the only baseline |
| 2 | CLUE, Prabhu et al. 2021, ICCV (metadata verified) | Entropy-weighted clustering of target embeddings | Vision ADA benchmarks | Target accuracy under a label budget | Closest ADA *algorithm* we can port to PCoA+probabilities. No phylogeny, no AMR catalogue, no residualised design term |
| 3 | AADA Su et al. 2020; TQS Fu et al. 2021; EADA Xie et al. 2022; S3VAADA Rangwani et al. 2021; LAMDA Hwang et al. 2022; SDM Xie et al. 2022; de Mathelin et al. 2022 ICLR (metadata verified) | Deep / adversarial or discrepancy-based target query under domain shift | Office, VisDA, DomainNet and similar | Target accuracy | Same problem *shape* (source labels + target budget). Not bacterial genomes; not reproduced here (16-week, non-neural committee) |
| 4 | Rincent et al. 2012, 2017; Isidro et al. 2015; Akdemir et al. 2015, 2019, 2021; Fernández-González et al. 2023; Chen et al. 2024 (abstracts or metadata) | CDmean, D-/A-optimal, targeted training-set design under population structure | Plant and animal genomic selection | Prediction ability, one-shot | Static design, usually not an iterative AL loop, not AMR lineage shift. CDmean is a baseline |
| 5 | Wu, Walsh and Rosenfeld 2010, IEEE BIBE (abstract only) | Combinatorial filtering + AL for viral determinants | Viral protein data | Lab cost to identify determinants | Viral, determinant finding, not lineage-shift prediction |
| 6 | Nashaat et al. 2018, IEEE BigData (abstract only) | Data programming then AL | Industrial tabular data | Labelling cost | Rule+AL hybrid, no biology |
| 7 | Cheon et al. 2026 (abstract); Doolan 2026 (unpublished BIROn working paper, not peer reviewed) | Discordance analysis or a discordance typology | WGS AMR or a TB review | Post-hoc F1 or none | Discordance is not used as an iterative acquisition signal |
| 8 | BAIT (Ash et al. 2021, arXiv:2106.09675, not 2106.15324); SIMILAR (Kothawade et al. 2021); Causal-BALD; Tamkin et al. 2022 | Log-det / submodular / overlap-aware AL | Vision or tabular | AL curves | Ingredients of D and FL; no AMR catalogue + phylogeny instantiation found |
| 9 | Corvelo Benz et al. 2025, *J. Comput. Biol.* (Crossref verified) | Conformal prediction + knowledge graphs | MALDI-TOF spectra, not WGS | Coverage / detection reliability | Conformal AMR exists; not isolate-level WGS phenotype AL under lineage shift |
| 10 | Inda-Díaz et al. 2026, *mBio* 17(2) (Crossref and abstract verified) | Deep model on patient data and available AST results, combined with conformal prediction | 3 million AST results, 30 European countries (from the abstract) | Accuracy and major / very major error rates; uncertainty at the patient level | Same caveat as row 9: conformal AMR, not WGS-to-AST AL |

---

## 3. Per-claim verdicts (PLAN_v4 method)

### C1. Evaluation of AL for isolate-level AMR phenotype prediction under lineage shift
- **Verdict: Partly novel (application).** Unchanged class, tighter wording.
- **Defensible wording:** "In searches of PubMed, Europe PMC (including bioRxiv and medRxiv), arXiv, Crossref and OpenAlex (15–21 Nov 2026), we found no study that evaluates active learning for predicting isolate-level antimicrobial resistance phenotypes in held-out bacterial lineages. The closest AMR phenotyping method, BASS-GWAS (Helekal et al., 2026), uses Bayesian adaptive design to select isolates in order to map resistance loci, not to predict phenotypes in a new lineage. The closest problem class in machine learning is active domain adaptation (for example CLUE, TQS, AADA), developed and tested on vision benchmarks rather than bacterial genomes."
- **Do not say:** "first", "the first benchmark", "no one has applied AL to AMR", "novel ADA method".
- **Kills it:** a paper, including one found later in Google Scholar or IEEE Xplore, that evaluates AL or adaptive design for AMR phenotype *prediction* across lineages or clades; or a BASS-GWAS revision that adds that evaluation. Running fewer than 6 pairs also bars the word "benchmark".

### C2. Combining committee uncertainty, mechanism disagreement, genomic novelty and batch diversity
- **Verdict: Not novel as a method.** Unchanged.
- **Defensible wording:** "LICA combines established acquisition components (committee mutual information, catalogue–model disagreement, phylogenetic facility-location coverage)."
- **Kills it:** already not claimed.

### C3. Residualised D-optimal contrast term over catalogue-uncertain and unlisted variants
- **Verdict: Partly novel (narrow).** Not downgraded to "not novel", but no longer called the "strongest candidate novelty" without caveats.
- **Prior tools:** Ds-optimal design; BAIT; BASS-GWAS EIG with lineage effects; CDmean and other genomic-selection criteria; Maddison 2000 pairwise comparisons; Causal-BALD and Tamkin et al. 2022.
- **What remains ours, if A4 and B14 support it:** a deterministic, monotone-submodular log-det term on phylogenetically residualised, *catalogue-restricted* variant indicators, inside a prediction-oriented AL loop, judged on held-out-lineage predictive performance.
- **Defensible wording:** "We adapt lineage-adjusted optimal design, previously used for adaptive bacterial GWAS (Helekal et al., 2026) and for training-set optimisation in genomic selection (Rincent et al., 2012, 2017; Isidro et al., 2015), into a monotone-submodular batch term for prediction-oriented active learning, restricted to variants that a frozen resistance catalogue leaves uncertain or unlisted. We do not claim a new experimental-design criterion."
- **Do not say:** "first confounding-aware acquisition", "causal acquisition", "identifies causal variants", "novel D-optimal method".
- **Kills it (value):** K6 (A4 ≥ LICA); K7 (B14 ≥ LICA); mechanistic secondary shows D does not raise within-sub-clade discordant-pair acquisition.
- **Kills it (novelty):** a paper with a phylogenetically residualised log-det or D-optimal term inside an AL loop for genotype-to-phenotype *prediction*, especially if already restricted to uncertain AMR variants.

### C4. Three-state, frozen external catalogue prior (unlisted ≠ neutral) as an acquisition signal
- **Verdict: Partly novel (design).** Slightly firmer than in v2, because K is now AMRFinderPlus, not a source-label screen. Weakened if N is assigned without locus screening (PLAN_v4 forbids that).
- **Defensible wording:** "We use a version-frozen AMRFinderPlus catalogue as a three-state acquisition prior (resistance-associated, not associated, or uncertain-or-unlisted). Operational 'not associated' is assigned only after a pre-specified candidate-locus screen. Unlisted variants are never treated as neutral, and the prior does not encode target-lineage labels."
- **Kills it (novelty):** prior AL work that already uses graded resistance catalogues as acquisition priors. **Kills it (value):** A_cat and A1 show no difference.

### C5. Predictor–catalogue disagreement selection
- **Verdict: Not novel as a concept.** Unchanged.
- **Defensible wording:** "We weight acquisition by the disagreement between the learned predictor and a frozen catalogue-based prior."
- **Kills it:** already limited; value killed if A_cat ≥ LICA.

### C6. TB ethionamide arm
- **Verdict: Novel as a question; post hoc, demonstration only.** Unchanged.
- **Defensible wording:** "In a post hoc demonstration on CRyPTIC ethionamide data, we report how many target-lineage phenotypes each strategy needs to recover specificity among catalogue-negative L2 isolates."
- Never "validation".

### C7. Evaluation protocol
- Not a novelty claim. Wording: "pre-registered, with pair-level inference and strong baselines, including an ADA method (CLUE) and a genomic-selection design criterion (CDmean), following Munjal et al. (2022) and Lüth et al. (2023)."

---

## 4. Bottom line

The defensible contribution is a **pre-registered, pair-level evaluation of AL for AMR phenotype prediction under lineage shift**, plus **LICA** as a *narrow adaptation* of lineage-adjusted optimal design into that evaluation, with a frozen three-state catalogue prior. ADA and genomic-selection design are prior art for the problem shape and must be cited. Conformal AMR on non-WGS data is prior art for uncertainty, not for this acquisition loop. Nothing should be called "first" until Google Scholar and IEEE Xplore are searched (K8). LICA's method claim stands or falls on A4 and B14.

In the literature we searched, no paper was found that combines catalogue-disagreement acquisition, phylogenetic coverage, and residualised uncertain-variant D-optimal design for AMR phenotype prediction under lineage shift. That wording is a search report, not a “first” claim. Closest remains BASS-GWAS.

**Must cite:** BASS-GWAS; CLUE; AADA; TQS; EADA; S3VAADA; LAMDA; SDM; de Mathelin 2022; Rincent 2012 and 2017; Isidro 2015; Akdemir 2019; Yu 2025; Wu 2010; Earle 2016; BAIT (arXiv:2106.09675); Corvelo Benz 2025; Inda-Díaz 2026; Fannjiang 2022; Farinhas 2024; Lees 2020.
