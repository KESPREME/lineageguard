# USER PROPOSAL (verbatim text from parent conversation message t59u, 2026-11-15)
# Image/favicon links stripped. Message was truncated by the chat at section 6.

# LineageGuard-AMR: research redesign for a stronger publication opportunity

Literature assessed through October 27, 2026 · Two-student team · 16 weeks · Public genomic data · Colab/Kaggle-compatible compute

My recommendation is to **keep LineageGuard-AMR, but change its core research contribution from building a better resistance classifier to learning which bacterial isolates should be tested next**.

I reviewed the main classes of AI models used for antimicrobial-resistance prediction, including classical machine learning, genome-specific features, DNA foundation models, graph neural networks, meta-learning, uncertainty estimation, mechanistic models and active learning. The main conclusion is that a less-common neural-network architecture is not necessarily a better scientific contribution. The stronger opportunity is to solve a specific biological and data-efficiency problem using rigorous experiments.

Recommended research direction

# LineageGuard-AMR
**Phylogeny- and Mechanism-Aware Batch Active Learning for Label-Efficient Antimicrobial Resistance Prediction Under Lineage Shift**

The central research question: When an AMR prediction model encounters a previously unseen bacterial lineage, can it select the most informative bacterial isolates for laboratory susceptibility testing, so that its predictions improve with fewer labelled examples?

The proposed contribution: An active-learning strategy that jointly considers predictive uncertainty, disagreement with known resistance mechanisms, and evolutionary diversity when selecting the next batch of isolates to label.

## 1. What the latest literature tells us

**Finding 1 — Population-structure bias is already established.** Yu, Wheeler and Barquist's December 2025 *PLOS Biology* paper analysed more than 24,000 genomes from five bacterial pathogens and resistance phenotypes covering 27 antibiotics. It demonstrated that biased sampling and phylogenetic structure can severely undermine predictive performance, even with larger training datasets. The authors released data, code and intermediate results. **Implication:** Do not claim novelty for lineage-aware evaluation alone.

**Finding 2 — Graph neural networks are no longer an obvious gap.** The 2026 *Nature Communications* paper AMR-GNN (https://doi.org/10.1038/s41467-026-69934-8) already integrates multiple genomic representations using graph neural networks, with validation spanning multiple pathogens. **Implication:** A new GNN architecture is not my recommended contribution for this two-person project.

**Finding 3 — Meta-learning and DNA Transformers are already being applied to AMR.** A 2026 IEEE conference paper, Few-Shot Meta Learning for Antimicrobial Resistance Prediction from Genomic Sequences (https://ieeexplore.ieee.org/abstract/document/11689419/), evaluates multiple meta-learning methods for limited-label AMR prediction. Another recent study evaluates DNABERT-2 for gentamicin-resistance prediction in *Klebsiella pneumoniae*. **Implication:** Simply replacing LightGBM with a DNA Transformer or a meta-learning algorithm would be a weak novelty claim.

**Finding 4 — Mechanistic AMR modelling has advanced substantially.** A July 2026 *Briefings in Bioinformatics* paper analysed genotype–phenotype discordance across 20,296 bacterial genomes, incorporating resistance determinants, regulatory features, chromosomal mutations and phylogeny-blocked validation. **Implication:** Mechanism-aware features are useful, but they cannot be presented as novel on their own.

A further important result is the 2026 ALPAR automated AMR learning pipeline (https://doi.org/10.1093/bioinformatics/btag545), which automates feature generation, model training and genomic interpretation. It won the 2024 CAMDA AMR prediction challenge and placed third in 2025. This means a new automated training pipeline alone is also insufficient.

These publications collectively support a different strategy: **research the efficiency of acquiring new susceptibility labels, rather than propose another predictor that only performs better on a fixed dataset**.

## 2. Comparison of relevant AI approaches

| Model or technique | What it does | Research assessment for LineageGuard-AMR |
|---|---|---|
| Rule-based AMR detection | Identifies established resistance genes and mutations | Essential biological baseline; insufficient as the new contribution |
| Elastic Net / logistic regression | Learns sparse genotype–phenotype relationships | Low-cost, interpretable baseline |
| Random Forest, XGBoost, LightGBM | Learns nonlinear patterns in genomic features | Strong primary classifiers; must be included |
| k-mers, unitigs, SNPs and pangenome features | Represent genetic variation in ML-ready form | Established representations; compare where data permit |
| CNNs and DNA Transformers | Learn patterns directly from sequences | Useful comparisons, but higher compute and considerable existing AMR literature |
| Graph neural networks | Model relationships among samples or genomic entities | Recent direct AMR work exists; not the preferred novelty route |
| Meta-learning | Adapts using a few labelled examples | Directly represented in 2026 AMR research |
| Bayesian uncertainty / conformal prediction | Quantifies uncertainty or provides set-valued predictions | Useful baselines, but uncertainty estimation alone is not novel |
| Causal or invariant learning | Attempts to separate transferable biological signals from confounding | Scientifically interesting, but stronger assumptions and more difficult validation |
| **Phylogeny-diverse active learning** | Selects the next samples to label under a limited budget | **Best fit when combined with a specific mechanism-aware acquisition objective and a rigorous shifted-distribution evaluation** |

Recent systematic reviews also emphasize that model quality, paired genotype–phenotype data, evaluation design and external validation are at least as important as architectural sophistication.

### Which less-common techniques are worth pursuing?
**Query-by-committee** — Train several different classifiers. Samples whose predicted resistance probabilities disagree are candidates for additional testing.
**Phylogeny-aware batch selection** — Select a diverse group of isolates rather than querying several genetically near-identical bacteria. A greedy k-center or facility-location objective can help implement this efficiently.
**Mechanism-disagreement acquisition** — Prioritize isolates for which the learned model disagrees with a separate predictor based on known resistance determinants. Such disagreements may reveal an unusual mechanism or a shortcut in the learned model.

The individual methods are established. My proposed contribution is their **joint use for batch selection under bacterial lineage shift**, evaluated against strong alternative acquisition strategies. The targeted literature search did not establish an exact published match for that complete setup. Its novelty remains provisional until a more systematic search verifies the closest active-learning and genomic AMR studies.

## 3. The exact project I recommend building

PROPOSED RESEARCH TITLE: **LineageGuard-AMR: Mechanism-Aware, Phylogenetically Diverse Active Learning for Genomic Antimicrobial Resistance Prediction**

**Hypothesis H1:** A combined selection strategy improves resistance-prediction performance more efficiently than random sampling when training data and newly encountered bacterial lineages differ.
**Hypothesis H2:** Disagreement between a learned predictor and a curated resistance-determinant model provides useful information beyond predictive uncertainty and genomic diversity alone.
**Hypothesis H3:** The benefit is reproducible across multiple organism–antibiotic combinations, rather than arising from one favourable dataset.

These hypotheses must be tested with held-out data. None should be presented as a result before the experiments are complete.

### Why this is biologically meaningful
Bacterial antimicrobial resistance can arise through different mechanisms: chromosomal mutations, acquired resistance genes, altered gene expression and other changes that depend on genomic context. A model may perform well in a familiar lineage but fail when a different lineage uses a different genetic route to produce the same resistance phenotype. This is a documented challenge in bacterial genomics.

When the model encounters unfamiliar bacteria, you have three sources of information:
- What the prediction models disagree about.
- How different each candidate genome is from the genomes already labelled.
- Whether a learned predictor and established resistance-determinant evidence point towards different resistance outcomes.

Our goal is to use those signals to decide **which bacterial isolate would be most valuable to test next**. This is a computational simulation of laboratory-label acquisition, not a claim that the project will immediately reduce real-world laboratory testing. Actual cost savings would require prospective validation.

## 4. Dataset and biological scope

### Primary dataset: published AMR population-structure benchmark
Use the 2025 PLOS Biology study and its released data (https://doi.org/10.1371/journal.pbio.3003539). It contains more than 24,000 bacterial genomes across five pathogens and phenotype data covering 27 antibiotics. The authors provide code and intermediate results through GitHub (https://github.com/BarquistLab/AMR_prediction) and Mendeley Data (https://doi.org/10.17632/zs2mbjv7dn.3).

The study includes *Escherichia coli*, *Klebsiella pneumoniae*, *Salmonella enterica*, *Staphylococcus aureus* and *Streptococcus pneumoniae*.

| Data component | Intended use |
|---|---|
| Whole-genome-derived SNP features | Represent chromosomal genetic variation |
| Pangenome gene-presence/absence features | Represent accessory genes |
| Measured susceptibility phenotypes | Supply the labels used to train and evaluate classifiers |
| Published clade definitions or core-genome phylogeny | Construct biologically meaningful group splits and diversity scores |
| Sample metadata | Detect duplicates, group isolates and audit data provenance |

### Which organism and antibiotic should we choose?
I recommend *E. coli–ciprofloxacin* as the initial candidate because it offers an established genotype–phenotype use case and is included in the published benchmark. The final choice must follow a pre-defined data audit, not whichever combination happens to produce the best score.

The primary task should meet these eligibility rules:
- At least 1,000 isolates with usable phenotype labels.
- Both susceptible and resistant classes sufficiently represented.
- Multiple suitable phylogenetic groups, with the label distribution checked within groups.
- Compatible genomic features and phenotype definitions.
- Sufficient information to construct a resistance-determinant baseline.

The benchmark's original analysis excluded organism–antibiotic combinations with fewer than 1,000 genomes and combinations in which one phenotype exceeded 80% of observations. These provide a reasonable starting filter.

Select two additional eligible organism–antibiotic pairs for confirmation of the findings. Freeze the selection before comparing the active-learning strategies.

### Resistance-determinant data
The mechanism-disagreement component needs a separate predictor based on known resistance genes or mutations. Use NCBI AMRFinderPlus or a compatible, curated determinant annotation where appropriate. AMRFinderPlus identifies supported AMR genes and mutations.

**Important feasibility gate:** check whether the published feature tables contain sufficient annotated genomic features to construct this predictor. If not, assess whether compatible genome assemblies can be obtained and annotated within the available compute budget. If the mechanism feature cannot be built reliably, revise the proposed contribution rather than manufacturing a disagreement score from incomplete data.

Do not substitute an unmeasured or missing determinant with a definitive susceptible label.

## 5. The complete technical architecture
- **Phase A — Initial training data:** Labelled genomes from selected source lineages, with measured antibiotic susceptibility
  - Learner A: Elastic Net logistic regression on genomic features
  - Learner B: LightGBM or XGBoost on genomic features
  - Learner C: Random Forest with appropriately regularized feature selection
  - Mechanistic reference: Curated resistance-determinant rules and supported mutations
- **Phase B — Unlabelled candidate genomes:** The genome features are available, but susceptibility labels are hidden from the acquisition algorithm
- **Phase C — Proposed acquisition strategy:** Model uncertainty + mechanistic disagreement + phylogenetic diversity
- **Phase D — Reveal selected labels and retrain:** Simulate receiving laboratory susceptibility labels for the selected isolates
- **Phase E — Evaluate on untouched isolates:** Measure predictive performance against random and alternative active-learning strategies at identical label budgets

### Model specifications
| Model | Role | Initial configuration |
|---|---|---|
| Elastic Net logistic regression | Sparse, interpretable baseline | L1/L2 mixing tuned on grouped validation data |
| LightGBM | Main nonlinear classifier | Learning rate 0.03–0.05; up to 1,000 rounds with early stopping |
| Random Forest | Independent committee member | 300–500 trees; tune leaf size and feature sampling |
| Curated determinant predictor | Biological reference | Versioned database and explicit organism–antibiotic rules |
| Query-by-committee | Uncertainty signal | Disagreement among independently trained models |
| Facility-location or greedy k-center | Batch diversity | Select queries that improve coverage of genomic variation |

The hyperparameter values are starting points, not established optimal settings. Tune them only using training-derived validation data.

Feature selection, calibration, imputation and scaling must be fitted inside each training fold. If genomic features are high-dimensional, use sparse matrices and training-only filtering rather than expanding everything into a dense matrix.

## 6. The proposed acquisition algorithm
This is the part that must be designed most carefully.

For each candidate isolate x, calculate three signals:

**A. Predictive uncertainty, U(x).** Use the mean probability from the committee and disagreement between independently trained classifier

[MESSAGE TRUNCATED HERE IN THE CHAT]

---
User's instruction appended to the message:
"This was our original idea, can you use specialized bots to improve on this massively, research other papers, I want good improvements and novelty if possible, after that get critique from argon for plan, then crossverify the plan and truth, and then verify again if the new method will be novel, GO FULL AGI MODE, DO AS A SENIOR RESEARCH SCIENTIST, AI ML RESEARCH AND BIOLOGIST WITH 25 PLUS YEARS OF EXPERIENCE IN THE FIELD WITH MULTIPLE RESEARCH PAPER PUBLISHED IN NATURE,IEEE,ETC JOURNALS."

---

# SECTIONS 6–10 AND FINAL RECOMMENDATION: received 6:29 PM IST, 15 Nov 2026 (user message t60u)
# Verbatim, copied from the owner's message text supplied to this agent. Formatting is as received.
# This replaces the truncated section 6 above.

6. The proposed acquisition algorithm

This is the part that must be designed most carefully.

For each candidate isolate \(x\), calculate three signals:

A. Predictive uncertainty, \(U(x)\). Use the mean probability from the committee and disagreement between independently trained classifiers. An isolate that receives substantially different resistance probabilities from different models is a candidate for additional testing.

B. Mechanistic disagreement, \(M(x)\). Compare the model's resistance probability with an independently derived, appropriately calibrated probability from known resistance determinants. A large discrepancy suggests that the learned predictor and the mechanistic reference disagree.

C. Genomic novelty, \(N(x)\). Estimate how different the isolate is from the already labelled population using a suitable phylogenetic or genomic distance. Genuine phylogenetic distances are preferable when a reliable tree is available; pangenome Jaccard distances can be used as a proxy when a tree cannot be obtained, but the two must not be described as equivalent.

A fourth component promotes diversity within the selected batch, so the method does not waste its label budget on near-duplicate candidates.

Combined selection objective

One proposed acquisition objective is:

\[ \begin{aligned} F(Q)={}& \sum_{x\in Q} \left[ \alpha \widetilde U(x) +\beta \widetilde M(x) +\delta \widetilde N(x) \right]\\ &+\gamma\sum_{u\in\mathcal P} \max_{q\in Q} \exp\left(-\frac{d(u,q)}{\tau}\right) \end{aligned} \]

Here:

- \(Q\) is the batch of isolates selected for testing.
- \(\mathcal P\) is the candidate pool.
- \(\widetilde U,\widetilde M,\widetilde N\) are normalized acquisition signals.
- \(d(u,q)\) is the chosen genomic distance.
- \(\alpha,\beta,\delta,\gamma\) control the trade-off between uncertainty, mechanism disagreement, novelty and population coverage.
- \(\tau\) controls how rapidly genomic similarity decreases with distance.

The second term is a facility-location-style coverage objective: a batch is valuable when its selected genomes collectively represent the candidate population rather than a single narrow cluster.

For implementation, use a greedy selection algorithm. At each step, choose the candidate with the highest additional objective value, update the coverage contribution and repeat until the testing budget is exhausted.

Set the initial weights in advance or select them on separate source-domain validation simulations. Never tune them using the final target-test labels.

Novelty caution: this equation specifies a proposed method. It is not evidence that the method is mathematically optimal or that it will outperform simpler strategies. The ablation and benchmarking experiments below determine whether each added component is worthwhile.

7. The exact experimental protocol

The study should simulate a laboratory encountering a new bacterial population and having resources to test only a limited number of isolates.

Step 1 — Construct source and target groups

Divide isolates into phylogenetic groups using the released group definitions or a suitably constructed core-genome tree. Build the initial training set from source groups; reserve separate target groups for the experiment.

Step 2 — Hide target susceptibility labels

The acquisition algorithm may use target genome features and permissible metadata, but it must not access the hidden susceptibility labels except for isolates deliberately selected for simulated testing.

Step 3 — Compare six acquisition approaches

Compare random sampling, uncertainty-only selection, committee disagreement, phylogenetic diversity alone, uncertainty plus diversity, and the proposed combined method.

Step 4 — Simulate multiple label budgets

For example, reveal 10, 25, 50, 100 and 200 labels where the dataset size supports those budgets. At each step, retrain the permitted model components and measure performance on the untouched target test set.

Step 5 — Repeat the experiment

Use multiple clade-held-out splits and random seeds. Report paired comparisons, uncertainty intervals and the variation in performance across groups.

The primary setting should be adaptation to newly encountered lineages: selected samples from the new cohort receive labels, and the model is assessed on separate isolates from that cohort.

A stronger secondary experiment would test whether label acquisition in one set of novel lineages improves performance on entirely different held-out lineages. This is harder, so it should not replace the first experiment or prevent completion of the core project.

Essential baselines

Baseline

What it tests

Random sampling

Whether active learning adds value at all

Uncertainty-only

Whether confidence is sufficient

Committee-only

Whether model disagreement is sufficient

Diversity-only

Whether genomic coverage is sufficient

Uncertainty + diversity

Whether the mechanism signal adds value

Full proposed method

Whether combining all components is worthwhile

Include the curated determinant predictor as a resistance-prediction reference. If feasible, compare a suitable distributionally robust or group-aware classifier as a separate modelling baseline, not as an assumed improvement.

The core study should not require reproducing every recent DNA Transformer or GNN. Instead, use computationally manageable models to isolate the contribution of the acquisition strategy. A foundation-model comparison can become an extension if the data and compute support it.

8. How we establish whether the idea works

The main outcome is label efficiency: how much predictive performance the model achieves for each number of susceptibility labels revealed.

Primary metrics

Metric

Research purpose

Area under the AUPRC–label-budget curve

Measures predictive performance gained as labels are added

Number of labels needed to reach a pre-defined performance target

Measures the practical efficiency of each acquisition method

AUPRC and AUROC

Assess resistance-class prediction

MCC and balanced accuracy

Assess classification under class imbalance

False-susceptible rate

Measures the fraction of resistant isolates incorrectly labelled susceptible

Sensitivity for resistant isolates

Measures detection of the resistant class

Brier score and calibration error

Assess probabilistic reliability

Pre-specify AUPRC-versus-label-budget as the primary endpoint. False-susceptible rate is an important secondary safety-oriented outcome; reducing it should not be achieved by simply abstaining on nearly all samples.

Use at least five independent outer splits where the available lineages support them, and multiple acquisition seeds. Calculate paired, clade-aware bootstrap intervals for differences between strategies. Keep the final test labels untouched until evaluation.

What would constitute convincing evidence?

The proposed method should consistently outperform random sampling and strong individual acquisition baselines at matched label budgets, with statistically and practically meaningful improvement across multiple eligible organism–antibiotic pairs.

A reasonable pre-registered project target is a 20% relative improvement in the area under the AUPRC–label-budget curve against random sampling. This is an ambitious target, not an expected result or a publication criterion by itself.

If the full method does not outperform uncertainty plus diversity, the mechanism-disagreement term may not add enough value. That would require simplifying the method or revising the proposed contribution—not hiding the ablation result.

9. Sixteen-week development plan

Weeks 1–2

Novelty audit and data feasibility

Review the closest active-learning, AMR mechanism and lineage-shift literature. Retrieve the published benchmark; verify labels, isolate identifiers, phylogeny/group metadata and determinant-feature availability. Decide go/no-go.

Weeks 3–4

Data pipeline and evaluation design

Build reproducible source/target splits, duplicate checks and feature preprocessing. Freeze the primary organism–antibiotic task, secondary tasks and label budgets before comparing results.

Weeks 5–6

Strong resistance baselines

Reproduce logistic regression, LightGBM and Random Forest. Implement the curated determinant reference and verify group-held-out performance.

Weeks 7–8

Acquisition components

Implement committee uncertainty, mechanism disagreement, genomic distance and batch coverage. Validate all acquisition scores using data available without target labels.

Weeks 9–10

Active-learning loop

Implement iterative batch selection, label revelation and retraining. Check that only selected labels are exposed, and that test labels never enter model fitting or strategy selection.

Weeks 11–12

Full benchmark and ablations

Run the acquisition baselines across multiple budgets, splits and organism–antibiotic combinations. Quantify the contribution of each component.

Week 13

Statistical and external validation

Calculate confidence intervals, paired comparisons and error analysis. Add a compatible independent cohort if data access and label harmonization permit it.

Weeks 14–15

Manuscript and reproducibility package

Write the study, prepare figures, document data provenance, package source code and reproduce the main results in a clean environment.

Week 16

Final evaluation and submission decision

Complete the project defence, finalize the manuscript, choose a realistic venue based on the actual evidence and prepare the submission.

Division of work for two students

Student 1 — Biological data and evaluation: data provenance, susceptibility label audit, genomic feature extraction, lineage groups, baseline reproduction and biological interpretation.

Student 2 — AI method and experiments: query acquisition algorithm, ensemble uncertainty, selection objectives, retraining loop, statistical evaluation and plots.

Both students should review the data splits, understand the research hypotheses, and be able to reproduce the principal results.

10. Publication feasibility and novelty audit

The candidate research gap is narrower than the original project: batch selection of phenotypic labels using model–mechanism disagreement and phylogenetic coverage, evaluated under lineage shift.

In the targeted literature search, I did not find a direct study demonstrating this complete combination for genome-based AMR phenotype acquisition. However, active learning, diversity selection, uncertainty estimation and mechanism-aware AMR prediction are all established ideas. A combination of established methods is not automatically novel.

The next novelty audit should explicitly search PubMed, Crossref, Semantic Scholar, Google Scholar, IEEE Xplore and relevant conference proceedings for:

- Active learning for WGS-to-AST label acquisition.
- Phylogeny-aware or clade-aware batch query selection.
- Mechanism-disagreement-guided sample selection for AMR.
- Active learning under distribution shift in bacterial genomic prediction.

The team must record the closest papers, their methods, the datasets they use and how their evaluation differs from the proposed study. If a close match is found, revise the research question before implementation proceeds.

Possible submission venues include Bioinformatics Advances, BMC Bioinformatics, Microbiology Spectrum and IEEE BIBM, depending on the final technical contribution and experimental evidence.

No one can guarantee publication before the results and peer review. The strongest path is to establish a reproducible advantage over strong baselines and provide an honest analysis of where the approach succeeds and fails.

Final recommendation

Keep the original LineageGuard-AMR project name and the same broad biological objective. Build the classifier as a reliable baseline, but make mechanism-aware, phylogenetically diverse active learning under lineage shift the proposed research contribution.

The first two weeks are decisive. Verify that the data support the acquisition simulation, reconstruct the strongest baselines, and complete the novelty audit. If those checks pass, this provides a more defensible research plan than training another AMR classifier with a fashionable architecture.

[User's note appended to the message:]
here is what was skipped after 6th
and retry argon ig
