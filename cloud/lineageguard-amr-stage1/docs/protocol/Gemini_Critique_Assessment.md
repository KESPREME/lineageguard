# LineageGuard-AMR: Assessment of the "Gemini 4 argon" Critique of Our Senior Review

**Prepared for:** Nipun Gupta and Moksh Maheshwari (guide: Dr. A Robert Singh)
**Date:** 10 November 2026 (IST). **Reviewer stance:** skeptical senior research reviewer.
**Inputs:** `LineageGuard_Senior_Review.md` (Sections C, D and F re-read in full), the role reports, `cross_critique.md`, `role1_current_filtered_endpoint_counts.csv`, and the Gemini response (`gemini_response.md`).
**Evidence labels:** **[O]** = observed in a primary source opened today. **[I]** = our inference or mathematics. **UNVERIFIED** = could not be confirmed. No model was trained on CRyPTIC data for this assessment. The only computations were (i) a synthetic intercept demonstration, (ii) arithmetic on the existing pre-de-duplication counts and (iii) a re-read of the public BIG-TB result CSVs. All three are kept in `gemini_check/`.

---

## 1. Bottom line

- **Most of Gemini's factual claims are correct or nearly correct.** Two are wrong as stated:
  - "**>95%** of RIF resistance comes from the RRDR, and these mutations are all Group 1/2." The WHO 3rd edition reports a Group 1+2 RIF sensitivity of **92.2%** overall and **86.2–96.0% by lineage** at the 25% allele-frequency threshold.
  - "**53,897 joined samples with VCFs**." 53,897 is the number of v3.4.0 samples with genetics and at least one DST result. v3.4.1 contains 53,916 VCFs. These are different denominators.
- **The diagnosis is partly right but not new.** Our review already recorded the RIF ceiling risk, kept INH as a secondary endpoint, and predicted that a null result is plausible. The "equal-information trap" is not a trap: it is **the purpose of the control**. An LLM that cannot beat an equal-information rule has not shown any added value.
- **The Brier/intercept point is a real gap in our protocol and should be fixed.** It needs a better correction than the one Gemini proposes.
- **Upgrade 1** (biophysical annotations): adopt it **only** if the deterministic editor gets the same annotations. Most of the gain Gemini expects is already encoded in WHO's additional grading rules.
- **Upgrade 2** (mean-logit intercept correction): **modify it.** Use a source-only intercept refit applied identically to every arm.
- **Upgrade 3** (Study B "virtually guaranteed" gains): **reject the claim** but keep Study B with fair baselines.
- **The "8.5/10 novelty" and "~20% chance of a positive result" figures** are unsourced judgments and must not be quoted.

## 2. Claim-by-claim table

All access dates are 10 Nov 2026 (IST). Verdict key: **C** = correct, **PC** = partly correct, **I** = incorrect, **U** = UNVERIFIED, **J** = judgment (not checkable).

| # | Gemini claim | Verdict | Evidence (URL; accessed 10 Nov 2026 IST) | Action |
|---|---|---|---|---|
| 1 | "Sparks of Weight-Space Programming" by Takehi, Khattab et al., 2 Nov 2026 | **C** (but the status needs care) | [O] The blog lists the authors as Rikiya Takehi, Jayden Teoh, Alex Zhang and Omar Khattab (MIT CSAIL), "Published November 2, 2026", BibTeX `note = {Blog post}`. https://rikiyat.github.io/blog/weight-space-programming/ | Cite it as a research blog post (not peer-reviewed; no DOI), as in our Section F |
| 2 | WeightLoop, Li et al., arXiv:2611.07319, 5 Nov 2026 | **C** | [O] arXiv abstract page: "Submitted on 5 Nov 2026"; v1 Thu 5 Nov 2026 02:06:51 UTC (07:36 IST); first author Mengran Li plus 8 co-authors (incl. Stan Z. Li); cs.LG; 5 pages. https://arxiv.org/abs/2611.07319 | No change; it is a preprint |
| 3 | WSP and WeightLoop "introduced the paradigm" of LLMs editing weights | **PC** | [O/I] Other close work existed or appeared alongside: Wu's DNABERT-2 note (3 Nov 2026), Hakemi et al. arXiv:2501.14182 (2025) and Hu et al. arXiv:2611.09382 (our Section B) | Do not write "new paradigm" in the deck |
| 4 | CRyPTIC v3.4.1, 12 Sep 2026, "53,897 joined samples with VCFs" | **PC** | [O] Zenodo API record 22128395: v3.4.1, publication_date 2026-09-12, "adds the available VCFs and FASTA files". [O] Release notes: **53,916 VCFs, 53,975 FASTAs**. [O] crypticproject.info/datasets: "53,897 samples with genetic information and the result of at least one drug susceptibility test" is the **v3.4.0** statistic. Our local GENOMES⋈DST join also has 53,897 rows (`role1_current_metadata_audit.json`). https://doi.org/10.5281/zenodo.22128395 ; https://crypticproject.info/datasets/ | Never quote a single "N". Report per-drug analysable N after the filters and de-duplication (our D1) |
| 5 | WHO 3rd ed., 30 Oct 2026, ">71,000 isolates" | **C** | [O] WHO page: "30 October 2026", "more than 71 000 clinical isolates from over 75 countries", ISBN 978-92-4-012465-3. [O] PDF: "71 784 MTBC isolates were included in the final analyses". https://www.who.int/publications/i/item/9789240124653 | No change |
| 6 | "Almost no published papers have benchmarked lineage transfer on this exact pair" | **PC / U** | [I] Plausible for v3.4.1 plus WHO 3rd ed., which is only 11 days old. Absence cannot be proven (bounded search; Semantic Scholar returned 429 in the original review). [O] A new adjacent work not in our Section F: Kulkarni, Laurent, Miotto, Walker, Chindelevitch, Nathanson et al., *Nat Commun* 16:2149 (4 Mar 2025), multivariable-regression catalogue on 52,567 isolates (Crossref metadata and search snippet only = Partial). https://doi.org/10.1038/s41467-025-57174-1 | Keep "no verified exact match", never "first". Add Kulkarni 2025 to the related-work and comparator list |
| 7 | BIG-TB (Feb 2026) tests leave-one-major-lineage-out on GitHub | **C** | [O] bioRxiv API: v1, 2026-02-02, Tasmin, Mohanty, Kulkarni, Farhat, Green. [O] The README's lineage section (L1–L4 held out; unlabelled-lineage isolates are used in training in the Evo2 workflow). https://doi.org/10.64898/2026.01.30.702134 ; https://github.com/SAGE-Lab-UMass/Big-TB-benchmark | No change (already in Section F) |
| 8 | BIG-TB "~0.96 AUC on held-out lineages for RIF" | **C as a number; misapplied as an argument** | [O] README: RIF "lineage ~0.960–0.963". [O] `lineage_holdout_mean_auc_by_drug.csv`: CNN 0.961, ESM 0.963, logreg 0.960, ridge 0.959, lasso 0.960; transformer **0.706**. [O] `lineage_holdout_per_split_results.csv`: per-lineage logreg L1 0.951 (166 R), L2 0.963, L3 0.968, L4 0.958. INH logreg mean **0.922** (L1 0.884). These are BIG-TB's cohort, phenotypes and protein features, not CRyPTIC v3.4.1 ECOFF. The repository is mutable and the numbers were not reproduced by us | Treat it as an external headroom prior, not our ceiling. AUC near 0.96 does not bound Brier, which also carries calibration error under prevalence shift (RIF prevalence is 20–45% across our lineages) |
| 9 | ">95% of RIF resistance comes from the 81-bp RRDR, all Group 1/2" | **PC → I for our setting** | [O] Classic literature says about 95–96% of RIF-R isolates carry an RRDR mutation (Xpert evaluation, *J Clin Microbiol* 2010; APHL 2022 DST note). [O] **WHO 3rd ed. PDF §4 and Table 4:** Group 1+2 sensitivity is **92.2% (91.8–92.6)**; Group 1 alone 91.1%; 119 of the 121 Group 2 mutations are graded by the RRDR rule (any non-silent RRDR variant, codons 426–452); non-RRDR markers (V170F, I491F) contribute minimally. At 25% VAF, per-lineage sensitivity is **L1 86.2%, L2 96.0%, L3 92.6%, L4 91.2%**, and specificity is 96.1–98.1%. The RRDR is 81 bp, i.e. codons 426–452 (H37Rv numbering). These figures use WHO critical concentrations on WHO's data, not CRyPTIC ECOFF | Correct the number. The real point stands in modified form: most RIF signal is protected, and the residual 4–14 pp of unexplained resistance (partly pDST noise or borderline mutations) is the only room an editor has |
| 10 | Protocol "locks Group 1/2 (s_j = 1)" | **C** | [O] Review D4/D10 | Keep. This is a safety rule, not a defect |
| 11 | LLM and rule editor will be "nearly identical" on RIF | **J (plausible)** | [I] Plausible, because protected features dominate. No data yet | Test it in the source-only headroom pilot (Section 5) before unsealing |
| 12 | The equal-information editor will "match/beat the LLM every time" | **J; framing incorrect** | [I] An unsourced prediction. More importantly, beating an equal-information rule is the definition of LLM added value (our D14). Gemini also understates the inputs: D4 already gives variant ID, ref/alt allele, a linkage-block summary and a dated evidence bundle, not "four numbers and a label" | Keep the control. Do not weaken it |
| 13 | The protocol "bans retraining" | **I** | [O] D6 items 4–5 include refit-after-removal and regularised retraining as *baselines*. Only the LLM arm is edit-only | — |
| 14 | Shrinking positive weights without adjusting β₀ shifts the logits down and can worsen Brier even if AUROC improves | **C (a real gap)** | [I, mathematics, Section 3.3] [O] D4: "no edits to the intercept or threshold". D6.8 has a calibration-only arm, but no matched post-edit recalibration is specified for the edited arms | **Adopt in modified form** (Section 4) |
| 15 | Upgrade 2 formula β₀′ = β₀ + Σ(β_j − β′_j)·x̄_j "fixes Brier" | **PC** | [I] It exactly preserves the source **mean logit**, not the mean predicted probability (Jensen). The synthetic demo shows a residual gap (0.3928 vs prevalence 0.3972), whereas an intercept refit matches the prevalence exactly. Neither guarantees target calibration under prevalence shift | Replace with a source-only intercept refit, applied to all arms |
| 16 | Upgrade 1: a biophysical card lets the LLM beat the rule | **PC; confounded as proposed** | [I] Legitimate only if the deterministic editor gets identical annotations. [O] WHO already encodes the key cases as rules: LoF in katG/pncA → Group 2 (176 of the 254 INH Group 2 mutations come from the katG LoF rule), RRDR non-silent → Group 2, the ahpC rule and the epistasis rules. These features are therefore already protected | Adopt with parity and frozen sources (Section 4) |
| 17 | The "naive =info rule shrinks all lineage-correlated unlisted variants equally" | **PC (strawman)** | [O] D6.3(a) is diagnostic only. D6.3(b) is grade-aware and never treats unlisted variants as neutral | Add an annotation-aware deterministic rule (Section 4) |
| 18 | LLM-Lasso exists (2025) | **C** | [O] arXiv:2502.10648, Erica Zhang, …, Robert Tibshirani; v1 15 Feb 2025, v3 12 Aug 2025; preprint. https://arxiv.org/abs/2502.10648 | Already a comparator in D6.5 |
| 19 | LLM-Select (2025) | **C** | [O] arXiv:2407.02694 v2 17 Apr 2025; TMLR (author-stated, verified in our Section F) | — |
| 20 | Fenner 2012: INH lineage-background interactions | **C on the citation; PC on its use** | [O] PubMed 22470121: Fenner L … Gagneux S. *Antimicrob Agents Chemother* 2012;56(6):3047–53, doi:10.1128/AAC.06460-11. It covers 158 Swiss isolates (154 INH-R). katG mutations are associated with high-level and inhA −15C/T with low-level INH resistance. L1 is associated with inhA −15C/T (OR 6.4). "Genetic strain background influences the level of isoniazid resistance conveyed by particular mutations (interaction P<0.0001)". Hot-spot sequencing only; ahpC is not analysed in the abstract; MGIT, not UKMYC ECOFF | Cite it as a small, hot-spot-only, MIC-level study. It supports INH as an endpoint with background effects. It does not show that an LLM editor will help |
| 21 | INH resistance is spread across katG, the inhA promoter and ahpC | **PC** | [O] WHO 3rd ed.: ahpC promoter mutations are **compensatory** and do not confer INH resistance; a new ahpC additional grading rule was added. INH Group 1+2 sensitivity is 91.1–91.8%; per lineage (Groups 1+2+3 ahpC, 25% VAF): L1 89.1, L2 95.5, L3 90.5, L4 90.2% | Describe ahpC as compensatory, not causal |
| 22 | INH gives "much more room" than RIF | **PC** | [O] BIG-TB held-out AUC: INH about 0.90–0.92 vs RIF about 0.96, so there is more ranking headroom. [O] But WHO per-lineage catalogue sensitivity for INH (89–96%) is similar to RIF (86–96%) | Pre-register both RIF and INH with multiplicity control. Decide order from public priors and the source-only pilot, not from test results |
| 23 | Study B is "virtually guaranteed" to show strong, clean gains | **I (unsupported)** | [I] No evidence is cited. WeightLoop reports edits beating affine calibration in 3 of 4 settings (our Section D16.4), which is not a guarantee. With k=10, the expected number of resistant isolates in the support set is 2.0 (RIF L1) to 5.7 (INH L2); see Section 3.4 | Reject the claim. Keep Study B with strong baselines |
| 24 | "Novelty 8.5/10" | **J (unsourced)** | No rubric or source | Do not quote it |
| 25 | "~20% chance of a positive result" | **J (unsourced)** | No model, prior or power calculation | Do not quote it. Replace it with the pre-registered headroom pilot |
| 26 | TB matrices are compact and laptop/Colab-friendly | **PC** | [O] VARIANTS.parquet is 1.29 GB and MUTATIONS.parquet 1.06 GB (Zenodo file list). A restricted-locus matrix will be compact [I] | Restrict loci early. LLM cost still has to be logged |

## 3. Logic checks

### 3.1 The RIF ceiling trap: largely correct in substance, already anticipated

- **Already in our review [O]:**
  - `cross_critique.md` R2-6 records RIF as a "high-ceiling" endpoint.
  - Appendix 1 states: "R2's argument that RIF is a high-ceiling endpoint is recorded, and a null result is expected to be informative."
  - INH is the gatekept first secondary endpoint (D2).
  - D13/D14 define what a null result means.
  - What the review did **not** do is quantify headroom before committing to RIF as the primary endpoint. That is the legitimate part of Gemini's point.
- **How much of the RIF signal sits in Group 1/2 in our CRyPTIC v3.4.1 counts:**
  - **UNKNOWN** from the existing files. `role1_current_filtered_endpoint_counts.csv` holds R/S counts by lineage only, with no genotype breakdown.
  - We deliberately did **not** compute it now. Computing catalogue sensitivity per lineage on all four lineages would show test-lineage outcome information to the development team before pre-registration, which would break D5.
  - The external, public estimate is WHO 3rd ed. Table 4 (WHO data, critical concentrations): Group 1+2 sensitivity of 86.2% (L1), 96.0% (L2), 92.6% (L3) and 91.2% (L4).
  - **[I]** At most roughly 4–14% of phenotypically resistant isolates per lineage lack a graded Group 1/2 marker. Part of that is pDST noise or borderline-mutation misclassification rather than learnable signal. That residual is the only space where any attenuation editor (LLM or rule) can change sensitivity.
  - Editors can also change specificity, through false-positive contributions of non-protected lineage-linked features.
- **Brier headroom also comes from calibration.**
  - **[O, our counts]** RIF prevalence varies by lineage (pre-de-duplication): L1 20.4%, L2 45.2%, L3 44.5%, L4 33.8%.
  - **[I]** Under zero target labels, no editor can know the target prevalence. Prevalence-driven Brier differences are therefore not something an attenuation editor can legitimately claim credit for.
  - This is why we report the AUROC/PR-AUC and calibration components separately (D7) and use a shared recalibration rule (Section 4).

### 3.2 The equal-information rule editor "trap" is the point of the control

- **[I]** The research question is whether the LLM adds value beyond the information it is given. If a deterministic rule with the same table matches the LLM, the correct conclusion is "no demonstrated LLM value" (D14). Removing or weakening that control would turn the study into a test of "information + LLM vs less information", which is uninformative about the LLM.
- **Upgrade 1 (biophysical annotations)** is legitimate **only** under these conditions:
  - **(a) Parity.** The deterministic editor, the LLM-Lasso-style penalty arm and the annotation-only LLM get the **same** annotation columns. Otherwise "information" and "LLM" are confounded.
  - **(b) Frozen, pre-dated sources.** Fix tool and database versions before any modelling:
    - consequence type from a pinned annotator (e.g. a fixed SnpEff/gnomonicus version);
    - BLOSUM62 (a static matrix);
    - distance to the rifampicin-binding pocket from a named PDB structure and version;
    - gene-class lists from a dated publication.
    - Hash all of these in the knowledge pack.
  - **(c) No label derivation.** Annotations must not be computed from CRyPTIC phenotypes. Do **not** use CRyPTIC `EFFECTS`/`PREDICTIONS` (catalogue-derived) or any target-lineage frequency.
  - **(d) Circularity disclosure.** WHO grades are partly derived from CRyPTIC data, which is a Category 3 source (our D16.5). Any grade-derived annotation inherits that overlap, so the study stays "knowledge-assisted".
- **"Protect frameshifts in prodrug activators" mostly recreates WHO rules [O/I].**
  - The WHO LoF additional grading rule already assigns Group 2 to katG LoF for INH (and pncA LoF for PZA). Those features are already protected under D4.
  - A deterministic baseline encodes this in one line.
  - For RIF, the RRDR rule already protects every non-silent RRDR variant.
  - The remaining discriminating cases are narrow:
    - non-RRDR, non-silent rpoB/rpoC/rpoA variants;
    - compensatory variants, which are *genuinely* associated with resistance yet lineage- and clone-structured;
    - silent lineage barcodes, whose shrinkage the deterministic rule can also target by consequence type.
  - So the realistic room for an LLM to beat an annotation-aware rule is small. That is a hypothesis to test, not a reason to drop the control.
- **Compensatory variants need care [O/I].** Comas 2012 and the WHO ahpC rule show that compensatory mutations co-occur with resistance. Protecting them can help sensitivity in a source lineage. It can also inflate false positives where the compensatory variant is clonally fixed without the primary mutation. Either way, report them in the challenge panel (D10).

### 3.3 The Brier/intercept trap: mathematically verified, and our protocol had a gap

- **[O]** D4 bans intercept and threshold edits. D6.8 provides a calibration-only arm on the *unedited* model. No post-edit recalibration is specified for the edited arms. (`cross_critique.md` item 3 said "recalibration handled as a separate, matched arm", but the final D-section does not say how it is matched.)
- **[I, mathematics]** Let z_i = β₀ + Σ_j β_j x_ij. With binary x_ij ≥ 0 and β_j > 0, attenuating β′_j = s_j β_j (s_j ≤ 1) gives z′_i ≤ z_i for every isolate. The mean predicted probability then falls below the source prevalence, and the Brier score typically worsens even if ranking improves. Gemini is right on this point.
- **[I] What Gemini's correction preserves.** β₀′ = β₀ + Σ_j (β_j − β′_j) x̄_j preserves the **source mean logit**, mean_i z′_i = mean_i z_i. Because σ(·) is nonlinear, mean_i σ(z′_i) ≠ mean_i σ(z_i) in general (Jensen). The correction therefore does **not** restore the mean predicted probability or calibration-in-the-large.
- **[I] A better source-only correction.** Refit **only the intercept** by maximum likelihood on the source training data, holding the edited coefficients fixed as an offset. The score equation Σ_i (y_i − σ(β₀′ + x_iᵀβ′)) = 0 makes the mean predicted probability equal the source prevalence exactly. This is one parameter, convex, uses source data only, and selects nothing.
  - **Alternative:** Platt (intercept + slope) fitted on inner source folds.
  - Pre-register one of the two as primary and the other as a sensitivity analysis.
- **Synthetic illustration** (`gemini_check/intercept_demo.py`, fixed seed; **not CRyPTIC data**): 35 weak positive weights halved.

| Arm | Source mean prob (prevalence 0.3972) | Source Brier | Shifted-target mean prob (prevalence 0.8088) | Target Brier |
|---|---|---|---|---|
| Unedited | 0.3965 | 0.1241 | — | — |
| Shrunk, β₀ fixed | 0.2728 | 0.1521 | 0.6665 | 0.1185 |
| Gemini mean-logit correction | 0.3928 | 0.1304 | 0.7675 | 0.0872 |
| Intercept refit (source) | 0.3972 | 0.1305 | 0.7707 | 0.0868 |

- **Reading the demo [I]:**
  - Without correction, the edit loses on Brier.
  - The two corrections are close. Only the refit matches the source prevalence exactly.
  - Under a target prevalence shift, *no* source-only correction gives target calibration.
  - In this simulation every feature was truly causal, so editing them harms Brier even after correction. Editing genuine signal is costly, which is consistent with the review's biological safeguards.
- **The parity rule is mandatory.** The same post-edit correction (and the same threshold re-selection on inner folds) must be applied to every arm:
  - the unedited LR (as recalibrated on source);
  - the deterministic =info editor;
  - random-edit and distilled-rule replicas;
  - masking and the annotation-only LLM;
  - the LLM editor.
  - If it is not, the intercept correction alone could produce an apparent LLM win.

### 3.4 Upgrade 3: Study B gains are not "virtually guaranteed"

- **Fair Study B comparators** (extending D6.11):
  - (i) intercept-only recalibration on the k labels;
  - (ii) ridge/LR update or fine-tune on the k labels, warm-started from the source model;
  - (iii) last-layer refit (DFR-style);
  - (iv) **the deterministic =info editor + the same k labels**;
  - (v) a WeightLoop-style numerical editor;
  - (vi) the LLM editor without labels (Study A policy), to isolate the value of the labels.
  - All arms get the same support set and the same label budget.
- **Arithmetic on our pre-de-duplication counts** (`gemini_check/studyB_calcs.txt`):
  - **Expected resistant isolates in a random support set:**
    - k=10: RIF L1 2.0, L2 4.5, L3 4.4, L4 3.4; INH L1 2.9, L2 5.7, L3 4.7, L4 4.4.
    - k=25: RIF L1 5.1, L4 8.5; INH L2 14.2.
  - **Probability of zero resistant isolates at k=10:** RIF L1 0.10, L4 0.016.
  - **Approximate SE of a k-label logit intercept estimate:** 0.63–0.78 at k=10 and 0.40–0.50 at k=25. Adaptation is therefore highly variable from draw to draw.
  - **[I]** The query-set CI is not the binding constraint. *Support-set draw variability* is. Pre-register many support draws (e.g. ≥50 per lineage, stratified per class as D15 already suggests, "pre-registered k per class"), report the distribution, and do not cherry-pick draws.
- **INH counts** (pre-de-duplication, ECOFF 0.1 mg/L per CRyPTIC *Eur Respir J* 2022, as in our D2):
  - L1 175 R / 430 S; L2 2,473 / 1,869; L3 411 / 464; L4 2,664 / 3,361.
  - After crude de-duplication: L1 163, L2 2,289, L3 405, L4 2,634 resistant.
  - Under the ±3 pp rule (≥203 independent resistant isolates), L1 stays descriptive for INH as well.

### 3.5 Unsourced numbers

"8.5/10 novelty" and "~20% positive" have no stated rubric, prior or calculation. They are opinions and should not appear in the deck, report or viva. The defensible novelty statement remains our D16.7 sentence.

### 3.6 Rigor: legitimate ways to raise the chance of a *true* positive vs. forking paths

| Legitimate (do before unsealing; pre-register) | Not legitimate (p-hacking / garden of forking paths) |
|---|---|
| Give *all* arms better, frozen, non-label-derived information (annotation parity) | Giving the LLM information the baseline lacks, then crediting the "LLM" |
| Fix calibration fairly: the same source-only intercept refit for every arm | Recalibrating only the LLM arm, or recalibrating on test labels |
| Choose endpoints with headroom using **public** priors (WHO per-lineage tables, BIG-TB README) and a **source-only** pilot | Choosing RIF vs INH, or Brier vs AUROC, after seeing held-out results |
| Pre-register RIF and INH (and Study A and B) as a hierarchy or with Holm correction | Reporting whichever drug, study or metric came out significant |
| Repeat editor runs (≥5) and fix the primary realization rule in advance | Picking the best LLM run or seed |
| Planted-confound benchmarks kept separate from real-data tuning | Tuning prompts, budgets or grids on outer test lineages |
| Report a null result as a benchmark finding | Relabelling a failed Study A as Study B (D15 forbids this) |

The review's safeguards remain in force:
- Never suppress all lineage-associated features.
- Never treat Group 3 or unlisted variants as neutral.
- Use no causal language ("identified shortcuts").
- Make no clinical-validation or TPP claims and no publication promise.

## 4. Revised recommendation: adopt, modify, reject

| Gemini point | Decision | What we change |
|---|---|---|
| Novelty sources (WSP, WeightLoop, WHO 3rd, CRyPTIC v3.4.1, BIG-TB, LLM-Lasso/Select) | **Adopt with corrections** | Fix the CRyPTIC denominators. WSP is a blog. Add Kulkarni et al. *Nat Commun* 2025 (regression catalogue) to related work and as a possible comparator |
| RIF ceiling | **Adopt, modified** | Correct >95% to the WHO 3rd ed. numbers. Add the source-only headroom pilot (Section 5). Pre-register RIF and INH under a fixed hierarchy or Holm correction |
| Equal-information rule trap | **Reject as a criticism; keep the control** | Add an annotation-aware deterministic editor (rule b+) so the control stays at parity if annotations are added |
| Brier/intercept trap | **Adopt (a real gap)** | Add a post-edit source-only intercept refit (primary) or Platt on inner folds (sensitivity), applied to all arms. Re-select thresholds per arm on inner folds |
| Upgrade 1: biophysical cards | **Adopt, modified** | Parity for all arms. Frozen, hashed, pre-dated sources. No CRyPTIC- or target-derived fields. Disclose WHO/CRyPTIC circularity. Report the subset not already covered by WHO rules |
| Upgrade 2: mean-logit formula | **Modify** | Replace with the intercept MLE refit. Keep Gemini's formula only as a sensitivity arm |
| Upgrade 3: Study B guaranteed | **Reject the claim; keep Study B** | Fair comparators (Section 3.4), ≥50 stratified support draws, separate pre-registration, multiplicity control |
| 8.5/10; ~20% | **Reject** | Do not quote them |
| Offer to build loader + "Biophysical LLM prompt" and pilot on L3/L4 | **Reject as phrased** | A pilot that evaluates on L3/L4 as held-out targets would unseal confirmatory lineages. Use the design in Section 5 |

### 4.1 Protocol delta (amendments to Sections C and D)

- **C (H1).**
  - Add: "…than an equal-information deterministic editor given the identical knowledge pack (including any variant annotations)…, with every arm followed by the same pre-registered source-only intercept recalibration."
  - Add H1-INH as a pre-registered secondary hypothesis in a fixed hierarchy (RIF → INH), or co-primary with Holm. The choice must be frozen before the pilot is unsealed to anyone.
  - H2 (Study B) stays separate, with its own multiplicity family.
- **D2.** Keep RIF primary unless the pre-registered pilot rule (Section 5) triggers the pre-declared switch to INH-primary. The switch rule is written in advance and uses source-only inner-fold statistics, never outer test data.
- **D4.**
  - Inputs may include an **annotation block**: consequence type, gene class, BLOSUM62, structural distance from a named PDB entry. It must be frozen, hashed and carry version dates, and contain no CRyPTIC phenotype-derived or target-derived fields.
  - Edits stay attenuation-only on coefficients.
  - Add: "After editing, β₀ is re-estimated by source-only maximum likelihood with the edited coefficients as an offset (primary). Platt on inner folds is a sensitivity analysis. Thresholds are re-selected on inner folds. This is identical for all arms and is not counted as an edit."
- **D6.**
  - 3(b+): an annotation-aware deterministic rule (e.g. shrink silent or intergenic non-promoter lineage-associated variants; never shrink rules-protected features; grid on inner folds).
  - Add a "Gemini mean-logit correction" sensitivity arm.
  - Add Kulkarni 2025-style multivariable-regression grading as a comparator where feasible.
  - Study B list: add "deterministic editor + k labels" and "Study A LLM policy without labels".
- **D7.** Report the Brier decomposition (calibration-in-the-large / reliability vs refinement) per lineage, so that prevalence effects are visible and are not credited to the editor.
- **D11.** Add an annotation-masked LLM arm (annotations removed) and an annotation-only deterministic arm.
- **D13.** Add a pre-test no-go rule: if the source-only oracle headroom (Section 5) is below the pre-registered minimum worthwhile effect for an endpoint, that endpoint is reported as "insufficient headroom" and not tested confirmatorily.
- **D15.** Study B uses ≥50 stratified support draws per lineage and budget, reports the full distribution, and pre-registers the support-set sampling seed list.

## 5. Pre-registered feasibility and headroom pilot (no sealed test lineage touched)

**Principle.** Every quantity is computed **inside the source data of each outer fold**, using nested leave-one-source-lineage-out ("pseudo-target") splits. A script run by the custodian computes it. The development team receives only the pre-registered summary statistics and pass/fail flags. The outer held-out lineage files stay physically absent (as D5 requires).

1. **Freeze first.**
   - Pre-register the endpoints (RIF, INH), metrics, edit grid, budget grid, annotation pack, recalibration rule, MWE and the decision rules below.
   - Then the custodian builds the de-duplicated, block-assigned data.
2. **Fold-local nesting.** For outer fold *k* (test lineage T_k sealed), the source lineages are S_k.
   - For each pseudo-target P ∈ S_k with enough resistant isolates, train on S_k \ {P} and evaluate on P.
   - Example: for T = L4, the pseudo-targets are L2 and L3, with L1 contributing to training only.
3. **Headroom statistics per pseudo-target, endpoint and fold:**
   - **H_oracle:** the best ΔBrier vs the unedited model achievable by *any* edit in the allowed grid within budget, after the shared recalibration. It is an upper bound, found with pseudo-target labels. This is allowed because P is source data.
   - **H_rule:** ΔBrier of the best equal-information deterministic editor (inner-selected).
   - **Room for the LLM = H_oracle − H_rule.**
   - The fraction of pseudo-target resistant isolates carrying no protected (Group 1/2 after rules) feature.
   - Recalibration-only ΔBrier.
   - Variance estimates of the paired cluster bootstrap for the power simulation.
4. **Optional LLM development** (prompt or rubric iteration) is allowed on pseudo-targets only. Every prompt version is logged. The final prompt is frozen before the outer test.
5. **Pre-registered decision rules (examples; fix exact values before running):**
   - **Go for an endpoint** if the median over folds and pseudo-targets of H_oracle ≥ MWE and the room for the LLM is > 0 with its bootstrap lower bound above 0.
   - **Otherwise** report "insufficient headroom" for that endpoint.
   - **If RIF fails and INH passes,** INH becomes primary. This switch is pre-declared, so it is not a forking path.
   - **If both fail,** run the study as a pre-registered *benchmark of editing methods*, with a null result expected. Do not loosen the controls.
6. **Caveat to disclose [I].** In leave-one-lineage-out, every lineage is a source in some other fold. To keep fold-specific decisions free of target-lineage transfer information, the decisions for fold *k* must use only fold *k*'s inner statistics. A global decision (endpoint choice) is still informed by pseudo-target transfer results on lineages that are outer targets in other folds.
   - **Mitigation A:** make global decisions only from public priors (WHO Table 4/5, BIG-TB README) and let the pilot only *veto* (no-go), never *select*.
   - **Mitigation B:** designate one lineage (e.g. L3, already borderline and 70% single-site) as a sacrificial pilot lineage that is permanently descriptive.
   - Pre-register which mitigation is used.

## 6. Unverified items

- Whether any unpublished or very recent work exactly matches the candidate gap: **UNVERIFIED** (bounded web search only).
- BIG-TB repository numbers: read from the live repository CSV, **not reproduced**, and they may change.
- The CRyPTIC v3.4.1 per-lineage fraction of RIF/INH resistance explained by Group 1/2: **UNKNOWN** (deliberately not computed; see Section 3.1).
- Kulkarni et al. *Nat Commun* 2025: metadata and search snippet only (Partial).
- Gemini's predictions ("nearly identical", "match/beat every time", "~20%"): untestable until the pilot.

## 7. Source and search log (all 10 Nov 2026, IST; started 21:44 IST)

| Route / search terms | Result |
|---|---|
| curl https://rikiyat.github.io/blog/weight-space-programming/ | Authors Takehi, Teoh, Zhang, Khattab (MIT CSAIL); "Published November 2, 2026"; blog post |
| curl https://arxiv.org/abs/2611.07319 | WeightLoop; Mengran Li + 8; submitted 5 Nov 2026 (v1 02:06 UTC = 07:36 IST) |
| curl https://arxiv.org/abs/2502.10648 | LLM-Lasso; Erica Zhang … Tibshirani; v1 15 Feb 2025, v3 12 Aug 2025 |
| curl https://zenodo.org/api/records/22128395 ; Zenodo RELEASE_NOTES.md; https://crypticproject.info/datasets/ | v3.4.1, 2026-09-12; 53,916 VCFs; 53,975 FASTAs; 53,897 = v3.4.0 samples with genetics + ≥1 DST; file sizes |
| curl https://www.who.int/publications/i/item/9789240124653 and the PDF via the iris.who.int bitstream link (pdftotext) | 30 Oct 2026; >71,000 isolates; 71,784 analysed; RIF Table 4 and INH Table 5 per-lineage sensitivity; RRDR rule; ahpC compensatory rule |
| curl of the WHO 2nd ed. PDF (iris handle 10665/374061) | Returned an HTML stub (not the PDF). 2nd ed. figures taken from the WebSearch extract only |
| WebSearch "81-bp rifampicin resistance determining region rpoB percentage … 95% WHO catalogue sensitivity RRDR" | Xpert JCM 2010 (~95%); APHL 2022 (96%); Sci Rep 2022 (93.8% WHO catalogue) |
| WebSearch "WHO catalogue … second edition RRDR expert rule non-silent mutations codons 426-452 group 2" | WHO 2nd ed. extract: Groups 1+2 RIF sensitivity 93.3%; RRDR rule; PMC12054046 letter on grading rules |
| raw.githubusercontent.com Big-TB README + `lineage_holdout_mean_auc_by_drug.csv` + `lineage_holdout_per_split_results.csv`; api.biorxiv.org details 10.64898/2026.01.30.702134 | README identical to the copy saved earlier; RIF ~0.960–0.963; per-lineage values; bioRxiv v1 2026-02-02 |
| PubMed E-utilities esearch/efetch (Fenner 2012) and Crossref 10.1128/AAC.06460-11 | PMID 22470121; AAC 56(6):3047–53; abstract content as in row 20 |
| WebSearch "LLM edit logistic regression coefficients tuberculosis drug resistance held-out lineage WHO catalogue 2026" | No exact match; surfaced Kulkarni et al. *Nat Commun* 2025 (Crossref-confirmed metadata) |
| Local: synthetic intercept demo; Study B arithmetic | `gemini_check/intercept_demo.py`, `intercept_demo_out.txt`, `studyB_calcs.txt` |

*No clinical validity, breakthrough or publication outcome is claimed or promised.*
