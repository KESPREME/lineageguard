First, a blunt correction on my round-29 guess: your tobramycin slope diagnostic (M1 0.915 at t=4 vs. a1 0.926) refutes my hypothesis that global-σ dispersion flattened the slope toward 0.5. The actual failure was pure interior-mass misallocation (~0.15 predicted vs. 0.01–0.03 observed at 4 mg/L) concentrated in AME-negative genomes (0.029 of the 0.031 Brier gap), which explains why freeing the discrete grid (cs-sel) fixed tobramycin completely (0.019 vs. 0.017 mass; +0.0034 vs. a1).

## 1. Is Anything Here Novel?

Your self-assessment is largely right: cs-sel is not methodologically novel (censored multinomial/discrete-grid softmax is standard discrete-time survival / interval-censored ordinal modeling, e.g., Lee et al. 2018, AAAI; Hothorn 2020, Stat Comput 30:141–152), and its overall gain over (a) (-0.0006) and (b) (+0.000006) is a tie.

**(a) Mixed-standard provenance of the Yu SIR label: Low methodological novelty; useful benchmark audit/erratum.**

The general pitfall of mixing CLSI and EUCAST breakpoints in BV-BRC/PATRIC is already documented: Hyun et al. (2023, Nat Commun 14:7690, doi:10.1038/s41467-023-43549-9) explicitly re-derived internally consistent SIR labels per species–drug–standard from PATRIC MICs, and VanOeffelen et al. (2021, Brief Bioinform 22(6):bbab313, doi:10.1093/bib/bbab313, backing AMRMetadataReview_2021) separated antibiotic:breakpoint_def in sir.filt.tab. Re-reading MICs to aligned breakpoints/ECOFFs is also explicitly recommended in the EUCAST WGS subcommittee update (Samuelsen, López-Causapé, Aarestrup et al. 2026, Clin Microbiol Infect 32:S1–S34, doi:10.1016/j.cmi.2026.05.012) and Elseifi, Rogers, Ferraro & Boucher (2026, mSphere 11(11):e00647-26, doi:10.1128/msphere.00647-26).

What is new is the specific audit of Yu, Wheeler & Barquist (2025, PLoS Biol 23(12):e3003539, doi:10.1371/journal.pbio.3003539) showing that its deposited SIR column splices EUCAST (I -> R, 61–62%) with old CLSI (I -> S, 38–39%). That is a sharp benchmark-integrity finding (worth a section in a methods paper or a Matters Arising/correspondence), not a standalone modeling paper.

**(b) Partial-identification (sharp) bounds for 52% straddling amikacin: Moderately novel as an AMR evaluation method; not novel in statistics.**

The underlying theory is classical: nonparametric worst-case bounds for missing outcomes originate with Manski (1990, Am Econ Rev 80(2):319–323; no DOI) and have been applied to ML classification, fairness, and ROC evaluation under unobserved/selective labels by Kallus, Mao & Zhou (2022 [online 2021], Manage Sci 68(3):1959–1981, doi:10.1287/mnsc.2020.3850) and Coston, Rambachan & Chouldechova (2021, ICML, PMLR 139; no DOI).

Applying sharp Brier bounds to breakpoint-migration panel straddling (proving that 52.0% straddling makes complete-case amikacin S <= 4 model comparison unidentifiable across [-0.102, +0.122], while resolving-platform restriction collapses evaluation to two tiny clusters) appears genuinely new in AMR-ML (UNVERIFIED against full text of Aselstyne 2026 bioRxiv, Samuelsen et al. 2026, and Elseifi et al. 2026).

Two caveats that cap its impact: (1) Your AUROC sweep bounds (-0.027 to +0.020) are explicitly not sharp, so they are weaker than the Brier bounds. (2) Right now this affects one cut-off on one drug (amikacin S <= 4). Showing it on one drug–threshold pair is a clean Bioinformatics / Microbial Genomics methods paper—not Nature Communications unless expanded across species/drugs where CLSI/EUCAST drops below legacy panel LLOQs.

## 2. Can Any Label-Free Plan Produce a Real Improvement on Amikacin & Cluster 12?

No. Cluster 12 is fundamentally unidentifiable from these 398 AMRFinderPlus presence/absence features.

Your diagnostic numbers prove severe concept shift (P_target(Y∣X) ≠ P_source(Y∣X)) driven by unmeasured biology or batch/panel effects:

- aac(6')-Ib carriers jump by +70.2 percentage points (22.7% R in training vs. 92.9% R in Cluster 12). Binary presence/absence of aac(6')-Ib cannot capture gene copy number or expression, which directly drives amikacin resistance linearly up to ~10,000 copies/cell (Reyes-Lamothe group, first author UNVERIFIED, 2024, mSphere 9(3):e00789-23, doi:10.1128/msphere.00789-23).
- 89 Cluster-12 genomes with zero AMEs are 78.7% R. No model conditioned solely on these 398 AMRFinderPlus units can distinguish those 89 AME-negative resistant genomes from AME-negative susceptible training genomes (unmodeled chromosomal/regulatory/porin/efflux loci, assembly dropouts, or study-specific AST bias).

Evaluating your candidate options bluntly:

| Option | Can it fix Cluster 12 (0.871 obs)? | Can it beat a1 (0.610 Cl12; +0.003 amik)? | Verdict |
|---|---|---|---|
| Training-only calibration | No (learns 22.7% for aac(6')-Ib) | No (already failed with M1-cal) | Dead end |
| Genome-conditioned WT/non-WT mixture | No (cannot make AME-neg = 78.7% R) | Unlikely (cs-sel already allows arbitrary grid mass) | Dead end |
| Location-scale (Cox 1995) | No | Marginal at best (already beaten by flexible cs-sel vs. po) | Dead end |
| Partial PO for aac(6')-Ib | No | Cannot beat cs-sel (cs-sel is already fully non-proportional across every cell and every feature!) | Redundant with cs-sel |
| Coherent stack (cs-sel + a1, rearranged) | No (0.542, still worse than a1's 0.610) | Self-defeating: using a1 destroys zero-retraining breakpoint invariance! If you pay to fit a1 at every cut-off, simply applying monotone rearrangement (Chernozhukov, Fernández-Val & Galichon 2010, Econometrica 78(3):1093–1125, doi:10.3982/ECTA7880) directly to (a) already achieves 0% inversions without fitting cs-sel. | Breaks the core premise |

Honest conclusion: Neither cs-sel nor any other label-free ordinal architecture on these 398 features will produce a real positive gain on Cluster 12. Closing the Cluster-12 gap requires either (i) richer genomic features (read-depth copy number, porin/efflux/pan-genome features — still cannot fix lab/panel batch bias) or (ii) few-label lineage adaptation (updating the intercept/calibration using a small labeled sample from the new clonal group).

## 3. Why Did Saerens EM Fail, and Is Any Label-Free Adaptation Defensible?

Why EM collapsed Cluster 12 to p = 1 and wrecked other clusters (-0.093):

Saerens et al. (2002, Neural Comput 14:21–41), Lipton, Wang & Smola (2018, ICML, PMLR 80:3122–3130; no DOI), Alexandari, Kundaje & Shrikumar (2020, ICML, arXiv:1901.06852; no DOI), and Garg, Wu, Balakrishnan & Lipton (2020, NeurIPS 33; no DOI) all require the anticausal label-shift assumption P_target(X∣Y) = P_source(X∣Y).

Bacterial clonal shift violates both P(X∣Y) and P(Y∣X):

- Causal direction is X→Y (genotype causes phenotype), not Y→X. A single held-out clone carries tightly linked plasmid/chromosomal markers whose joint distribution P_target(X∣Y) differs sharply from the other 8 lineages. When most isolates in Cluster 12 carry resistance-associated markers whose source likelihood ratio p_s(Y=1∣x)/π_s ≫ 1, EM misinterprets covariate/clonal concentration as extreme prior shift and iterates π̂_t → 1.
- Simultaneous concept shift (aac(6')-Ib: 22.7% -> 92.9%) makes π_t mathematically non-identifiable from unlabeled X_target.
- Miscalibration amplification on homogeneous clusters: As Garg et al. (2020) proved, MLLS/EM error scales directly with source calibration error divided by the minimum Fisher-information eigenvalue; on nearly monomorphic held-out clusters, minor source miscalibration drives EM to degenerate 0 or 1 boundaries.

Is any label-free adaptation defensible under clonal shift?

No — not for re-estimating probabilities or target prevalence. Under simultaneous covariate shift and concept shift across unseen clones, no unlabeled algorithm can distinguish a true prevalence jump from an unmeasured shift in P(Y∣X). The only defensible label-free action is out-of-distribution shift detection / abstention (flagging that a new clonal group sits outside training feature support so downstream users collect a small calibration sample).

## 4. One Concrete Next Experiment on the 2,259 Genomes Only

Because you already tried 8 variants (7 adaptively chosen) on the same 9 held-out clusters, the 2,259-genome LOCO holdout is exhausted for inference (adaptive holdout overfitting; Dwork et al. 2015, Science 349(6248):636–638, doi:10.1126/science.aaa9375). Do not run another exploratory search for an amikacin miracle.

Run one single, terminal architectural-parity & falsification gate (zero tuning on held-out clusters) strictly to decide whether cs-sel is even worth freezing for external PLAN v8.0 validation:

Arms (2 candidate arms + 1 mandatory falsification comparator, all strictly single-fit except comparator):

- cs-sel-comm: Architecture-matched committee (0.5 boosted censored softmax + 0.5 L2-regularized linear censored softmax, matching committee (a)'s exact boosted+linear design; hyperparameters and stopping rounds selected strictly on the 4 x 2 inner grouped CV by mean inner-fold multi-breakpoint Brier across the training-supported grid).
- cs-sel (frozen as already specified): Kept alongside cs-sel-comm to verify whether ensembling helps without adding another adaptive choice.
- Mandatory falsification comparator — (a)-rear: Your existing per-breakpoint committee (a) post-processed with monotone rearrangement across thresholds (Chernozhukov, Fernández-Val & Galichon 2010, doi:10.3982/ECTA7880), which eliminates cross-breakpoint probability inversions (0%) at zero extra modeling complexity. (If (a)-rear matches or beats cs-sel-comm on Brier and AUROC, the coherence advantage of cs-sel is gone.)

Metrics (descriptive only — zero p-values or CIs on the 2,259):

- Equal-cluster-weighted per-drug and 3-drug mean raw Brier difference and AUROC difference vs. (a), (a)-rear, and (b) across all clusters eligible per drug (not complete-case 5-cluster only; also report the 5-cluster set for continuity).
- Cross-breakpoint inversion rate P(>=8) > P(>=4) and held-out interval NLL vs. null.

Go / No-Go Bar (strictly to authorize requesting external data for PLAN v8.0 — NOT a publishable claim):

GO to external PLAN v8.0 (NI + single-fit portability paper) only if cs-sel-comm achieves on the 2,259 development cohort:

- Mean 3-drug raw Brier (a)-rear minus cs-sel-comm >= -0.002 (no meaningful loss vs. rearranged committee) and (b) minus cs-sel-comm >= +0.003 (genuine advantage over bound-substitution regression);
- Mean 3-drug dAUROC vs. (a)-rear >= -0.005;
- 0% inversions and no drug worse than -0.005 raw Brier vs. (a)-rear.

NO-GO if cs-sel-comm still ties (b) (< +0.003) or loses to (a)-rear on amikacin by > 0.005 raw Brier.

How to account for the 8 prior variants:

Publish a complete exploratory development log listing all 8 prior variants + this final gate (architecture, selection metric, exact raw Brier and AUROC on the 2,259), explicitly classify the entire 2,259-genome phase as non-confirmatory model development, and prohibit any hypothesis test, p-value, or NI claim derived from the 2,259 genomes.

## 5. What Must Be Frozen in PLAN v8.0 Before Touching Any External Genomes

- Exact external data query & leakage firewall: Database release date, accession query, MIC/panel hygiene rules, hard exclusion of all 2,259 Yu et al. BioSamples/assemblies plus core-genome / Mash / cgMLST near-duplicate exclusion so clonal duplicates from the same outbreak do not leak from training into external test.
- Frozen trained model artifact (sha256): Train the single winning v8 model (cs-sel-comm or cs-sel), committee (a), (a)-rear, and fair (b) on the 2,259 Kp genomes and hash the serialized model weights before downloading or reading external labels. (Zero refitting, zero external hyperparameter tuning.)
- Broader scope (required for publishable novelty): Do not run external validation on only 3 aminoglycosides if you want Bioinformatics / Nat Commun impact—pre-specify all Kp drugs with shifted CLSI/EUCAST breakpoints (or add a second species if supported in the frozen pipeline) and explicitly separate supported dilutions (seen in training) from extrapolated dilutions (below training LLOQ, where discrete-cell softmax cannot extrapolate without a parametric tail rule).
- Statistical design fixing every v7 failure:
  - Primary endpoint: Raw Brier difference + AUROC difference (drop dBSS with training-only BS_ref; if reporting BSS, use held-out climatology Brier).
  - Non-complete-case eligibility: Per-drug cluster eligibility with explicit minimum class counts and minimum cluster count G_d per drug, combined via pre-specified per-drug Holm or drug-stratified weighting so one sparse drug cannot cancel the entire study.
  - Pre-registered NI margins: Anchored in raw Brier units (e.g., 0.010 raw Brier, 0.015–0.020 AUROC) with an explicit assay-sensitivity floor for (a).
  - Exact phylogenetic clustering & variance estimator for the external cohort (defined on external genomes before unblinding external MICs), one-sided α=0.025, and Holm/IUT decision rules.
- Mandatory censored-target protocol: Pre-specify exact sharp Brier bounds (and exact—not sweep—sharp AUROC bounds) for any external vector with >10% panel straddling.

VERDICT: STOP

- Stop iterating new label-free model variants on the 2,259 genomes: 8 adaptive variants have already exhausted this holdout for validation (Dwork et al. 2015), and Cluster 12 (aac(6')-Ib +70% shift, AME-negative 78.7% R) is unidentifiable from these 398 presence/absence features.
- Stop chasing a superiority win from cs-sel: matching (a) (-0.0006) and tying (b) (+0.000006) is not a modeling breakthrough, and stacking with a1 (stack50) invalidates the single-model premise.
- Choose one clean exit now: either (1) run only the single Q4 committee-parity check against rearranged (a)-rear and, only if it clears the Go bar, ask the user's OK for external genomes under a frozen PLAN v8.0 NI + coherence + bounds study; (2) pivot to few-label lineage adaptation or copy-number/pan-genome features (a genuinely new research aim); or (3) close modeling now and write up the honest v7/v8 evaluation-methods & benchmark-audit paper (mixed-standard Yu SIR audit + 52% straddling sharp bounds + clonal concept-shift failure of label-free AFT and EM).
