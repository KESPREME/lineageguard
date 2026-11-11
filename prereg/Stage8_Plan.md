# Stage 8 plan

Status: exploratory. Not a registration. Written before any Stage 8 fit.

These dev pseudo-targets were already used in Study D. Every Stage 8 number is exploratory. No file under `data/sealed` is read. The review's expected effect sizes are not targets and are not copied into this plan.

## Confirmation design

The selection fold is outer fold L3. The confirmatory pseudo-targets are L2 and L4. L1 is descriptive and is not used to pick an arm. The metric is the mean Brier over those two targets, then the mean over seeds 1–20, at k = 50. A tie breaks by ascending arm name.

The confirmation fold is outer fold L4. The confirmatory pseudo-targets are L2 and L3. Exactly one arm, the selection winner, is scored there, with the same k and the same seeds. It is not retuned. L4 is not used to choose the arm.

Arms that may win selection: Saerens EM, the shrunk intercept, L2-SP, the Brier-only gate, the log-loss gate, the target-informed editor, the augmented-feature frozen head, the interval MIC model, and LightGBM fit on source plus k.

`group12_gamma` departs from the WHO Group 1/2 protection rule. It is reported on the selection fold only and cannot be the confirmation arm. The site check is a diagnostic and cannot be the confirmation arm.

An arm beats the bar on confirmation only if its mean Brier is at least 0.005 below the strongest of the twelve Study D baselines on that same L4 slice. Those baselines stay as already scored. δ is 0.005.

## Arms

Saerens EM adjusts the source probabilities using a prior fit by EM on the k-set scores. Evaluation rows are not used. The citation Saerens, Latinne and Decaestecker, Neural Computation 2002, is the review's citation. That PDF was not re-read for this plan, so the bibliographic details beyond the review are unverified here.

The shrunk intercept uses prevalence `(r_k + m π_source) / (k + m)`. `m` is the Beta method-of-moments strength of the source-lineage prevalences in the fold. If that strength is undefined, `m = 10` and the output says so.

L2-SP minimises log-loss on the k labels plus `λ‖w − w_source‖²`. λ is chosen from {0.01, 0.1, 1, 10, 100} by inner CV Brier on k. The existing warm start is left unchanged.

The two gate arms reuse the committed Study D edits. One drops the 10-bin ECE veto and keeps inner-CV Brier. The other uses inner-CV log-loss.

The target-informed editor is a new Grok proposal. Seed 0 only. The pack is the first inner-CV training fold of that k draw. Evaluation isolates are excluded. Seeds 1–20 do not go back to the editor.

Feature columns added to the source elastic net, from source genotypes only: an embB × ubiA product, an embB × embA-promoter product, a per-gene count of non-protected features, and a per-gene count of calls with allele frequency from 0.10 up to but not including 0.75. Safi et al., Nature Genetics 45:1190–1197 (2013), doi:10.1038/ng.2743, was opened this turn. The abstract supports multiplicative MIC effects of Rv3806c (ubiA) mutations with embB mutations. It does not state an embB × embA-promoter interaction. That second product is still fit, and the citation limit is recorded.

The interval model uses the parsed UKMYC MIC bounds already accepted by `data_build/mic.py`. It is an L2-penalized Gaussian interval likelihood, strength 1, mapped to P(MIC > 4 mg/L). It is not the elastic net. LightGBM, if importable, is fit with the hyperparameters in `config/stage8.yaml` on source rows plus the k rows. Those hyperparameters are not tuned on evaluation rows.

The Group 1/2 deviation multiplies every final-grade 1 or 2 coefficient by one shared value in {0.8, 0.9, 1.1, 1.25}. ahpC stays at 1. The value is chosen by inner CV Brier on k.

The site check, inside a selection-fold target lineage, holds out each site with at least 30 isolates and 5 resistant isolates.

Metrics on every scored method: Brier, a 10-bin Murphy decomposition (reliability, resolution, uncertainty), AUROC, and AUPRC. Bootstrap intervals resample the 20 seeds. A second interval also resamples the confirmatory targets.

ETH and MXF are not used to choose the EMB arm. They are out of this round unless the EMB confirmation has already been written.
