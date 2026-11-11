# Study C exploration plan

Status: **pre-committed exploration plan. Not a registration.** Studies A and B stay nulls. This plan does not reopen AP-4 or the Study B veto.

The machine-readable grids are `config/studyC_exploration.yaml`. If this prose and that file ever differ, the yaml is the one the code reads, and the difference is an amendment before any further compute.

Informed by the Stage 4 dev descriptives and by `Stage4_Gap_Panel.md` §6. No Stage 5 model has been run. No sealed file is opened.

## Order

SSX, then KEB, then HTM. LFR is an optional add-on, pre-declared as the composite "selected + LFR". E8 is a comparator only. It is not a fifth candidate and it does not enter the gate.

For each drug separately, the first method that passes G0, G1, G2, and G3 is carried forward. Pooled dev results act only as pass/fail vetoes. That is §12.5 option A. There is no re-ranking after the results are seen.

## Gates

δ = 0.005. The rule is unchanged. δ/2 = 0.0025. Margins: sensitivity 0.02, specificity 0.01.

- **G0.** Median, over the eligible dev pseudo-targets, of Brier(B0) − Brier(ceiling) ≥ δ. If G0 fails for a drug, T2–T4 stop for that drug.
- **G1.** Median H_oracle in that method's own action space ≥ δ. H_oracle is the greedy path. A beam is a reliability check and does not replace the greedy number.
- **G2.** The method as it would run on an outer fold (fold-local, source-only selection, no pseudo-target labels in the selection) has median Δ ≥ δ/2 and Δ > 0 on at least two-thirds of the eligible pseudo-targets. Δ is Brier(B0) − Brier(method) after P. G-SSX is judged on fold_L4 only and labelled "n = 5, descriptive". The carried SSX arm is E-SSX, because an LLM is not run on fold_L2 or fold_L3.
- **G3.** On every pseudo-target in that G2 set, at the source-locked threshold (source B0 predictions, specificity target 0.98), sensitivity is at least the B0 sensitivity minus 0.02 and specificity is at least the B0 specificity minus 0.01.

Eligible pseudo-targets are the Stage 3 rule: at least 100 resistant 12-SNP blocks, on the fold_L2, fold_L3, and fold_L4 sources. Fold_L1 source labels are not used.

## Ceiling (G0)

Same family as the source model: elastic-net logistic, saga, l1_ratio 0.5, max_iter 200, tol 0.001, seed 20261110. The feature columns are the source-fold matrix after `min_carriers` counted on the source rows only.

The fit is trained on the pseudo-target. Outer evaluation is 5-fold, and the folds are 12-SNP blocks: SHA-256 of `{seed}|{block_id}`, first eight hex digits, modulo 5. An accession missing from the block table is its own block, `missing-{accession}`. Inside each outer training split, C is chosen from {0.1, 1.0, 10.0} by 3-fold cluster CV (the same hash with seed 20261111). The tie break is the lowest C. The reported ceiling Brier uses the out-of-fold predictions. B0 is the source fit at C = 1 and l1_ratio 0.5 with the source-only intercept, scored on the same rows.

Also recorded, for B0: Murphy reliability (10 equal-count bins), the calibration slope of a logistic regression of the label on logit(p), and calibration-in-the-large (mean p minus mean label). If the slope fit does not return a finite coefficient, the value is UNKNOWN.

Addressable share of R_notprot: among resistant isolates with no protected feature, the fraction that carry at least one non-protected feature whose gene is on the drug list below and whose consequence is in the eligible list.

## SSX

Sign-safe expanded editing. The frozen source coefficients are the starting point. Protected coefficients are not edited. The intercept is not edited. P, the source-only intercept refit, is applied after the edit.

Actions:

- Attenuation scales {0.5, 0.75} on non-protected blocks. Scale 0 is not an action. It fails the sign test, and Group 3 or unlisted blocks are not forced to 0.
- Upweight scales {1.25, 1.5, 2} only on eligible blocks whose coefficient is strictly positive.
- Additive logit {0.25, 0.5, 1.0} only on eligible blocks whose coefficient is ≥ 0, including zeros.
- At most 20 edited blocks.
- κ ≤ 1.0, defined as the absolute value of the mean over source rows of X(β′ − β), measured before P.

Eligibility, hashed before the oracle uses it: a non-protected block whose every member gene is on the drug list, whose every consequence is missense, nonsense, frameshift, in-frame indel, start-loss, or promoter, and whose grades are not 4 or 5. Pooled gene×consequence aggregates (`pooled_rare`) are included when they meet that rule. Synonymous and `other` are excluded. Genes: RIF rpoB; INH katG, fabG1, inhA, ahpC.

E-SSX ranks eligible blocks with β ≥ 0 by source resistant-among-carriers, then block id. Positive coefficients are multiplied by 1.5. Zero coefficients receive the additive level `a`. B ∈ {5, 10, 20} and a ∈ {0.25, 0.5, 1.0} are chosen by leave-one-source-lineage-out on the source only. The pair with the lowest mean inner Brier is kept. Ties take the smaller B, then the smaller a. Pseudo-target labels are not an argument of that selection.

The oracle is greedy forward on the pseudo-target, stopping at 20 edits, at κ, or when no legal action strictly lowers the target Brier after P. Beam width 20 at B ≤ 5 is reported beside it and is not G1.

G-SSX, masked-name Grok, and shuffled-annotation Grok run only on fold_L4, three sessions each, from prompts frozen before the first response. The training cut-off is UNVERIFIED on every LLM file. Identity and random-eligible (100 draws, seed 20261111) are controls. No prompt is rewritten after a response.

## KEB, only if SSX fails G1, G2, or G3

Refit with feature-specific penalty factors and prior means. Strength ∈ {0.25, 0.5, 1, 2, 4} × factor family {pack, Grok}. Grok factors are fold_L4 only. The realised fit is the inner leave-one-source-lineage-out choice. The oracle over the same grid, using pseudo-target labels, is G1.

Protected coefficients keep their sign. Where the source coefficient is ≥ 0, the refit keeps it at least max(0, logit(t) − source intercept), so a lone carrier stays at or above the source-locked threshold. Eligible non-protected variants have prior mean ≥ 0. Every protected coefficient's drift is reported.

## HTM, only if KEB also fails

Between-lineage variances are estimated by empirical Bayes on the source lineages and shrunk toward a pack-rule prior or, on fold_L4 only, a frozen Grok transferability rating. The unseen-lineage prediction averages the sigmoid over u ~ N(0, diag τ²) by Gauss–Hermite quadrature. The τ scale ∈ {0.25, 0.5, 1, 2} is chosen by inner leave-one-source-lineage-out. The oracle over that grid is G1. Group 1/2 carriers with p_B0 ≥ t keep p ≥ t.

## LFR and E8

LFR is label-free EM prior-shift applied after a method that reached T2–T4, with the same floor. The estimated target prevalence is reported with a bootstrap percentile interval. The composite is "selected + LFR". It is not a separate lead method.

E8 is lineage × phenotype Group DRO. It is a comparator. It is not a gate.

## Budget

At most 48 CPU-hours. At most 600 Grok calls, counting prompts × chunks × 3 sessions, fold_L4 only. At most four candidate methods plus E8. No extra candidate and no re-ranking. Totals go to `outputs/stage5/budget_log.json`.

## Custodian record, not a re-seal

An age recipient was supplied for the frozen config: `age1lmcpuc3afvpr0thk94ly05r0swjzwf730jp2037n9n6tnqyxm56q7w4adl`. The holder is the user's assistant, acting on the guide's instruction relayed by the user on 11 Nov 2026. That holder is not independent of the analysts. `config/custodian_recipient.txt` is not written. The recipient is not used to re-seal. `data/custodian/seal.key` stays where it is.

## If nothing passes

The null wording is the panel's §7. No method is registered. The Study C draft stays estimation-only. INH L1 stays non-confirmatory. Studies A and B stay nulls.
