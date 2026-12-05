# Study D plan

Status: plan, not a registration. Written before any Study D fit.

## Why these drugs and lineages

Study A had no target labels. The Stage 6 screen, already committed in `outputs/stage6/gates.json`, found headroom for a zero-label edit on one drug. Study D keeps that evidence and adds a few target labels. It does not reopen a drug the screen did not carry.

Stage 6 carried forward only ethambutol. Its median ceiling gain was 0.008505028012060219, median attenuation headroom 0.005042143946047489, and median SSX gain 0.00978840523617766, all at δ = 0.005. Ethionamide’s SSX median was 0.006759668499914329, above its own δ, and its ceiling median was 0.0038508437001524287, so G0 failed and it was not carried. Moxifloxacin’s ceiling median was 0.006400572632073612 and both headroom medians were below 0.005, so it was not carried. Rifampicin and isoniazid stay nulls.

Inside ethambutol, a dev pseudo-target is in Study D only when its own ceiling gain is at least 0.005 and at least one of attenuation headroom or SSX gain is at least 0.005. L1 rows that pass are descriptive and stay out of the primary mean. The values below are copied from `outputs/stage6/by_drug/EMB.json`.

Confirmatory:

| Fold | Lineage | n | Resistant | Ceiling gain | Attenuation | SSX |
| --- | --- | --- | --- | --- | --- | --- |
| L3 | L2 | 3832 | 1035 | 0.009670 | 0.005042 | 0.008788 |
| L3 | L4 | 5423 | 762 | 0.019607 | 0.011342 | 0.012939 |
| L4 | L2 | 3832 | 1035 | 0.008568 | 0.002570 | 0.005890 |
| L4 | L3 | 785 | 162 | 0.014029 | 0.013794 | 0.017928 |

Descriptive, not in the primary mean:

| Fold | Lineage | n | Resistant | Ceiling gain | Attenuation | SSX |
| --- | --- | --- | --- | --- | --- | --- |
| L3 | L1 | 538 | 71 | 0.005418 | 0.005271 | 0.010403 |
| L4 | L1 | 538 | 71 | 0.008505 | 0.007919 | 0.012440 |

Excluded ethambutol pseudo-targets: fold L2 / L1 (ceiling gain 0.003189), fold L2 / L3 (ceiling gain negative), fold L2 / L4 (ceiling gain negative).

The fold id is the outer held-out lineage. That lineage’s labels are not read. The target lineage is a source-side pseudo-target, which is the same dev split Stage 6 already used.

## Design that is frozen here

k is 10, 25, 50, or 100 isolates, drawn uniformly from the target lineage inside the source fold. A draw is kept only if it has at least two resistant and two susceptible isolates. The eval rows are the other isolates of that same source-side lineage. Seed 0 builds the editor pack. Seeds 1 through 20 are the reported draws. The editor does not see seeds 1 through 20.

The editor may propose at most 10 block multipliers in {0.5, 0.75, 1.25, 1.5}. WHO grade 1 and 2, and ahpC, stay at multiplier 1. Grade 4 and 5 may only be attenuated. Group 3 and unlisted variants are not set to zero and are not treated as neutral by force. A negative coefficient stays negative.

On each reported draw, inner stratified CV on that draw’s k labels chooses among no-edit, the full proposal, and each single-block edit. A candidate is accepted only when its mean inner-CV Brier is strictly better than no-edit and its ECE is not higher. ECE uses 10 equal-width bins. Otherwise the fit stays unedited.

Baselines that see the same k labels are: retrain on source plus k, warm-start the elastic-net on k (200 additional iterations), phenotype-prevalence importance weights, Platt, isotonic, a frozen-head fine-tune, and E1–E5 selected by the same inner CV. Identity is the source model with no k. The model is the existing elastic-net, C = 1, l1 ratio 0.5, max_iter 200.

The frozen-head baseline is the feasible MuseAMR analogue. Liu, Zhu, Wang, Li, Wang and Yang, medRxiv doi:10.64898/2026.07.20.26358475, posted 22 July 2026, fine-tune with the backbone frozen and the classifier trainable. Here the source coefficients stay frozen and the intercept is refit on the same k labels. Their network is not reimplemented. A 10% or 50% regional draw, and a draw of 5 or 20 resistant isolates matched 1:5 with susceptible isolates, would not be this k, so those protocols are not used. The preprint is not peer-reviewed. This baseline does not reproduce MuseAMR.

Leave-one-lineage-out on lineages 1–4 is the setup already stated in the BIG-TB README (Tasmin, Mohanty, Kulkarni, Farhat and Green, bioRxiv 2026.01.30.702134). The README section “Lineage-Aware Robustness Evaluation” was read on 11 Nov 2026. Study D uses the existing protocol folds. It does not claim that split as a contribution. BIG-TB’s AUC figures are their cohort and were not reproduced here.

Pack rows are sorted by resistant carriers in the seed-0 draw, then by resistant carriers in the source train, then by block id. At most 40 blocks are shown. This sort was fixed before any pack file.

The primary comparison is k = 50. For each seed, average Brier(strongest baseline) minus Brier(editor) over the four confirmatory targets. The strongest baseline is the one with the lowest mean Brier at k = 50; a tie breaks by ascending name. Study D clears the bar only if that mean is at least 0.005 and the percentile 95% interval from 2000 seed resamples has a lower bound above 0. A 90% interval inside (−0.005, 0.005) is practical equivalence, not clearance. The other values of k are secondary.

No file under `data/sealed` is read. An outer prediction file is written only if this primary clears the bar.

The WeightLoop citation supplied for this design is Li et al., arXiv:2611.07319. This plan does not quote the paper. Anything in that PDF that was not checked is UNVERIFIED.
