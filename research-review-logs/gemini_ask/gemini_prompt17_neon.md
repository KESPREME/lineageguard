ROLE: You are a 3-expert review panel: (1) AMR bioinformatics (AMRFinderPlus, K. pneumoniae / S. aureus resistance genetics), (2) active-learning methodology, (3) pre-registration statistics. Be strict and honest. No invented citations or numbers.

CONTEXT: Lineage-aware active learning (LICA) for AMR phenotype prediction. Locked PLAN_v5.1 screen on seed 11 gave 0/11 drug pairs passing (gate: median augmented gap >= 0.10, zero-shot AUROC in [0.58, 0.88]). Features used a weak gene-name proxy catalogue. Real AMRFinderPlus 4.2.7 (--plus, --organism) is now running on 3,876 BV-BRC assemblies (all 1,617 S. aureus done, K. pneumoniae in progress). No AMRFinderPlus-based number has been looked at.

Your last answer: close v5.1 as a null; pre-register PLAN_v6.0 before any new number with (a) exact AMRFinderPlus feature/prior mapping, (b) 5 fresh screen seeds 101,103,107,109,113, median gap inside train/pool only, cap 0.88, headroom 0.10, (c) primary AULC-AUPRC, (d) secondary labels to 90% of full-pool AUPRC, censored at max budget+1, (e) baselines uniform random, lineage-stratified random, uncertainty without lineage, (f) budget 5/10/20/30/40% of pool, (g) success >= 0.02 AULC-AUPRC over best baseline, Holm across pairs.

My cross-check found:
1. v5.1 primary is already nAUPRC-AULC over a fixed label budget B = 0..50 (trapezoid / 50), not percent of pool. Pools differ in size by pair.
2. v5.1 arms: B0 (no query), random, margin, TypiClust-Phylo, LICA. No lineage-stratified random yet.
3. Seeds 23,37,53,71 were only used descriptively on v5.1; v5.1 pilot seeds were 11,23,37,53,71.
4. "AMRFinderPlus will raise zero-shot AUROC" is a prediction, not evidence.

ASK (answer in under 600 words, as a table plus short notes):
A. Budget: keep fixed label count B=0..50 or switch to % of pool? Pick one and justify.
B. Exact AMRFinderPlus feature mapping to freeze now: which element types/subclasses become features, how point mutations are encoded, and how the zero-shot catalogue prior is defined per drug.
C. Is 0.02 AULC-AUPRC a defensible minimum effect, and how many evaluation seeds are needed for power given seed SD around 0.15?
D. One genuinely novel element that could raise novelty without post-hoc risk.
E. Anything in your last plan you now think is wrong.
