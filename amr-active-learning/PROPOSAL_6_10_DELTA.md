# Delta: user proposal §6–10 (received 6:29 PM IST, 15 Nov 2026) vs PLAN_v1.md

Prepared 15 Nov 2026 (IST) by Grok. PLAN_v1.md is **unchanged** (sha256 d54f0c58…b216). Everything here is held for PLAN_v2, which follows the Argon critique.

Source text: `USER_PROPOSAL.md`, section "SECTIONS 6–10", verbatim. New references used here were verified this session: Bahri 2022, Munjal 2022, Lüth 2023 and McDermott 2024 abstracts via the arXiv API (`lit/arxiv_abstracts_delta.txt`), and Saito & Rehmsmeier 2015 via Crossref. No AL result exists yet.

Target-test prevalence P(R) of the provisional confirmatory units, from label counts (`data/` audits; whole clade before the 70/30 split):

| Pair | Eligible target clades: P(R) |
|---|---|
| E. coli–cipro, BV-BRC subset | clade_2 0.355; clade_3 0.385; val 0.449 |
| K. pneumoniae–gentamicin | clade_1 0.374; clade_2 0.457; clade_3 0.592; clade_4 0.653; val 0.341 |
| S. enterica–cipro | clade_1 0.541; clade_2 0.144; clade_3 0.043 (47 R / 1,037 S) |

So prevalence across units runs from 4.3% to 65.3%.

---

## (a) Already covered in PLAN_v1

| Proposal element | Where in PLAN_v1 |
|---|---|
| Committee uncertainty U(x) from mean probability plus disagreement | §3.2(a): BALD/mutual information = entropy of the mean minus mean member entropy (it captures both) |
| Mechanism disagreement M(x) against a calibrated determinant-based probability | §3.2(c): d(x) = \|p̄ − π_K\|, with π_K estimated on source labels |
| Batch-diversity facility-location term with exp(−d/τ) similarity | §3.3 FL term, sᵢⱼ = exp(−dᵢⱼ/σ); σ = median pool distance (fixed rule, not tuned) |
| Greedy selection | §3.3 lazy greedy |
| Weights set in advance; never tuned on target-test labels | §3.3 fixed constants; §5.2 rules 2 and 5 |
| "Novelty caution": equation ≠ evidence; ablations decide | §2 (no result yet), §5.1 ablations, K6 |
| Step 1: released group definitions as source/target | §4.1 Yu clade splits |
| Step 2: target labels hidden except selected isolates; genomes usable | §5.2. PLAN_v1 is stricter: test genomes are also excluded from every unsupervised step |
| Primary setting: label within the new lineage, test on separate isolates of that lineage | §5.2 rule 1: grouped 70/30 pool/test inside each target clade |
| Repeat over clade-held-out splits and seeds; paired comparisons; intervals; across-group variation | §5.4: 11 units × 20 seeds, hierarchical (clade-aware) bootstrap, paired sign-flip test |
| Six baselines: random / uncertainty-only / committee-only / diversity-only / uncertainty+diversity / full | B1 random; B3 margin (for binary labels, margin and predictive entropy give the same ranking); B4 BALD = committee disagreement; B7 Coreset, B2 and B10 PARNAS = diversity-only; B12 Cluster-Margin and ablation A1 (β = γ = 0, uncertainty-weighted facility location) = uncertainty + diversity; LICA = full. PLAN_v1 also has EPIG, BADGE, TypiClust, power-BALD and "phenotype all VUS carriers" |
| Brier score; sensitivity for resistant isolates; AUROC | §5.3 secondary endpoints |
| Labels needed to reach a target | §5.3: labels to 50% gap closure |
| "If full ≤ uncertainty+diversity, revise; do not hide the ablation" | H4 (full vs A1) and K6 (A4 no-residualisation) |
| Manageable models; no DNA-Transformer/GNN reproduction in the core | §3.1: LightGBM + L2-logit committee |
| 2-student split (biology/data vs AI/experiments; both review splits) | §6: Student A data/catalogue, Student B AL engine/statistics |
| Weeks 1–2 data feasibility and go/no-go; freeze tasks before comparing | §8 weeks 1–2 (K1 gate, pair freeze), week 9 freeze tag |

## (b) In the proposal but missing or different in PLAN_v1 → adopt in PLAN_v2

1. **Genomic-novelty term N(x)** (distance to the already-labelled set) as an explicit signal. PLAN_v1 has it only implicitly (FL term; Coreset baseline). **Adopt as ablation A12** (add δ·Ñ to LICA), not as a core term (reason in (c)3).
2. **Jaccard rule.** PLAN_v1 ablation A6 uses feature-Jaccard similarity but does not say that it is a proxy. **Adopt the wording:** "pangenome Jaccard distance is a proxy and is not equivalent to phylogenetic distance". Trees are released for all five species, so the primary arm always uses patristic distance.
3. **Budgets 10, 25, 50, 100, 200.** PLAN_v1 evaluates every 10 labels up to 100, and reaches 200 only through K3. **Adopt** reporting checkpoints at {10, 25, 50, 100, 200}, run to 200 (b = 10, 20 rounds). The primary AULC window stays at 0–100, pre-specified. 200 is a secondary window, because the E. coli target pools are only about 353–400 isolates (70% of 504–572), so 200 labels is 50–57% of the pool. Late in the curve every strategy converges on the pool's own ceiling. Compute rises from about 220 to about 330 core-h (extrapolated from the synthetic-label timing; unverified for other species).
4. **Curated determinant predictor as its own resistance-prediction reference arm**: rule-only classifier performance on each target test set. This is missing from PLAN_v1 as a reported reference. **Adopt** (reference R0). It uses the three-state call: U? isolates are reported as "uncertain", never as S.
5. **Secondary transfer experiment** (acquire in target clade A, evaluate on a different untouched clade B). Missing. **Adopt as exploratory secondary:** for each pair, A → B over the eligible clades, B's labels never acquired. Not in the Holm family.
6. **Extra metrics: MCC, balanced accuracy, calibration error (ECE), false-susceptible rate (FSR).** PLAN_v1 has sensitivity/specificity and Brier only. **Adopt all as secondary.** FSR = resistant test isolates predicted S / all resistant test isolates (= 1 − sensitivity at the threshold), reported as the safety outcome. The threshold is fixed from source-only calibration before acquisition. If any reject option is ever used, coverage is reported alongside FSR, so a low FSR cannot come from abstaining.
7. **Labels-to-target definition.** The proposal's "pre-defined performance target" is an absolute target; PLAN_v1 uses 50% gap closure (relative to the source-only → ceiling gap). **Adopt both, pre-specified:** labels to 50% gap closure (primary form, comparable across units), plus labels to reach the source-pool cross-validated AUROC (absolute form).
8. **Weight selection by "separate source-domain validation simulations".** PLAN_v1 uses a separate development pair. **Adopt as the primary tuning route:** pseudo-target simulations among source clades only (hold one source clade out as a pseudo-target, as in our Study B design). It needs no target labels and does not burn an organism–drug pair. The development pair stays as an independent check.
9. **Group-aware / distributionally robust classifier as a separate modelling baseline** (optional). Missing. **Adopt as optional extension E1**, framed as a baseline, not an assumed improvement. It must not drop lineage-associated features wholesale (user rule).
10. **Foundation-model comparison as extension.** Agreed: extension E2, only if compute allows.
11. **"At least five outer splits where lineages support them."** PLAN_v1 has 11 units in total, but per pair only K. pneumoniae–gentamicin has 5 eligible target clades; E. coli–cipro and S. enterica–cipro have 3 each under the ≥40 R / ≥40 S rule. The 20 within-clade seeds are not independent outer splits. **Adopt the wording:** ≥5 outer splits where supported. Pairs with 3 are reported as a limitation. The eligibility rule is not loosened just to reach 5.
12. **Week-13 "independent cohort if data access permits".** Missing. **Adopt only with an open-data condition:** no sign-up and no data-access request without the user's OK (standing rule). Otherwise skip.
13. **Weeks 5–6 reproduce LR, LightGBM and RF as classifier baselines.** PLAN_v1 dropped RF from the committee (timing pilot: RF-300 took 23.9 s per fit on 1 core, against 2.1 s for LightGBM). **Adopt RF as a source-only baseline classifier** (one fit per unit, cheap) while keeping it out of the per-round committee except in ablation A11.
14. **Novelty-audit search list.** PLAN_v1 §7.3 lists Google Scholar, IEEE Xplore and Scopus. **Adopt** the proposal's PubMed, Crossref, Semantic Scholar, Google Scholar, IEEE Xplore and conference proceedings, plus its four query themes (WGS-to-AST AL; phylogeny/clade-aware batch query; mechanism-disagreement selection for AMR; AL under distribution shift in bacterial genomic prediction), with the closest-paper record (method, dataset, how the evaluation differs). Status this session: Europe PMC (which includes PubMed records), arXiv and web searched. Crossref and Semantic Scholar were used for metadata checks only. **Google Scholar and IEEE Xplore were not searched systematically** (the IEEE page fetch returned empty). Wu et al. 2010 is still unread.
15. **Venues.** The proposal names Bioinformatics Advances, BMC Bioinformatics, Microbiology Spectrum and IEEE BIBM; PLAN_v1 names only an IEEE 5–6-page paper. **Adopt the list.** IEEE BIBM best fits the user's IEEE, about 5-page preference, but BIBM page limits and deadlines are **unverified**.
16. **Explicit weeks 1–2 novelty audit.** PLAN_v1 schedules data gates but not the audit. **Adopt.**

## (c) Proposal elements to reject or change, with reasons

1. **Primary endpoint: AUPRC-vs-budget AUC → keep AUROC-AULC as primary; make AUPRC-AULC the key secondary, reported per unit.**
   - AUPRC's chance level equals prevalence, and target prevalence across our units runs from 0.043 to 0.653 (table above).
   - Our primary inference pools paired differences across 11 units (sign-flip test on unit means). AUPRC differences are not on a common scale across units, so a 4%-prevalence clade and a 65% clade would be weighted by metric scale rather than by evidence.
   - McDermott et al. 2024 (NeurIPS) argue that AUPRC is not generally superior under class imbalance and can favour improvements in subpopulations with more frequent positives. The counterpoint is Saito & Rehmsmeier 2015 (PLOS ONE), who argue that PR plots are more informative on imbalanced data.
   - Within one unit the test set is fixed, so paired AUPRC differences are valid there. We therefore report AUPRC per unit and as AUPRC lift over prevalence, and we pair it with FSR for the resistant-class focus.
   - Balanced decision: AUROC is primary for the pooled confirmatory test because it is prevalence-invariant. The resistant-class safety question is answered by FSR and sensitivity, not by AUPRC.
2. **The proposal's F(Q) lacks any term that targets lineage–allele confounding. Keep PLAN_v1's residualised D-optimal contrast term.**
   - On submodularity, the proposal's own F(Q) is fine: Σ_{x∈Q}[αŨ + βM̃ + δÑ] is modular, and γ·FL is monotone submodular. With α, β, δ, γ ≥ 0, normalised signals ≥ 0, and signals held fixed within a round, F is monotone submodular, so greedy keeps the (1−1/e) per-round guarantee (Nemhauser et al. 1978).
   - Caveats:
     - (i) The guarantee needs every weight and signal ≥ 0. A signed or z-scored normalisation of Ũ, M̃ or Ñ breaks monotonicity, so normalise to [0, 1] by min-max within the round.
     - (ii) It holds per round only. Weights change after refits, and no adaptive guarantee is claimed.
     - (iii) The modular part grows linearly in |Q| while FL saturates, so the relative influence of γ changes with batch size. That is a further reason to fix b before tuning anything.
     - (iv) The proposal's FL sums over the pool but takes the max over Q only. Include the already-acquired set (max over Q ∪ Aᵣ), as PLAN_v1 does; otherwise later rounds re-cover regions that are already labelled. The modified F is still monotone submodular in Q.
   - Adding PLAN_v1's log-det contrast term D keeps the full objective monotone submodular.
3. **N(x) as a core additive term → ablation only.** Under lineage shift, at round 0 every target isolate is far from the source-labelled set, so Ñ is nearly constant across the pool and adds little. Later it mostly duplicates the FL term (and Coreset). It also rewards outliers such as low-quality or contaminated assemblies (assembly QC exists upstream: CheckM-filtered in Yu 2025). Kept as ablation A12.
4. **M(x) as a single calibrated probability → three-state catalogue call.** A determinant-based probability needs a value for isolates whose variants are unlisted or ungraded. Mapping them to "no determinant, hence low P(R)" would treat unlisted variants as neutral, which the user's rules forbid. PLAN_v1's R⁺/N/U? scheme sends U? into the contrast term instead, and calibrates π_K on source labels only (leakage-free).
5. **Additive weights α, β, δ, γ (four constants) → PLAN_v1's two constants (β, γ) with multiplicative uncertainty weighting.** Fewer free constants means less tuning burden and less risk of overfitting to the development data.
6. **"20% relative improvement in AUPRC-AULC vs random" as the pre-registered target → replace with a minimal important difference on the primary endpoint (ΔAULC-AUROC ≥ 0.01) plus gap closure; report the 20% figure descriptively only.**
   - Arithmetic: the area under a learning curve includes the shared starting level, the source-only model at budget 0. A 20% relative gain on the whole area requires an average gain over the whole curve of at least 20% of the random arm's mean level. For example (illustrative arithmetic, not data), if random averaged AUPRC 0.5 over the window, LICA would need +0.10 averaged over every budget, including the earliest ones.
   - Literature (abstracts verified): Bahri et al. 2022 found that on 69 tabular OpenML-CC18 datasets "the classical margin sampling technique matches or outperforms all others". Munjal et al. 2022 report "inconsistent gain over random sampling baseline" and "marginal or no advantage" under strong regularisation. Lüth et al. 2023 describe the AL literature as "inconsistent and contradictory" because of evaluation pitfalls.
   - In our setting random target labels are themselves powerful, because they directly fix label shift (Yu et al. 2025 show biased source sampling is what breaks models).
   - So a 20% relative AULC gain over random is very unlikely to be a fair bar. As a primary success criterion it invites post-hoc reinterpretation. The proposal itself calls it ambitious and not a publication criterion.
7. **"Freeze … label budgets" in weeks 3–4 and the "Statistical and external validation" heading in week 13.** Keep PLAN_v1's later freeze (week 9, after the development pair and power estimate), with tasks and budgets frozen by week 4 as the proposal says. Rename week 13 to "statistics and error analysis", because no clinical or external validation claim is possible from a retrospective simulation.
8. **Comparison count.** The proposal compares six approaches; PLAN_v1 compares 13 baselines plus ablations. Keep the larger set, because Bahri 2022 and Munjal 2022 show that weak baseline sets inflate AL gains. Inference stays restricted to the four pre-registered Holm hypotheses, so the extra arms add no multiplicity to the confirmatory family.

---
Files: `USER_PROPOSAL.md` (now contains §6–10 verbatim), this file, `PLAN_v1.md` (unchanged). New verified references to add to `refs.bib` in v2: McDermott et al. 2024 (arXiv:2401.06091, NeurIPS 2024 per authors) and Saito & Rehmsmeier 2015 (doi 10.1371/journal.pone.0118432). Bahri, Munjal and Lüth are already in refs.bib.
