**Choice: (5) Something better — formally close `PLAN_v5.1` as a 0/11 null, and lock a fresh pre-registration (`PLAN_v6.0`) built on the real AMRFinderPlus 4.2.7 output before inspecting a single new number.**

Options (1) and (2) fail on both science and statistics: the v5.1 screen used a name-regex proxy that is unqualified for catalogue-dependent claims, and seeds `{23, 37, 53, 71}` are already burned as descriptive. Re-qualifying pairs on those seeds or that proxy will not survive peer review. Option (3) alone looks like metric-shopping unless tied to a genuinely new feature set, and Option (4) alone keeps the broken single-seed gate whose `+/- 0.15` variance caused the v5.1 failure.

Because AMRFinderPlus 4.2.7 is still running and completely unexamined, you have one clean, legitimate window to lock `PLAN_v6.0` as a confirmatory protocol that fixes the proxy, the seed variance, and the endpoint simultaneously.

---

## Where the Panel Agrees and Disagrees

* **Unanimous agreement:** Close `PLAN_v5.1` cleanly and report the 0/11 stop. Do **not** nudge the 0.88 zero-shot AUROC cap upward (e.g., to 0.90) after seeing meropenem at 0.892; that is textbook post-hoc threshold gaming.
* **Disagreement on priors (Option 4):** *AMR bioinformatics* argues that real AMRFinderPlus 4.2.7 features are mandatory for credibility and that novelty lies in targeting catalogue-discordant or polygenic resistance. *Active-learning methodology* warns that stronger catalogue priors will raise zero-shot baselines and shrink headroom further, potentially leaving too little signal for committee disagreement to beat random sampling. *Pre-registration statistics* insists that whichever prior rule is chosen must be frozen before AMRFinderPlus finishes—no tuning how priors are injected after seeing zero-shot scores.
* **Disagreement on the endpoint (Option 3):** *Active-learning methodology* wants label efficiency (labels needed to reach a target AUPRC) because fixed-budget AUROC hides AL gains under class imbalance and high baselines. *Pre-registration statistics* objects to "labels to reach target AUPRC" as a primary endpoint because runs that never hit the target become right-censored (infinite/undefined). **Joint compromise:** lock **Area Under the AUPRC Learning Curve (AULC-AUPRC)** as primary (bounded, uncensored, directly measures label efficiency across the whole budget), with labels-to-target AUPRC as a secondary endpoint with an explicit censoring rule.

---

## Parameters to Lock Before Any New Number

Commit these to a timestamped repository hash before AMRFinderPlus 4.2.7 completes:

| Parameter | Locked Value / Rule | Rationale |
| --- | --- | --- |
| **Prior & feature spec** | Exact AMRFinderPlus 4.2.7 output mapping (e.g., core vs. plus genes, point mutations, zero-shot prior formulation) | Eliminates post-hoc feature/prior tuning once annotations arrive |
| **Screen seeds** | 5 **fresh** seeds never touched in v5.1 (e.g., `{101, 103, 107, 109, 113}`; explicitly excluding `{11, 23, 37, 53, 71}`) | Fixes the `+/- 0.15` single-seed variance without reusing peeked seeds |
| **Screening gate** | Median across the 5 fresh seeds, computed **strictly inside the training/pool split** (never on the held-out test set); keep zero-shot AUROC cap at `0.88` and augmented-headroom gate at `0.10` | Preserves pre-registration integrity and prevents test-set leakage |
| **Primary endpoint** | Normalized **AULC-AUPRC** over the locked acquisition schedule | Captures label efficiency under class imbalance without right-censoring |
| **Secondary endpoint** | Labels required to reach 90% of full-pool AUPRC (censored runs coded at max budget + 1, analyzed via rank/survival test) | Preserves interpretability for clinical/lab-budget framing |
| **Mandatory baselines** | (a) Uniform random sampling, (b) **lineage-stratified random sampling**, (c) uncertainty sampling without lineage committee | Proves LICA beats *lineage diversity alone*—the main methodological bar for novelty |
| **Budget & batching** | Fixed query schedule (e.g., 5%, 10%, 20%, 30%, 40% of pool) and fixed batch size per round | Prevents stopping at whichever budget looks best |
| **Success criterion** | Pre-specified minimum meaningful gain over the best baseline (e.g., at least `0.02` AULC-AUPRC) with Holm–Bonferroni correction across all passing pairs | Prevents claiming victory on noise or multiple-pair fishing |

---

## Main Failure Mode

**Catalogue ceiling collapse plus a strong lineage-stratified baseline.** Switching from a noisy name-regex proxy to real AMRFinderPlus 4.2.7 will almost certainly *improve* zero-shot resistance prediction on canonical single-locus mechanisms. That can push additional *K. pneumoniae* and *S. aureus* pairs over the 0.88 zero-shot cap or collapse augmented headroom below 0.10, leaving 0 or 1 qualifying pairs. Even on pairs that pass (likely polygenic, porin/efflux-mediated, or discordant phenotypes), **lineage-stratified random sampling** frequently captures most of the empirical gain that lineage-informed active learning aims for—leaving committee disagreement with a real but statistically indistinguishable margin.

---

## Rough Odds of an Honest Positive

**Roughly 15%–35%** for a clean, defensible positive on at least one drug pair (high uncertainty—do not treat these bounds as precise).

* **Why not higher:** Real AMRFinderPlus annotations are likely to compress remaining headroom across the 11 pairs, and beating a lineage-stratified random baseline on genomic AMR data is a genuinely hard bar.
* **Why not lower:** Fixing the single-seed noise with a 5-seed median and moving to AULC-AUPRC removes two artificial handicaps that penalized v5.1, and polygenic/non-canonical resistance pairs retain plausible room for active querying.

If `PLAN_v6.0` still yields a null after proper AMRFinderPlus annotation, that result is itself publishable and defensible: it demonstrates that modern curated AMR catalogues leave too little residual headroom for committee active learning to outperform simple lineage-balanced sampling.
