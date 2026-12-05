This pilot succeeded as an engineering shakedown (AMRFinderPlus throughput verified, CELF staleness bug caught by unit tests, runtime comfortable), but it is **not** a valid scientific test of LineageGuard-AL yet. Right now you are evaluating an inverted/mis-parsed split (`"training"`), on a drug that failed your headroom gate, using a catalogue proxy that cannot see the primary resistance mechanism, with unstable learning curves driven by extreme sample leverage and a frozen feature filter.

---

### (a) Validity of `"training"` as a Pseudo-Target, `val`, and Go/No-Go Arithmetic

**1. Using `"training"` as a pseudo-target is a design and data-parsing defect.**

* **Partition label $\neq$ phylogenetic clade:** In the *E. coli* split TSV, `"training"` and `"val"` are partition names, whereas `clade_2` and `clade_3` are phylogenetic lineages (cf. clade-structured AMR evaluation in Yu, Wheeler & Barquist, 2025, `doi:10.1371/journal.pbio.3003539`). Holding out `"training"` and training on `clade_2 + clade_3` inverts the source-to-target transfer topology.
* **The $\sigma$ collapse confirms structural degeneracy:** Median pool Hamming distance drops from $0.26\text{--}0.30$ on `clade_2` to $0.003\text{--}0.058$ on `"training"` (a $5\times\text{--}100\times$ collapse). Either `"training"` is dominated by a tightly clonal subpopulation in the selected SNP space, or the $L_0$-frozen feature filter selected SNPs that are mostly monomorphic inside `"training"`. Either way, the facility-location distance kernel collapses and no longer models cross-lineage genomic diversity.
* **Near-i.i.d. ceiling behavior:** Random sampling jumps from $B_0 = 0.611 \pm 0.118$ to $B_{50} = 0.954 \pm 0.022$ ($+0.343$). When 50 uniform draws approach ceiling, active acquisition adds sampling bias (Farquhar, Gal & Rainforth, 2021, `arXiv:2101.11665`) without room to beat random.

**2. Do NOT blindly replace `"training"` with `val`.**
`val` is also a split label, not a verified monophyletic clade. Inspect the TSV and map every genome to its actual phylogenetic clade or genetic cluster (e.g., via core-SNP clustering, Mash `doi:10.1186/s13059-016-0997-x`, or PopPUNK `doi:10.1101/gr.241455.118`). Your pseudo-targets must be genuine genetic clusters, consistent with your BioProject audit decision.

**3. Treatment in go/no-go arithmetic:**

* **Neither finished split enters a qualified go/no-go decision.** Ciprofloxacin already failed the pre-registered headroom gate ($0.081 < 0.10$) and ran with a near-inert catalogue proxy, so the entire *E. coli*–ciprofloxacin run is strictly **shakedown / diagnostic**.
* **Do not hide `"training"`.** Retain its numbers in a disclosed *"Mis-parsed / Non-Clade Split Audit"* table, citing the pre-outcome structural defects (partition label, $\sigma$ collapse) rather than LICA's $-0.033$ loss. Only verified clades (`clade_2`, `clade_3`, and properly reconstructed genetic clusters) belong in advisory LOCO summaries.

---

### (b) Headroom Failure, Oracle Definition, and Non-*E. coli* Pairs

**1. Why every *E. coli* pair failed the pre-registered gate—two separate causes.**

* **True saturation (gate worked as intended):** Ampicillin (zero-shot nAUPRC $0.936$, augmented gap $0.006$), cefotaxime ($0.869$, $-0.002$), ceftazidime ($0.827$, $0.019$), trimethoprim ($0.822$, $0.017$), tobramycin ($0.723$, $0.039$), and amoxicillin-clavulanic acid ($0.481$, $0.004$) have almost zero headroom even when *all* target-pool labels are added to the source model. No active learner can deliver $\ge 0.10$ nAUPRC where the full-pool ceiling is below $0.04$.
* **Flawed oracle definition:** On 6 of 7 pairs, `within-clade-CV` is *worse* than zero-shot ($-0.039$ to $-0.215$). That is a methodological bug in the gate itself: a within-clade-only oracle discards $n_S \approx 1{,}500+$ source genomes and is therefore data-starved. Because LineageGuard-AL trains on $L_0 \cup A_r$, its true asymptotic ceiling as $B \to \vert{}U\vert{}$ is the **augmented oracle** ($L_0 \cup U$), not $U$ alone.

**2. Is the augmented gap a legitimate pre-registrable alternative?**

* **Mathematically, yes**—`nAUPRC(L0 U U) - nAUPRC(L0)` $\ge 0.10$ (paired with your existing zero-shot windows: AUROC $\in [0.58, 0.88]$, nAUPRC $\in [0.15, 0.85]$) is the right transfer-headroom oracle.
* **Procedurally, only for UNSEEN species/pairs.** Because you have already inspected the *E. coli* headroom table and seen that ciprofloxacin ($0.172$) is the sole survivor, retroactively applying the augmented gate to *E. coli*–ciprofloxacin is post-hoc gate revision. Freeze `augmented gap >= 0.10` now as part of your logged v5.1 amendment **before** computing headroom on *K. pneumoniae* or *S. aureus* (and before touching any confirmatory clade $T$). Keep *E. coli*–ciprofloxacin permanently labelled as exploratory/shakedown.

**3. Must you move to non-*E. coli* pairs before a qualified go, and what to fetch?**
**Yes.** Across species, AMR predictability and cross-clade transfer vary sharply with open-genome diversity and mechanism architecture (Hicks et al., 2019, `doi:10.1371/journal.pcbi.1007349`; Yu et al., 2025, `doi:10.1371/journal.pbio.3003539`). Relying on a single *E. coli* drug with a broken proxy cannot support a qualified go.

Fetch from public repositories (once approved):

1. The *K. pneumoniae* and *S. aureus* feature matrices, phenotype tables, and phylogenetic clade assignments from Yu et al. (2025) Mendeley Data (`doi:10.17632/zs2mbjv7dn.3`).
2. All candidate drug pairs in those two species that satisfy minimum clade-size eligibility—**do not pre-select only gentamicin and erythromycin without running the locked augmented-gap screen prospectively across all eligible pairs**.
3. The corresponding public genome assemblies (e.g., BV-BRC / NCBI GenBank accessions) for the passing pilot pairs so you can run real AMRFinderPlus 4.2.7 (`--organism`). Based on your Days 1–2 benchmark ($11.8\text{--}31.9\text{ s/genome}$, 8-way parallel), annotating a 2,000–4,000 genome pilot subset will take only ~1.5–4.5 hours.

---

### (c) Catalogue Proxy and Ciprofloxacin

**1. How badly does the proxy + ciprofloxacin gut the catalogue term?**
**Severely—it effectively turns off the domain-specific half of LICA v5.**

* High-level fluoroquinolone resistance in *E. coli* is predominantly driven by chromosomal point mutations in the quinolone resistance-determining regions (QRDRs) of `gyrA` and `parC`; acquired plasmid genes (`qnr`, `aac(6')-Ib-cr`, efflux) typically confer lower-level resistance or facilitate mutational selection (Hooper & Jacoby, 2015, `doi:10.1111/nyas.12830`).
* Because `gyrA` and `parC` are core housekeeping genes present in virtually all *E. coli* genomes, a pangenome gene-presence/annotation proxy cannot distinguish wild-type from QRDR-mutant alleles. Feldgarden et al. (2021, `doi:10.1038/s41598-021-91456-0`) explicitly highlight that general annotation pipelines diverge from AMRFinderPlus BlastRules and that AMR point mutations (`POINT` subtype) are only called when `--organism` is supplied.
* As a result, most ciprofloxacin-resistant isolates without plasmid `qnr` genes fall into `U?` (unlisted/no-hit), starving the three-state catalogue disagreement term of contrast. Right now you are mostly testing rank-normalised EPIG (Bickford Smith et al., 2023, `arXiv:2304.08151`) plus SNP-Hamming facility location (Nemhauser, Wolsey & Fisher, 1978, `doi:10.1007/BF01588971`; Leskovec et al., 2007, `doi:10.1145/1281192.1281239`).

**2. Requirements for a qualified pilot:**

* **Real AMRFinderPlus 4.2.7 with `--organism` is mandatory.** Given your verified ~185 MB peak RSS and 8-core wall time, there is no engineering justification for keeping a broken proxy in a qualified pilot.
* **Include at least one primarily gene-mediated / multi-determinant drug** (for example, aminoglycoside or macrolide pairs if they clear the prospective headroom screen in *K. pneumoniae* or *S. aureus*). On a purely chromosomal point-mutation drug with real AMRFinderPlus, `gyrA`/`parC` calls can be so predictive that catalogue–model disagreement is sparse; on gene-mediated or multi-mechanism drugs in open-genome pathogens (Moradigaravand et al., 2018, `doi:10.1371/journal.pcbi.1006258`; Hicks et al., 2019, `doi:10.1371/journal.pcbi.1007349`), uncatalogued gene variants, regulatory/copy-number effects, and novel plasmid combinations generate genuine disagreement while strictly preserving `U?` as unknown rather than neutral.

---

### (d) Diagnosing Unstable Learning Curves on `clade_2` and Pre-Registrable Repairs

Look closely at three anomalies in the `clade_2` data: (i) **zero-shot $B_0$ itself has SD $0.163$** (`0.430 ± 0.163`) even though no target labels have been acquired yet, (ii) random $B_{50} - B_0$ has SD $0.220$ with two negative seeds (`-0.211`, `-0.073`), and (iii) arms suffer violent round-to-round inversions (margin hits `-0.100` at $B=10$; TypiClust jumps `0.695` at $B=10$ then crashes to `0.239` at $B=20$).

**Root-Cause Diagnosis (ordered by likelihood):**

1. **Test-set/prevalence volatility across seeds (`n_pool` $521\text{--}579$, `n_test` $251\text{--}309$):** The varying `n_test` sizes prove that each seed draws a different test subset (likely unstratified or sub-cluster-level). Because PR-based metrics depend strongly on positive prevalence $\pi$ and exhibit a skew-dependent unachievable region (Boyd et al., 2012, `arXiv:1206.4667`; Saito & Rehmsmeier, 2015, `doi:10.1371/journal.pone.0118432`), shifting $\pi$ across seeds explains why even $B_0$ swings by $\pm 0.163$. Note also that standard linear normalization $(\text{AUPRC} - \pi)/(1 - \pi)$ goes negative (e.g., `-0.100`) whenever a miscalibrated model ranks positives worse than chance.
2. **Excessive per-sample leverage from $W = n_S / m_0$ in small-leaf LightGBM:** With $n_S = 1{,}535$ and $m_0 = 100$, every single acquired target genome carries weight $W = 15.35$. At $B=10$ or $B=20$, one or two borderline/noisy genomes—especially those cherry-picked near the boundary by margin sampling—exert the weight of $15\text{--}30$ source genomes. In small-leaf gradient-boosted trees (Ke et al., 2017, `doi:10.5555/3294996.3295074`), that single outlier can hijack an early split and invert test predictions. Heavy upweighting of actively sampled points is a known variance amplifier (Farquhar et al., 2021, `arXiv:2101.11665`).
3. **Frozen $L_0$-only feature filter (logged deviation):** Freezing feature selection on $L_0$ blinds the model to `clade_2`-specific resistance markers. When you then inject 10–50 target genomes weighted at $15.35\times$, LightGBM can only fit them by splitting on **spurious source-selected lineage SNPs** that correlate with those 10–20 target labels by chance—producing overfitting spikes and sharp non-monotonic drops (`0.695 -> 0.239`).
4. **Likely mechanical/implementation bugs to check immediately:**
* *Unstratified early stopping:* If LightGBM uses an internal random validation split from $L_0 \cup A_r$ for early stopping, 1–2 target genomes weighted at $15.35\times$ landing in the validation fold can prematurely halt boosting at different tree counts each round.
* *Class-imbalance edge cases at $B=10$:* Check whether `scale_pos_weight` or `sample_weight` behaves pathologically when $A_1$ ($B=10$) contains zero or one resistant/susceptible isolate.
* *Pairwise alignment check:* Confirm that all 5 arms share the *exact* same `test` and `pool` indices within each seed.



**Pre-Registrable Repair List (zero peeking at confirmatory $T$; calibrate only on source-LOCO diagnostics):**

* **Fix mechanical variance first (0 hyperparameters):** Disable noisy internal early stopping in favor of a fixed, regularized `n_estimators` + `learning_rate` schedule; enforce identical stratified pool/test splits across all arms per seed (controlling test prevalence $\pi$ while respecting sub-clusters if clustered); verify `B=10` single-class safety.
* **Restore $L_0 \cup A_r$ feature selection (or pre-registered union):** Refit the filter on $L_0 \cup A_r$ each round using weighted statistics as PLAN_v5 specified, or take the union of source-selected features, real AMRFinderPlus features, and high-variance target-pool features (unsupervised—no target labels needed).
* **Stabilize the learner and bound target leverage:** Replace a single small-leaf LightGBM fit with a **small bagged ensemble** (e.g., 5–10 LightGBM models with different row/feature subsamples, averaged for prediction and reused for EPIG posterior variance; Bickford Smith et al., 2023, `arXiv:2304.08151`), and cap per-sample weight or ramp target weight smoothly with $B$ (e.g., total target mass $\alpha(B) = B / (B + m_0)$ with a hard per-sample leverage cap, locked before the qualified pilot).

---

### (e) Advisory Reading of the PARTIAL Numbers

> **STATUS: ADVISORY / DIAGNOSTIC ONLY — NOT A QUALIFIED GO/NO-GO.**
> These numbers come from a pair that failed the pre-registered headroom gate, used a near-inert catalogue proxy, includes an invalid `"training"` split, and is missing `clade_3`.

**On `clade_2` (5/5 seeds):**

* **Encouraging stability at $B=50$:** LICA v5 reaches $B_{50} = 0.668 \pm 0.115$ (gain $+0.237 \pm 0.063$), compared with random ($0.499 \pm 0.111$, gain $+0.069 \pm 0.220$), margin ($0.465 \pm 0.242$, $+0.035 \pm 0.166$), and TypiClust ($0.518 \pm 0.238$, $+0.088 \pm 0.110$). LICA's $B_{50}$ gain SD ($0.063$) is $3.5\times$ smaller than random's ($0.220$), and margin's failure aligns with low-budget active-learning theory where pure uncertainty sampling underperforms diversity/typicality coverage (Hacohen, Dekel & Weinshall, 2022, `arXiv:2202.02794`).
* **Fragile AULC advantage:** The seed-level `LICA - random` AULC vector (`-0.006, +0.445, +0.090, +0.034, -0.122`; mean $+0.088$) is **carried entirely by one outlier seed (`+0.445`)**. Across the other four seeds, the mean difference is $-0.001$ (median across all five is $+0.034$), and LICA loses on 2 of 5 seeds. Against TypiClust (`0.482 ± 0.258` vs `0.527 ± 0.176`), the $+0.045$ mean difference is buried inside noise.

**On `"training"` (5/5 seeds):**

* All active arms lose modestly to random (`random 0.893` vs `LICA 0.860`, paired mean $-0.033$, losing on 4/5 seeds), while every arm converges to $0.921\text{--}0.966$ at $B=50$. This confirms a near-i.i.d. ceiling regime where coverage/uncertainty selection cannot beat uniform sampling.

**What we can conclude now vs. what must wait:**

* **Now:** Pure margin sampling is actively harmful in this low-budget regime; model/split variance is currently too high to separate coverage methods cleanly; the `"training"` split is invalid.
* **Must wait for `clade_3`:** Whether `clade_2`'s high random SD ($0.220$), non-monotonic jumps, and LICA's tighter $B_{50}$ stability replicate on a second genuine clade—and whether peak RSS clears your $2.5\text{ GiB}$ engineering gate. Even after `clade_3` finishes, **no go/no-go verdict can be declared** until a qualified, real-AMRFinderPlus pilot runs on pairs with verified headroom.

---

### (f) Ranked Next Actions, Iteration Decision, and Honest Supervisor Strategy

| Rank | Action | Expected Effect on (i) Real Pre-Registrable Positive Result | Expected Effect on (ii) Novelty |
| --- | --- | --- | --- |
| **1** | **Let `clade_3` finish** (~10–15 min remaining) and capture final peak RSS. | **Low** (diagnostic only), but preserves full-reporting integrity and finishes the engineering gate. | **None** directly; prevents accusations of early stopping. |
| **2** | **Audit `"training"`/`val` provenance & fix `clade_2` variance bugs** (early stopping, `n_test` stratification, `L0 U A_r` filter refit, bagged LightGBM / leverage cap). | **High.** Cutting random SD from $0.220$ and removing single-split crashes dramatically improves statistical power without peeking at $T$. | **Medium.** Clean low-budget tree-ensemble stabilization is essential for reproducibility. |
| **3** | **Use your ONE logged design iteration (PLAN_v5.1) as a single locked bundle** BEFORE touching new species: (a) switch headroom gate to `augmented gap >= 0.10`, (b) require real AMRFinderPlus 4.2.7 (`--organism`), (c) enforce verified genetic-cluster splits, (d) include the variance/filter fixes from #2. | **Very High.** Eliminates all four structural defects simultaneously without iterative p-hacking. | **High.** Preserves strict pre-registration credibility for *Bioinformatics* / *TCBB*. |
| **4** | **Fetch public Yu et al. (2025) *K. pneumoniae* & *S. aureus* data + assemblies** (`doi:10.17632/zs2mbjv7dn.3`), run prospective v5.1 headroom screen, and run real AMRFinderPlus on passing pilot pairs. | **Very High.** Moves evaluation onto pairs with genuine $\ge 0.10$ transfer headroom and active catalogue signal. | **Very High.** Multi-species evaluation with real `POINT`+gene AMR calls is the difference between a toy ML script and a microbial-genomics methods paper. |
| **5** | **Run the qualified source-LOCO pilot with a catalogue ablation arm** (`LICA v5` vs `LICA-no-catalogue` vs `TypiClust` vs `margin` vs `random`). | **Medium–High** (provides the true go/no-go signal). | **Critical.** Isolates whether your three-state `U?`-safe catalogue disagreement term actually adds value over generic EPIG + facility location. |

**Should you allow the plan's one logged design iteration?**
**Yes—spend it once, right now, as the locked v5.1 bundle above, strictly before screening *K. pneumoniae* or *S. aureus* and strictly before touching any confirmatory target clade $T$.** Do not spend it piecemeal across multiple rounds of peeking.

**What to tell a supervisor who wants only positive numbers (honest options only):**

1. **Frame the *E. coli* pilot as a risk-saving diagnostic success (Recommended):** Show the completed engineering gates (AMRFinderPlus 11–12 h vs 35 h gate; CELF bug caught; runtime clean) and present the exact evidence that 6/7 local *E. coli* pairs are already near-ceiling ($<0.04$ augmented gap) and ciprofloxacin's chromosomal mechanism renders the pangenome proxy inert. Make the case plainly: *"Running a confirmatory test on saturated *E. coli* pairs with a proxy guarantees either a null result or desk rejection; approving the public *K. pneumoniae* / *S. aureus* Mendeley data + real AMRFinderPlus now is the only rigorous path to a defensible positive result."*
2. **Show the honest partial signal without overselling it:** Point to `clade_2`'s $B_{50}$ stability (`+0.237 ± 0.063` vs random `+0.069 ± 0.220` and margin's collapse) as *advisory* evidence that phylogenetic coverage helps prevent catastrophic failures, while explicitly disclosing the 2 losing seeds, the `"training"` ceiling loss, and the proxy limitation.
3. **Have a dignified fallback if external data is refused:** If the supervisor blocks fetching *K. pneumoniae* / *S. aureus*, propose an honest **benchmark + failure-mode analysis** thesis: show *why* naive active learning (especially margin sampling) fails under bacterial clade shift, quantify when transfer headroom does/does not exist across *E. coli* drugs, run real AMRFinderPlus on local *E. coli* assemblies to properly test the catalogue term, and report all nulls transparently. Never suppress nulls, prune pairs post-hoc, or tune on $T$.

---

### (g) "Do This Next" Checklist & Bugs / Protocol Deviations Log

#### Bugs and Protocol Deviations to Fix or Disclose

| Issue | Type | Status / Impact | Required Action |
| --- | --- | --- | --- |
| **`"training"` selected as pseudo-target clade** | Bug (data-parsing) | **Critical.** Not a phylogenetic clade; inverts LOCO direction; $\sigma$ collapses $5\times\text{--}100\times$. | **Fix & Disclose.** Replace split-label auto-selection with verified genetic clusters; keep `"training"` reported in an excluded-split audit table. |
| **Feature filter fit only on $L_0$ (not $L_0 \cup A_r$)** | Protocol deviation | **High.** Blinds classifier to clade-specific markers; forces weighted target labels onto spurious source SNPs. | **Fix & Disclose.** Restore $L_0 \cup A_r$ weighted refit (or pre-registered unsupervised target-variance + AMR union) in v5.1. |
| **Pangenome-annotation catalogue proxy on ciprofloxacin** | Logged substitution | **Critical for validity.** Misses chromosomal `gyrA`/`parC` point mutations; makes catalogue term near-inert. | **Fix & Disclose.** Replace with real AMRFinderPlus 4.2.7 (`--organism`) for any qualified pilot; label cipro proxy run as shakedown-only. |
| **Within-clade-only oracle headroom gate** | Protocol design flaw | **High.** Penalizes transfer tasks by discarding $n_S \approx 1{,}500$ source genomes (produces negative gaps on 6/7 pairs). | **Fix in v5.1 & Disclose.** Freeze `augmented gap >= 0.10` prospectively for unseen species; do not retroactively qualify *E. coli*–cipro. |
| **Variable `n_test` ($251\text{--}309$) and high $B_0$ SD ($0.163$) on `clade_2**` | Potential bug / split design flaw | **High.** Inflates variance across seeds and destabilizes prevalence-sensitive `nAUPRC`. | **Audit & Fix.** Check seed split stratification, prevalence $\pi$, LightGBM early stopping, and identical arm test sets; report per-seed $\pi$. |
| **Extreme per-sample leverage ($W = 15.35$ at $B=10$) in small-leaf LightGBM** | Methodological instability | **High.** Causes single-split inversions (e.g., `-0.100` margin; `0.695 -> 0.239` TypiClust). | **Fix in v5.1.** Bag/ensemble LightGBM + cap per-sample leverage or smooth weight schedule; lock before qualified pilot. |
| **Peak RSS only logged at process exit** | Minor engineering gap | **Low.** Cannot verify memory headroom while `clade_3` is running or if a job OOM-crashes. | **Fix.** Add periodic RSS telemetry per round/seed (e.g., `resource.getrusage` / `/proc/self/status`). |
| **BioProject population 78.4% (< 80% rule) & Mash unavailable** | Logged substitutions | **Low–Medium.** Already properly documented and allowed under PLAN_v5. | **Disclose.** Report BioProject overlap alongside genetic-cluster splits; install Mash if full-genome distances are needed beyond core SNPs. |
