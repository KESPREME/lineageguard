# Neon 14 cross-check — LineageGuard-AL Plan v4 → v5

Prepared 25 Nov 2026 (IST, Asia/Calcutta) by Grok (research assistant). No AI is an author. Nobody was contacted. No seal was touched. No Canvas or Page was written. No AL result exists yet. Probability figures below are Neon's methodological judgements, not measurements.

**Source.** Gemini Neon (High) review of PLAN_v4, chat https://gemini.google.com/app/96af0503bd531e04, captured to `/workspace/gemini_ask/gemini_response14_neon.md`.

## 0. Clipboard capture

The helper `/tmp/xclipread.py` and the venv `/tmp/v` had been wiped. They were recreated (`python3 -m venv /tmp/v`, `pip install python-xlib`, Xlib CLIPBOARD reader with INCR support, `DISPLAY=:3`). There is no `xclip` and no sudo.

Capture **succeeded**.

| Check | Result |
|---|---|
| Path | `/workspace/gemini_ask/gemini_response14_neon.md` |
| Size | 39,828 bytes / 39,630 characters (UTF-8) |
| Contains `Plan v5` | Yes |
| Contains `facility location` | Yes |

The browser-agent summary in the task brief was treated as authoritative context and matches the captured text on the three structural defects, LICA v5, arms, statistics, pair rules, probability table, title, wording, pilot, and QRPs.

## 1. Citation verification

Every citation Neon listed in the ranked-technique table or closest-work paragraph was checked against `refs.bib` as it stood before this pass, then against the arXiv API (`export.arxiv.org`), Crossref (`api.crossref.org/works/...`), OpenAlex, and, where needed, the official PMLR, ICLR, or UW Minds page. Crossref *query* search was rate-limited (HTTP 429); DOI lookups and the official pages were used instead.

`refs.bib` already contained 15 of the 17 items (all except Kuzborskij & Orabona 2013 and Settles 2009). Several of those already had Crossref or arXiv verification notes from 21 Nov 2026. Neon still marked many of them `UNVERIFIED`. This pass confirms they are real papers. New or completed entries were written back to `refs.bib`.

**CLUE identifier.** `refs.bib` already listed `prabhu2021clue` with `arXiv:2010.08666`, not a conflicting arXiv id. That id is correct: arXiv 2010.08666v3 is “Active Domain Adaptation via Clustering Uncertainty-weighted Embeddings” by Prabhu, Chandrasekaran, Saenko and Hoffman (comment: Published at ICCV 2021). The IEEE proceedings DOI, already accepted in `NEON_CROSSCHECK.md`, was re-verified on Crossref: `10.1109/ICCV48922.2021.00839`, pages 8485–8494. The earlier BAIT mix-up (Neon prompt12 cited `arXiv:2106.15324` for BAIT; the correct BAIT id is `arXiv:2106.09675`) does not apply to CLUE.

| Citation as Neon gave it | Status | Title, authors, year, venue, identifier | Already in `refs.bib`? | Action |
|---|---|---|---|---|
| Kuzborskij & Orabona 2013 (`UNVERIFIED`) | **Verified** (PMLR + OpenAlex; no Crossref DOI) | *Stability and Hypothesis Transfer Learning*; Ilja Kuzborskij and Francesco Orabona; 2013; Proceedings of the 30th ICML, PMLR 28(3):942–950; https://proceedings.mlr.press/v28/kuzborskij13.html | No | Added `kuzborskij2013htl` |
| Settles 2009 (`UNVERIFIED`) | **Verified** (UW Minds handle + TR cover) | *Active Learning Literature Survey*; Burr Settles; January 2009 (updated 9 Jan 2009); University of Wisconsin–Madison, Department of Computer Sciences, Technical Report 1648; https://minds.wisconsin.edu/handle/1793/60660. No Crossref DOI | No (only the 2012 book `settles2012al` was present) | Added `settles2009survey` |
| EPIG, Bickford Smith et al. 2023 (`UNVERIFIED`) | **Verified** (arXiv + PMLR page) | *Prediction-Oriented Bayesian Active Learning*; Freddie Bickford Smith, Andreas Kirsch, Sebastian Farquhar, Yarin Gal, Adam Foster, Tom Rainforth; 2023; AISTATS, PMLR 206:7331–7348; arXiv:2304.08151; https://proceedings.mlr.press/v206/bickfordsmith23a.html | Yes, `bickfordsmith2023epig` (arXiv note only) | Pages, volume and URL added |
| Wei, Iyer & Bilmes 2015 (`UNVERIFIED`) | **Verified** (PMLR page; no Crossref DOI) | *Submodularity in Data Subset Selection and Active Learning*; Kai Wei, Rishabh Iyer, Jeff Bilmes; 2015; ICML, PMLR 37:1954–1963; https://proceedings.mlr.press/v37/wei15.html | Yes, `wei2015submodular` | Re-verification note added |
| Nemhauser, Wolsey & Fisher 1978 (`UNVERIFIED`) | **Verified** (Crossref DOI) | *An analysis of approximations for maximizing submodular set functions—I*; G. L. Nemhauser, L. A. Wolsey, M. L. Fisher; 1978; *Mathematical Programming* 14:265–294; doi:10.1007/BF01588971 | Yes, `nemhauser1978` (already had the DOI) | Re-verification note added |
| Hacohen, Dekel & Weinshall 2022 (`UNVERIFIED`) | **Verified** (arXiv + PMLR page) | *Active Learning on a Budget: Opposite Strategies Suit High and Low Budgets*; Guy Hacohen, Avihu Dekel, Daphna Weinshall; 2022; ICML, PMLR 162:8175–8195; arXiv:2202.02794; https://proceedings.mlr.press/v162/hacohen22a.html | Yes, `hacohen2022typiclust` | Pages and URL added |
| Rincent et al. 2012 (`UNVERIFIED`) | **Verified** (Crossref DOI; already in bib) | *Maximizing the Reliability of Genomic Selection…*; Rincent, Laloë, Nicolas, Altmann, Brunel, Revilla, Rodríguez, Moreno-Gonzalez, Melchinger, Bauer, Schoen, Meyer, Giauffret, Bauland, Jamin, Laborde, Monod, Flament, Charcosset, Moreau; 2012; *Genetics* 192:715–728; doi:10.1534/genetics.112.141473 | Yes, `rincent2012cdmean` | Re-verification note added |
| Akdemir & Isidro-Sánchez 2019 (`UNVERIFIED`) | **Verified** (Crossref DOI; already in bib) | *Design of training populations for selective phenotyping in genomic prediction*; Deniz Akdemir and Julio Isidro-Sánchez; 2019; *Scientific Reports* 9:1446; doi:10.1038/s41598-018-38081-6 | Yes, `akdemir2019selective` | Re-verification note added |
| Prabhu et al. 2021, arXiv:2010.08666 | **Verified**; arXiv id is correct | *Active Domain Adaptation via Clustering Uncertainty-weighted Embeddings*; Viraj Prabhu, Arjun Chandrasekaran, Kate Saenko, Judy Hoffman; 2021; IEEE/CVF ICCV, pages 8485–8494; doi:10.1109/ICCV48922.2021.00839; arXiv:2010.08666 | Yes, `prabhu2021clue` (arXiv only) | IEEE DOI and pages added |
| Bahri et al. 2022, arXiv:2210.03822 | **Verified** (arXiv); no Crossref DOI in this pass | *Is margin all you need? An extensive empirical study of active learning on tabular data*; Dara Bahri, Heinrich Jiang, Tal Schuster, Afshin Rostamizadeh; 2022; arXiv:2210.03822v1 (7 Oct 2022) | Yes, `bahri2022margin` | Re-verification note added |
| Ash et al. 2021, arXiv:2106.09675 | **Verified** (arXiv). NeurIPS 2021 venue still not separately fetched | *Gone Fishing: Neural Active Learning with Fisher Embeddings*; Jordan T. Ash, Surbhi Goel, Akshay Krishnamurthy, Sham Kakade; 2021; arXiv:2106.09675v2 | Yes, `ash2021bait` | Note refreshed; venue caveat kept |
| Ash et al. 2020, arXiv:1906.03671 | **Verified** (arXiv journal-ref: ICLR 2020) | *Deep Batch Active Learning by Diverse, Uncertain Gradient Lower Bounds*; Jordan T. Ash, Chicheng Zhang, Akshay Krishnamurthy, John Langford, Alekh Agarwal; 2020; ICLR; arXiv:1906.03671 | Yes, `ash2020badge` | Re-verification note added |
| Lipton, Wang & Smola 2018, arXiv:1802.03916 | **Verified** (arXiv comment: ICML 2018; already in bib) | *Detecting and Correcting for Label Shift with Black Box Predictors*; Zachary C. Lipton, Yu-Xiang Wang, Alex Smola; 2018; ICML; arXiv:1802.03916 | Yes, `lipton2018bbse` | Re-verification note added |
| Saerens et al. 2002 (`UNVERIFIED`) | **Verified** (Crossref DOI; already in bib) | *Adjusting the Outputs of a Classifier to New a Priori Probabilities: A Simple Procedure*; Marco Saerens, Patrice Latinne, Christine Decaestecker; 2002; *Neural Computation* 14:21–41; doi:10.1162/089976602753284446 | Yes, `saerens2002priors` | Re-verification note added |
| Sener & Savarese 2018, arXiv:1708.00489 | **Verified** (arXiv comment: ICLR 2018 Paper) | *Active Learning for Convolutional Neural Networks: A Core-Set Approach*; Ozan Sener, Silvio Savarese; 2018; ICLR; arXiv:1708.00489 | Yes, `sener2018coreset` | Re-verification note added |
| Angelopoulos et al., arXiv:2208.02814 | **Verified** (arXiv + official ICLR 2024 proceedings page) | *Conformal Risk Control*; Anastasios N. Angelopoulos, Stephen Bates, Adam Fisch, Lihua Lei, Tal Schuster; arXiv:2208.02814 (4 Aug 2022); ICLR 2024, pages 55198–55218 (proceedings date 31 May 2024) | Yes, `angelopoulos2022crc` (arXiv only; venue previously unconfirmed) | Upgraded to ICLR 2024 entry; bib key retained |
| Fannjiang et al. 2022 (`UNVERIFIED`) | **Verified** (Crossref DOI; already in bib, verified 21 Nov 2026) | *Conformal prediction under feedback covariate shift for biomolecular design*; Clara Fannjiang, Stephen Bates, Anastasios N. Angelopoulos, Jennifer Listgarten, Michael I. Jordan; 2022; *PNAS* 119(43):e2204569119; doi:10.1073/pnas.2204569119 | Yes, `fannjiang2022feedback` | Re-verification note added |

None of the 17 items is UNVERIFIED after this pass. Two caveats remain and are written into the bib notes: BAIT's NeurIPS 2021 venue was not re-fetched from the official proceedings; Bahri 2022 has no venue or Crossref DOI in the sources checked today.

Existence of Kuzborskij & Orabona 2013 is confirmed. This pass did not re-read the PDF, so the paper is not a verified source for the specific `init_score` residual-adapter recipe. That recipe is a design choice, cited to the transfer-learning literature, not a copied algorithm from a re-read methods section.

## 2. Three structural claims — arithmetic and file check

### 2.1 Target-label dilution (“at most ~3.2%”)

**Verdict: PARTIAL.** The arithmetic is correct under the stated assumptions. Those assumptions describe PLAN_v4's *primary* W grid, not every update rule already written in v4. The “kills every AL arm” clause is a judgement, not a measurement.

Let source weight be 1 and each acquired target isolate have constant weight W. At batch size |A| the target share of training loss is

    α = (W · |A|) / (n_S + W · |A|).

With Neon's figures n_S ≈ 3,000, |A| = 10, W ≤ 10:

    10 × 10 / (3,000 + 100) = 100 / 3,100 = 0.032258… ≈ 3.2%.

Because the primary grid in PLAN_v4 §2.5 is W ∈ {1, 5, 10}, 3.2% is the *maximum* target mass on that grid at B = 10 when n_S = 3,000. At W = 1 the share is 10/3,010 ≈ 0.33%.

Assumptions and file context:

- n_S ≈ 3,000 is an illustrative large-pair figure, not a measured typical source size. PLAN_v4's timing example uses n_source = 2,000. The eligibility table gives *E. coli*–ciprofloxacin clade sizes clade_2 = 837, clade_3 = 732, val = 642 on the 4,576-genome labelled split. If those full counts were used and one of those clades were the target, n_S would be 3,739, 3,844 or 3,934, and α at W = 10, B = 10 would be 2.60%, 2.54% or 2.48%. After the planned BV-BRC restriction the labelled n is 2,896; clade-level source sizes after that restriction have not been recounted, and are not invented here.
- PLAN_v4 §2.5 already names, as a sensitivity not mixed into the primary “smallest W” rule, the equal-total-mass schedule W = n_source / max(|A_r|, 1). At B = 10 that schedule gives α = 50%, not 3.2%. Neon’s 3.2% figure therefore applies to the primary grid, not to “the plan has no n_S-scaled weight”.
- PLAN_v4 does not set LightGBM `min_child_samples`. The timing pilot (`pilot/timing.py`, `pilot/al_round_bench.py`) calls `LGBMClassifier(..., learning_rate=0.05, num_leaves=31)` without `min_child_samples`. LightGBM’s documented default for `min_data_in_leaf` / sklearn `min_child_samples` is 20. Under that default, a leaf that contains *only* target isolates cannot form until 20 target isolates fall in one split, so it is impossible at B = 10 and tight at B = 50. Mixed source–target leaves are still allowed. LightGBM was not imported in this pass to re-read the default from the installed package.
- Whether this “kills every AL arm in rounds 1–5” is a judgement. The recommendation to replace the raw grid with W = n_S / m_0 and to set small-leaf hyperparameters, locked on source-LOCO random and margin only, is accepted in PLAN_v5.

### 2.2 Holm power trap (2^{-6} = 0.0156 vs 0.05/4 = 0.0125)

**Verdict: PARTIAL.** The two numbers are correct. The claim that PLAN_v4 “cannot” produce a significant Holm test is true only if the p-value fed to Holm is a 6-pair one-sided sign or Wilcoxon test. That is not the only inferential procedure PLAN_v4 already writes down.

    2^{-6} = 1/64 = 0.015625 ≈ 0.0156.
    0.05 / 4 = 0.0125.
    0.015625 > 0.0125.

For a one-sided sign test on N = 6 paired differences, the most extreme result (6/6) has p = 2^{-6}. For the Wilcoxon signed-rank test with n = 6 and no ties, the extreme rank sum is unique among 64 sign patterns, so the one-sided p-value is also 1/64. Those discrete tests cannot beat Holm’s first threshold 0.0125 at N = 6.

What PLAN_v4 actually says (§1, §4.4):

- Confirmatory Holm family is H1–H4 at one-sided α = 0.05, applied to pair-level summaries.
- The **global test** is a hierarchical paired mixed model (random intercepts for pair and clade) *or* a pair-level cluster bootstrap (10,000 draws), to be locked in the freeze file.
- N may be 6 or 8. At N = 8, 2^{-8} = 0.00390625, which *can* beat 0.0125.
- Seeds are averaged first; they are not confirmatory units.
- A Hartung–Knapp interval is already the default pooled interval, and is already described as descriptive support, not a substitute for the pair-level tests.

A mixed model on clade-unit differences, or a bootstrap of continuous pair-level means, can in principle yield p < 0.0125 even with 6 pairs. Neon’s “mathematically impossible” sentence is therefore too strong as a reading of v4 as written. The discrete-test trap is real if anyone later substitutes a 6-pair sign/Wilcoxon p-value into a 4-hypothesis Holm family, and shrinking the Holm family is still a prudent design change.

PLAN_v5 therefore **accepts** cutting the confirmatory Holm family to H1 (LICA v5 vs random, first threshold 0.025) and H2 (vs margin, 0.05), and **rejects** the claim that v4’s mixed-model / bootstrap procedure is already powerless. At N = 6, 2^{-6} = 0.015625 < 0.025, so even a 6/6 sign test can reject the first of two Holm hypotheses.

### 2.3 Dense feature-matrix figure (“11.7 GiB”)

**Verdict: PARTIAL.** The raw byte product of the cited dimensions is about 11.73 × 10^9 bytes (11.73 GB), which is **10.92 GiB**, not 11.7 GiB. The dimensions themselves are in the files. The OOM warning for a dense `float64` load is well founded; PLAN_v4 already planned a top-5,000 filter at train time, and the timing pilot already used sparse `uint8`.

    320,302 × 4,576 × 8 = 11,725,615,616 bytes
    / 10^9  = 11.7256 GB
    / 2^{30} = 10.9203 GiB

Sources: PLAN_v2 Appendix B and PLAN_v4 §3 — *E. coli* core SNPs have 320,302 sites (VCF `extend_E_coli.vcf.gz`; 5,836 genomes in the alignment); *E. coli*–ciprofloxacin has 4,576 labelled genomes, of which 2,896 have a current public BV-BRC assembly. The 4,576 figure is the full labelled split, not the analysis-restricted subset.

Other products, for context, not invented counts:

- BV-BRC subset: 320,302 × 2,896 × 8 = 7,420,756,736 bytes = 7.42 GB = 6.91 GiB.
- Full species alignment width: 320,302 × 5,836 × 8 = 14,954,259,776 bytes = 14.95 GB = 13.93 GiB.
- After the v4 train-time filter (p = 5,000) on 2,896 isolates, dense float64 is 2,896 × 5,000 × 8 = 115,840,000 bytes ≈ 0.11 GiB.

PLAN_v4 §2.5 already refits “variance + χ² top-5,000” on the weighted labelled set only. `pilot/timing.py` already reads features as `uint8` into `scipy.sparse`. What v4 does *not* lock is (i) sparse storage of the *unfiltered* SNP and pangenome matrices, and (ii) a protected AMRFinderPlus block that cannot be dropped by global χ² (relevant because *gyrA* is absent from the released *E. coli* core alignment). Those two locks are accepted in PLAN_v5. The unit “GiB” in Neon’s 11.7 figure should be read as a decimal-GB slip.

## 3. Things PLAN_v4 already pre-specifies

A previous Neon round was wrongly accepted on points that v3/v4 already contained (`NEON12_CROSSCHECK.md`). The same check is applied here. Neon’s *design recommendations* can still be accepted as refinements; the claim that v4 is *missing* the item is rejected.

| Topic | Already in PLAN_v4? | How PLAN_v5 treats it |
|---|---|---|
| BioProject / laboratory blocking of the 70/30 split | Yes, §3 item 3 and changelog item 7, whenever the field is present without a sign-up | Not new. Accept only the completeness rule: block on (cluster OR BioProject) if BioProject is ≥80% populated and no single project exceeds 60% of the clade; otherwise split by genetic clusters and report U/T BioProject overlap |
| Hierarchical mixed model + Hartung–Knapp CI | Yes, §4.4 | Not new. Accept locking the primary mixed model on seed-averaged *clade-unit* differences, with pair-level sign count and HKSJ as the descriptive cross-pair summary |
| n_S-scaled target weight | Yes, as a named sensitivity: W = n_source / max(\|A_r\|, 1) | Not missing. Accept *promoting a different formula*, W = n_S / m_0 with m_0 ∈ {25, 50, 100}, to the primary rule, because equal-total-mass at B = 10 is extremely aggressive (α = 50%) |
| Residual / offset adapter | Yes, §2.5: tried if the primary W grid fails K2 | Accept comparing joint weighted retrain vs `init_score` residual adapter on source-LOCO random and margin, then locking the winner for *all* arms |
| CRC not treated as a formal guarantee on acquired labels | Yes, changelog item 12 and §4.3; empirical FSR is already the primary safety report | Accept keeping formal CRC out of the 16-week core and keeping empirical FSR and Brier as secondaries. This is a reaffirmation, not a new cut |
| Sequential CDmean may replace one-shot B_CD | Yes, §4.1: “After the week-6 timing pilot, StratCDmean may *replace* B_CD” | Accept making Sequential CDmean the confirmatory genomic-selection arm now, so the 0–50 AULC is valid by design |
| TypiClust cited | Yes, §4.1: “TypiClust and ProbCover are cited, not confirmatory arms” | Accept *adding* TypiClust-Phylo as a confirmatory arm, replacing B14 |
| EPIG, CLUE, A_r0, 10 seeds, `lgal-freeze1`, committee 5 LightGBM + 1 L2-logit, U? never mapped to N, no test-set tuning, no suppression of all lineage-associated features | Yes | Kept |
| Feature filter top-5,000; timing pilot already sparse `uint8` | Yes, §2.5 and `pilot/timing.py` | Accept locking the three-block sparse matrix and a protected AMRFinderPlus block |
| d(x) = 0 for U? | Yes, §2.2(c), deliberately: disagreement is only on graded isolates; U? still receive I(x) in a_j | Neon’s “subtle bug / penalizes U?” overstates this. It is a missing *bonus*, not a reduction of uncertainty weight, and it is not a mapping of U? to N. Accept the v5 fallback d̃ = ũ for U? as a redesign, not as a bugfix of a neutrality violation |

## 4. Verdict table — Neon recommendations

| Claim or recommendation | Verdict | Evidence / action in PLAN_v5 |
|---|---|---|
| PLAN_v4 is engineered to produce a noisy null, via the three structural defects | **PARTIAL** | Dilution on the primary W grid is real (2.1). D(S) as a novelty hook is a high-risk design choice (accepted cut). The Holm trap is real only for a 6-pair discrete test (2.2). v4 already has several of the proposed mitigations as sensitivities |
| Cut D(S) from the core LICA objective; optional exploratory LICA+D, labelled non-confirmatory | **ACCEPT** | Removes the weakest confirmatory component. Value of D, if run, is exploratory only. A4/B14/K6/K7 are demoted with it |
| Single monotone-submodular facility-location objective with a_j = (1−γ) ũ_j + γ d̃_j + ε_0, ε_0 = 0.05, γ ∈ {0.25, 0.50, 0.75} default 0.50, lazy greedy (1−1/e) per round | **ACCEPT** | Nonnegative frozen weights keep the Nemhauser et al. 1978 guarantee. One LICA scalar, tuned on source-LOCO + dev only |
| ũ is rank-normalised EPIG on the 5 LightGBM members; replace min-max BALD | **ACCEPT** | Removes min-max outlier collapse and the mixed-committee BALD wording problem already flagged in v4 |
| d̃ is rank-normalised three-state catalogue disagreement; U? fallback d̃ = ũ; U? never treated as N | **ACCEPT** as redesign | Does not admit a claim that v4 treated U? as N (it did not). If fewer than 10 graded pool isolates exist, Neon’s d̃ = 0 for graded isolates is kept |
| Round 0 uses ũ_j = 0 so a_j = γ d̃_j + ε_0; ablation A_r0 is pure coverage a_j = 1 | **ACCEPT**, with a wording correction | Neon’s Round 0 paragraph also writes a_j^{(0)} = γ d̃_j + (1−γ)·0.5, which contradicts the main formula’s ε_0 = 0.05. PLAN_v5 locks the main formula with ũ = 0, not a second floor of 0.5(1−γ) |
| Pool-only Mash/SNP distances as the default; Spearman agreement vs pruned IQ-TREE on the dev pair | **ACCEPT** | v4 already excludes T from σ and Φ but still uses the released IQ-TREE as the default, and already discloses joint-tree transductivity. Pool-only distances remove *acquisition-time* tree leakage. The Yu Roary/core-SNP alignment remains jointly built and is still disclosed; wording “zero-leakage” stays banned |
| Three sparse uint8 blocks: protected AMRFinderPlus, top-2,500 pangenome P/A, top-2,500 core-SNP sites, selected on L_0 ∪ A_r only | **ACCEPT** | Addresses *gyrA* omission and the dense-matrix OOM risk. Lineage-associated features are still not globally suppressed |
| Committee 5 LightGBM + 1 L2-logit; EPIG on the 5 LightGBM only; never called a Bayesian ensemble | **ACCEPT** | Already essentially in v4 for BALD; extended to EPIG |
| Primary weight W = n_S / m_0, m_0 ∈ {25, 50, 100}; small-leaf LightGBM defaults; compare joint retrain vs `init_score` residual adapter on source-LOCO; lock one shared rule | **ACCEPT** | Shared settings apply to every arm. Tuning of m_0, `min_child_samples` ∈ {3, 5, 10} and the update family is on random and margin only, then frozen as `lgal-freeze1` |
| Nine confirmatory arms: B0, random, phylo-stratified random, margin, EPIG, CLUE, TypiClust-Phylo, Sequential CDmean, LICA v5 | **ACCEPT** | Replaces B14 and one-shot B_CD. Still 9 arms, matching the v4 compute envelope |
| Core ablations A1 (γ = 0), A2 (no FL), A_r0; pre-committed table schema | **ACCEPT** | A4/B14 become optional exploratory only |
| Holm family cut to H1 vs random (0.025) and H2 vs margin (0.05); other comparisons are key secondaries with CIs | **ACCEPT** as design (see 2.2 for the power-trap caveat) | H3 vs CLUE and H4 vs A1 leave the confirmatory Holm family but are still pre-registered and fully reported |
| Primary mixed model on clade-unit differences + pair-level sign count + Hartung–Knapp CI | **ACCEPT** as a lock of an already-present idea | |
| BioProject completeness rule (≥80% populated, no single project >60% of the clade) | **ACCEPT** as a refinement of an already-present rule | |
| Cut CRC from the 16-week core; keep empirical FSR | **ACCEPT** as reaffirmation of v4 | |
| Cut raw min-max scaling, raw W ∈ {1, 5, 10} as the primary grid, and one-shot CDmean | **ACCEPT** | Equal-total-mass remains a named, non-primary sensitivity if needed for a write-up of the dilution issue |
| Demote CRyPTIC ETH post-hoc arm to weeks 15–16, only if the core finishes early | **ACCEPT** | Still post hoc, never confirmatory, no INH/RIF seal |
| Source-LOCO pair rules: AUROC ∈ [0.58, 0.88], nAUPRC ∈ [0.15, 0.85], oracle gap ≥ 0.10, K2: random at B = 50 raises nAUPRC by ≥ 0.03; ≥4 species, ≤2 pairs/species; 8 pairs if AMRFinderPlus union < 35 h, else 6 | **ACCEPT** | All decided on source data and assembly/count checks only. Confirmatory T is not inspected for headroom |
| *E. coli*–ciprofloxacin is no longer fixed rank 1 or the automatic pilot pair; it must pass the screen | **ACCEPT** | This is a prediction (likely ceiling once *gyrA*/*parC* calls are in x), not a measured result. Pilot candidates: *E. coli*–ciprofloxacin, *K. pneumoniae*–gentamicin, *S. aureus*–erythromycin |
| Primary endpoint nAUPRC-AULC over B ∈ {0, 10, 20, 30, 40, 50} with N_pool ≥ 150; full-budget AULC, AUROC-AULC, Brier-AULC, empirical FSR as key secondaries | **ACCEPT** | Unclipped nAUPRC retained from v4. MID 0.01 retained for interval interpretation |
| Title: *LineageGuard-AL: Phylogeny- and Catalogue-Guided Active Learning for Whole-Genome AMR Phenotype Prediction Under Lineage Shift* | **ACCEPT** | |
| Allowed wording “to our knowledge in the indexed sources searched”, “domain-specific synthesis”, “under held-out lineage shift”; banned “first”, “novel optimal-design criterion”, “proves”, “causes”, “clinically validated”, “guarantees FSR control”, “Bayesian ensemble”, “zero-leakage” | **ACCEPT** | Aligns with the user’s hard rules |
| Probability judgements in Neon’s table (narrow novelty 75–85%, broad 20–30%, beats random 60–75%, beats random and margin 35–50%, D(S) alone 10–15%) | **Record as judgements, not measurements** | Not accepted as empirical facts. PLAN_v5 reprints the table with that label |
| 1–2 week source-LOCO pilot, go rules as specified, one logged design iteration on the dev pair before the week-9 freeze if the AL-signal go fails | **ACCEPT** | Zero confirmatory target labels. Neon’s “300 rounds” is 3 clades × 4 acquiring arms × 5 seeds × 5 rounds (B0 has no acquisition). The m_0 / adapter grid on B1/B3 is extra and is not included in that 300 |
| Eight QRP guardrails, including 10 seeds fixed in config and an automated T-disjointness unit test | **ACCEPT** as protocol rules | QRP 8 (briefing the supervisor) is a reminder for the student authors. This bot does not contact Dr. Singh or anyone else |
| Neon’s alternative Round 0 formula a_j^{(0)} = γ d̃_j + (1−γ)·0.5 | **REJECT** | Contradicts the locked ε_0 = 0.05 floor in the main objective. See above |
| Claim that v4 treats U? as neutral, or that d(x) = 0 is a neutrality bug | **REJECT** | v4 already forbids mapping U? to N and still weights U? by I(x) |
| Claim that BioProject blocking, mixed-model/HKSJ, residual adapter, n_S-scaled W, CRC re-scope, or the top-5,000 filter are missing from v4 | **REJECT** as “missing”; refinements accepted where noted | |
| Claim that the 4-hypothesis Holm family is mathematically impossible under v4’s mixed-model/bootstrap test | **REJECT** as stated; the discrete-test warning is accepted | |
| Calling the dense 320,302 × 4,576 matrix “11.7 GiB” | **REJECT** the unit; accept the OOM warning and the sparse plan | 11.73 GB = 10.92 GiB (section 2.3) |

## 5. Probability judgements (not measurements)

Copied from Neon section (e), labelled as judgements only. No new numbers were invented.

| Outcome | Plan v4 (Neon’s prior) | Plan v5 (Neon’s revised) |
|---|---|---|
| Narrow novelty holds in peer review | 70–80% | 75–85% |
| Broad novelty (new general AL algorithm) | 45–55% | 20–30% |
| LICA beats random by ≥ 0.01 nAUPRC-AULC (0–50) on ≥ 50% of pairs | 30–40% | 60–75% |
| LICA beats both random and margin on the primary endpoint | 15–25% | 35–50% |
| D(S) alone helps (LICA+D > LICA v5 and beats A4), if kept | 10–20% | 10–15% |

## 6. Files

- `/workspace/gemini_ask/gemini_response14_neon.md` — captured Neon review
- `/workspace/lineageguard/al_redesign/NEON14_CROSSCHECK.md` — this document
- `/workspace/lineageguard/al_redesign/PLAN_v5.md` — standalone protocol applying every accepted change and recording every rejected change
- `/workspace/lineageguard/al_redesign/refs.bib` — new `settles2009survey` and `kuzborskij2013htl`; CLUE IEEE DOI; ICLR 2024 venue for Conformal Risk Control; re-verification notes
