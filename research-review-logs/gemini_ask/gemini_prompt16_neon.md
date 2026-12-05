ROLE. You are a three-expert panel answering as one document: (1) a senior AMR bioinformatician, (2) an active-learning / ML methodologist, and (3) a biostatistics and pre-registration reviewer. Be brutally honest. If the three roles disagree, say so and still give one joint recommendation. Cite only papers you can support with a DOI or arXiv id; mark anything else UNVERIFIED. Do not invent numbers, dataset sizes, citations, or statistical claims. Do not recommend test-set tuning, post-hoc cherry-picking of pairs, seeds, metrics, or budgets, hiding nulls, treating unlisted variants as neutral (U? is never N), suppressing every lineage-associated feature, causal language, or clinical-validation claims.

CONTEXT. Undergraduate major project LineageGuard-AL (SRM IST; student Nipun Gupta; guide Dr. A. Robert Singh — contact no one). The supervisor wants positive results. Only honest, pre-registered results are acceptable; that wish does not change the standard. A later design change is allowed only if separately logged, user-approved, and openly disclosed as post-hoc. No AI is an author. Sealed outer labels stay closed. No new sign-ups.

FACTS AS OF 1 Dec 2026, Asia/Calcutta (IST). Do not assume later results.

1. LICA v5 design (PLAN_v5, then amendment PLAN_v5.1). Facility-location acquisition with node weight a_j = (1−γ)ũ_j + γd̃_j + ε0, γ=0.50, ε0=0.05. ũ_j is rank-normalised EPIG from a committee of 5 stratified-bootstrap LightGBMs plus one L2-logit (fixed n_estimators=200, no early stopping). d̃_j is a three-state catalogue-disagreement term; K(x) ∈ {R+, N, U?}; U? is never treated as neutral. CELF lazy greedy. W = min(n_S/m0, w_cap), m0=100 (locked by the v5 random-arm grid), w_cap=10.0 under v5.1. Primary endpoint: nAUPRC-AULC over B ∈ {0,10,20,30,40,50}, trapezoid / 50, unclipped. Confirmatory Holm family: two one-sided hypotheses (H1 LICA vs random, H2 LICA vs margin), α=0.05. Pilot arms: B0 source-only, B1 random, B3 margin, B6 TypiClust-Phylo, LICA v5. Pilot seeds {11,23,37,53,71}, batch 10, five rounds. The grouped split and the round-0 committee are computed once per (pair, clade, seed) and shared by all arms.

2. E. coli source-LOCO pilot (PLAN_v5 §5.1) — an engineering shakedown, not a valid scientific test of LICA. Bug: lgal/data.py treated every Yu split-column value as a genetic clade. On ciprofloxacin the counts are clade_1 1554, clade_2 837, training 811, clade_3 732, val 642. "training" and "val" are data-split labels, not clades, and must not enter a go/no-go. All 7 E. coli pairs failed the pre-registered within-clade oracle-gap ≥ 0.10 gate. Ciprofloxacin was closest (zs AUROC 0.875, zs nAUPRC 0.674, within gap 0.081, aug gap 0.172) and was run only as a demonstration pair. On 6 of 7 pairs the within-clade-only oracle was worse than zero-shot (it discards the source data the learner actually uses). The pangenome-annotation catalogue proxy was inert on ciprofloxacin (0 determinant columns, 30 AMR columns); QRDR point mutations are not in a pangenome. Engineering gate GO (peak RSS 1.71 GiB). Random B50−B0 gain was +0.069 on clade_2 and +0.117 on clade_3 (K2 would be GO only if the pair had been headroom-qualified; it was not).

Measured nAUPRC-AULC, mean ± sample SD over seeds {11,23,37,53,71} (pilot_v5/pilot_results.json; NEON15_CROSSCHECK.md):

clade_2 (n_source=1535; n_pool 521–579, n_test 251–309; B0 = 0.430 ± 0.163):
  random    AULC 0.439 ± 0.115   B50 0.499 ± 0.111   gain +0.069 ± 0.220 (two seeds negative: −0.211, −0.073)
  margin    AULC 0.398 ± 0.187
  TypiClust AULC 0.482 ± 0.258
  LICA v5   AULC 0.527 ± 0.176   B50 0.668 ± 0.115   gain +0.237 ± 0.063
  LICA−random AULC by seed: −0.006, +0.445, +0.090, +0.034, −0.122; mean +0.088, median +0.034. LICA loses on 2 of 5 seeds; one seed carries the mean. LICA−TypiClust AULC mean +0.045 (inside noise).

clade_3 (n_source=1638; B0 = 0.498 ± 0.232, values 0.649, 0.681, 0.669, 0.267, 0.222; variance worse than clade_2):
  random    AULC 0.602 ± 0.209   gain +0.117 ± 0.125
  margin    AULC 0.548 ± 0.220
  TypiClust AULC 0.632 ± 0.170
  LICA v5   AULC 0.623 ± 0.206
  LICA−random AULC by seed: +0.051, +0.061, −0.035, −0.041, +0.071; mean +0.021, wins 3/5.
  LICA−TypiClust AULC mean −0.009 (slightly behind).

Pooled AULC on the two verified clades only (dropping "training"): LICA 0.575, TypiClust 0.557, random 0.521, margin 0.473. Small LICA lead; too noisy to call. "training" is not a clade (pool Hamming σ 0.003–0.058 vs 0.26–0.30 on clade_2): LICA AULC 0.860 vs random 0.893 (mean −0.033); every arm's mean B50 is 0.921–0.966. Do not use it in a verdict.

Variance causes: cluster-blocked test draws with no size or prevalence constraint; a feature filter fitted on L0 only (logged v5 deviation); uncapped W = n_S/m0 = 15.35. v5.1 repairs these on paper (C4–C6).

3. PLAN_v5.1 is the single logged design iteration allowed by PLAN_v5 §5.1 rule 3, spent once as one bundle, and locked BEFORE any K. pneumoniae or S. aureus download and before any confirmatory target-test (T) label was used. File PLAN_v5.1.md; sha256 497dec2ca73d287cae868072d585460afdeca1d50dd4243df6aea6e3748cfa59; locked_at 2026-11-26 02:31:47 IST (UTC+05:30); lgal commit b8ec00b. Any further design change before Freeze 1 needs a new, separately logged, user-approved version, disclosed as post-hoc. v5.1 changes: (C1) headroom gate is now median source-LOCO augmented gap ≥ 0.10, plus transfer windows median zero-shot AUROC ∈ [0.58, 0.88] and nAUPRC ∈ [0.15, 0.85], applied only to species not yet screened; E. coli stays exploratory and cipro's aug gap 0.172 is not retroactively qualified; the within-clade gap is reported but is not a gate; (C2) a qualified pilot requires real AMRFinderPlus 4.2.7 with --organism and point-mutation reporting on 100% of analysed genomes; unlisted or unrecognised variants are U?, never N; a pre-specified name-regex proxy is a fallback that labels the run UNQUALIFIED; (C3) only split values matching clade_<k> are clades; training/val go to a disclosed audit table; a clade is verified if median within-clade core-SNP Hamming is smaller than the median distance to other clade_* values; eligibility ≥40 R, ≥40 S, and n ≥ 215 so N_pool = ⌊0.7 n⌋ ≥ 150; L0 = all other verified clades (eligible or not); (C4) accept a split only if n_test ∈ [0.27 n, 0.33 n] and |π_test − π_clade| ≤ 0.05 (up to 500 cluster shuffles; else best draw, flagged); (C5) at every round r ≥ 1, refit the pangenome and core-SNP filter on L0 ∪ A_r with the learner's sample weights; (C6) W = min(n_S/m0, 10.0); (C7) arm RNG uses zlib.crc32(arm), not hash(arm). The screen uses seed 11 only, as locked. If no pair passes, no pilot is run. Which Kp/Sa clades are development vs confirmatory remains open for the student and Dr. Singh; it is not decided here.

4. Verified data, Mendeley zs2mbjv7dn v3 (doi:10.17632/zs2mbjv7dn.3): 25/25 files downloaded; sha256 matched the Mendeley listing. Result tarballs not fetched. K. pneumoniae: 3,205 genomes (Rtab 3,205 × 73,561 genes, 14,349 accessory kept at frequency 0.01–0.99; VCF 3,205 samples, 364,832 sites, 96,256 with MAF 0.02–0.98, top 20,000 kept). S. aureus: 3,796 genomes (Rtab 3,796 × 19,946 genes, 6,061 kept; VCF 3,796 samples, 130,831 sites, 36,888 variable, 20,000 kept). 15/15 split tables byte-identical to the local AMR_prediction GitHub copies. Every R/S-labelled genome had features (0 dropped). All four clade_* values verified (within-clade median Hamming < between) on every pair. training/val excluded from L0, pseudo-targets, and gates.

5. Locked v5.1 headroom screen (seed 11) and a descriptive sensitivity re-run on seeds 23/37/53/71. Those four seeds do not change the locked outcome and must not re-qualify a pair under v5.1. 0 of 11 screenable pairs passed. No pilot was run (PLAN_v5.1 §3 item 6). Columns: zs AUROC, zs nAUPRC, within-clade gap, aug gap, locked pass, aug gap on 23/37/53/71, and how many of those 4 would pass the full gate (gap and windows).

pair | zs AUROC | zs nAUPRC | within | aug | locked | aug 23/37/53/71 | would pass /4
kp:amikacin | 0.726 | 0.365 | −0.016 | 0.062 | fail | 0.118 / 0.153 / 0.198 / 0.237 | 4
kp:cefepime | 0.849 | 0.746 | 0.005 | 0.069 | fail | −0.040 / 0.171 / −0.045 / 0.028 | 1
kp:cefoxitin | 0.630 | 0.401 | −0.007 | 0.087 | fail | 0.336 / 0.140 / 0.294 / 0.331 | 4
kp:gentamicin | 0.912 | 0.798 | 0.040 | 0.078 | fail | 0.062 / 0.066 / 0.037 / 0.041 | 0
kp:imipenem | 0.907 | 0.790 | −0.030 | −0.003 | fail | −0.001 / 0.089 / 0.048 / −0.005 | 0
kp:meropenem | 0.892 | 0.640 | 0.181 | 0.191 | fail | 0.120 / 0.158 / 0.054 / 0.041 | 1
kp:nitrofurantoin | — | — | — | — | not screenable (1 elig. clade) | — | —
kp:piperacillin_tazobactam | 0.559 | 0.119 | 0.113 | 0.080 | fail | 0.104 / 0.121 / 0.099 / 0.139 | 1
kp:tetracycline | 0.836 | 0.785 | −0.068 | 0.009 | fail | 0.107 / 0.128 / 0.093 / 0.146 | 3
kp:tobramycin | 0.863 | 0.762 | 0.053 | 0.072 | fail | −0.005 / 0.183 / 0.102 / 0.174 | 3
sa:cefoxitin | — | — | — | — | not screenable (0 elig. clades) | — | —
sa:ciprofloxacin | 0.973 | 0.933 | 0.007 | 0.012 | fail | 0.010 / 0.044 / −0.000 / 0.041 | 0
sa:clindamycin | — | — | — | — | not screenable (1 elig. clade) | — | —
sa:erythromycin | 0.980 | 0.905 | −0.049 | 0.024 | fail | −0.001 / 0.029 / 0.007 / 0.054 | 0
sa:methicillin | — | — | — | — | not screenable (0 elig. clades) | — | —

Notes. K. pneumoniae meropenem had the largest locked aug gap (0.191) but failed the zero-shot AUROC cap (0.892 vs 0.88). Amikacin and cefoxitin failed seed 11 (aug gaps 0.062 and 0.087) but would have passed the full gate on all 4 descriptive seeds; tetracycline and tobramycin on 3 of 4. Seed-to-seed swing is about ±0.15; on several pairs, pass/fail is seed-dominated. S. aureus ciprofloxacin and erythromycin are already near-perfect at zero-shot (AUROC 0.973 and 0.980), so AL has almost nothing to add.

6. AMRFinderPlus status. AMRFinderPlus 4.2.7 (database 2026-10-29.1) is installed and was verified with --organism on benchmark assemblies (POINT calls observed, e.g. Sa gyrA_S84L, parC_S80F). At the locked screen, per-genome assemblies were not local (Mendeley holds pangenome tables, VCFs, annotations and metadata, not assemblies) and BV-BRC was outside that run's approval, so the screen used the pre-specified name-regex proxy and is UNQUALIFIED for catalogue-dependent claims. On 1 Dec 2026 the student approved a public BV-BRC fetch (documented genome_sequence API, no account). A checkpointed download plus AMRFinderPlus 4.2.7 with --organism Klebsiella_pneumoniae / Staphylococcus_aureus on 3,876 labelled clade_* genomes from the 11 screenable pairs (2,259 Kp + 1,617 Sa, including L0 genomes in verified clades that are not themselves eligible targets; training/val excluded) is in progress and is not finished. Do not assume 100% coverage or catalogue quality yet.

7. Logged deviations (v51/DEVIATIONS.md):
D1. AMRFinderPlus was not run on the screened pairs; catalogue = fallback proxy. Any pilot under that deviation would be UNQUALIFIED.
D2. The proxy is weak or inert on several pairs. After anchoring (D3), the locked regexes still collide with unrelated gene names (Kp dha*, ndmA, acc*, moxC; Sa housekeeping mecA adapter, frequency 0.896, and msrAB, frequency 1.0). Result: every genome is R+ for Kp cefepime, cefoxitin, piperacillin-tazobactam and Sa erythromycin. N = 0 on every pair (a chromosomal AMR-keyword gene, e.g. blaSHV in Kp, is nearly universal, so absence maps to U?). Regexes were not edited after lock.
D3. Implementation correction, after viewing gene-name matches and before any screen metric was computed: v5 matched regexes anywhere in gene name plus annotation text (e.g. "ant" in ordinary words). v5.1 matches at the start of the gene name. Disclosed; regex strings unchanged after lock.
D4. The locked screen uses one seed (11), as written. The descriptive four-seed re-run shows large seed sensitivity and must not be used to change the locked gate. It may inform a separately disclosed v5.2.
(D5 is the mechanical consequence of the lock: no pair passed, so no pilot was run.)

QUESTIONS. Answer in numbered sections. Cite as you go. End with one best next plan.

(a) Validity of the locked 0-of-11 result. Is that fail binding under v5.1? How should the descriptive seed-sensitivity be used, if at all? What, if anything, do meropenem's 0.892-vs-0.88 AUROC miss, or amikacin/cefoxitin's 4/4 descriptive passes, justify without becoming cherry-picking?

(b) Compare at least the following options as routes to genuine (not cosmetic) positive results plus novelty. For each: confirmatory, qualified-advisory, or exploratory; what must be locked before any new number is computed; likely failure modes; and estimated odds of an honest positive finding (give a range, flag uncertainty, do not invent precision).
  (b1) PLAN_v5.2: replace the single-seed screen with a median over 5 fresh seeds (not {11,23,37,53,71}), disclosed as a second, post-hoc design change, then pilot only pairs that pass. Give exact values to lock (the five seeds, median vs mean, whether the AUROC/nAUPRC windows stay, tie-breaks, at most how many pairs per species, and whether real AMRFinderPlus is mandatory before this new screen).
  (b2) Run K. pneumoniae amikacin and/or cefoxitin now, labelled exploratory, under v5.1 as locked.
  (b3) Different drugs or species. Name only sources already public and already approved, or mark a fetch as needing new student approval. TB Portals is excluded. No new sign-ups.
  (b4) Reframe the endpoint toward label efficiency (labels needed to reach a pre-specified target AUPRC or nAUPRC). Say how to pre-register the target and how the comparison to random, margin, and TypiClust stays fair.
  (b5) Catalogue-informed priors or acquisition using real AMRFinderPlus output (gene and POINT calls; U? never mapped to N), and whether this should wait until the in-progress 3,876-genome annotation finishes.
  You may recommend a bundle, or a better honest option, but you must compare these five.

(c) Novelty. What is still claimable after v5/v5.1, a possible second disclosed amendment, and a null-or-noisy E. coli shakedown? What would make a positive result scientifically interesting rather than a seed artefact? Do not invent related work.

(d) Concrete locked parameter values for your recommended plan (seeds, gates, endpoints, caps, arms, Holm family, what is frozen vs exploratory). List likely failure modes and a stop rule if a new screen also returns 0 pairs.

(e) What to tell a supervisor who wants only positive numbers — honest options only. What must wait for the student and Dr. Singh (development vs confirmatory clade units).

(f) A short "do this next" checklist for the implementers, including whether to wait for the AMRFinderPlus fetch, plus a list of deviations that must stay disclosed.

Do not recommend peeking at confirmatory T, retuning on seed 11's losers, dropping seeds or pairs after seeing results, or treating unlisted variants as neutral.
