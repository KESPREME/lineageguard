PART 2 OF 2. Continues PART 1. Answer now, using both parts.

4. Verified data, Mendeley zs2mbjv7dn v3 (doi:10.17632/zs2mbjv7dn.3): 25/25 files, sha256 matched; result tarballs not fetched. Kp 3,205 genomes (Rtab 3,205×73,561, 14,349 accessory kept at freq 0.01–0.99; VCF 364,832 sites, 96,256 with MAF 0.02–0.98, top 20,000 kept). Sa 3,796 genomes (Rtab 3,796×19,946, 6,061 kept; VCF 130,831 sites, 36,888 variable, 20,000 kept). 15/15 splits byte-identical to local GitHub AMR_prediction copies; 0 R/S-labelled genomes dropped; all four clade_* verified (within < between) on every pair. training/val excluded from L0, pseudo-targets, and gates.

5. Locked v5.1 screen, seed 11 only. 0/11 screenable pairs passed; no pilot (PLAN_v5.1 §3 item 6). Seeds 23/37/53/71 descriptive only — must not re-qualify a pair. Swing about ±0.15. Cols: zsAUROC zsNAUPRC within locked-aug lock aug23/37/53/71 full-gate/4.
kp:amikacin 0.726 0.365 −0.016 0.062 fail 0.118/0.153/0.198/0.237 4
kp:cefepime 0.849 0.746 0.005 0.069 fail −0.040/0.171/−0.045/0.028 1
kp:cefoxitin 0.630 0.401 −0.007 0.087 fail 0.336/0.140/0.294/0.331 4
kp:gentamicin 0.912 0.798 0.040 0.078 fail 0.062/0.066/0.037/0.041 0
kp:imipenem 0.907 0.790 −0.030 −0.003 fail −0.001/0.089/0.048/−0.005 0
kp:meropenem 0.892 0.640 0.181 0.191 fail 0.120/0.158/0.054/0.041 1
kp:piperacillin_tazobactam 0.559 0.119 0.113 0.080 fail 0.104/0.121/0.099/0.139 1
kp:tetracycline 0.836 0.785 −0.068 0.009 fail 0.107/0.128/0.093/0.146 3
kp:tobramycin 0.863 0.762 0.053 0.072 fail −0.005/0.183/0.102/0.174 3
sa:ciprofloxacin 0.973 0.933 0.007 0.012 fail 0.010/0.044/−0.000/0.041 0
sa:erythromycin 0.980 0.905 −0.049 0.024 fail −0.001/0.029/0.007/0.054 0
Not screenable: kp:nitrofurantoin (1 elig. clade); sa:cefoxitin (0), clindamycin (1), methicillin (0). Meropenem: largest locked aug 0.191, failed zs AUROC cap (0.892 vs 0.88). Amikacin and cefoxitin failed seed 11 (0.062, 0.087) but full gate on 4/4 descriptive seeds; tetracycline and tobramycin on 3/4. Sa ciprofloxacin and erythromycin already near-perfect at zero-shot (AUROC 0.973, 0.980).

6. AMRFinderPlus 4.2.7 (database 2026-10-29.1) installed; verified with --organism on benchmark assemblies (POINT calls observed, e.g. Sa gyrA_S84L, parC_S80F). The locked screen used the pre-specified name-regex proxy (assemblies not local; BV-BRC then unapproved) and is UNQUALIFIED for catalogue-dependent claims. On 1 Dec 2026 the student approved a public BV-BRC fetch (no account). Real AMRFinderPlus 4.2.7 with --organism Klebsiella_pneumoniae / Staphylococcus_aureus is now running on 3,876 labelled clade_* genomes from the 11 screenable pairs (2,259 Kp + 1,617 Sa, including L0 genomes in verified non-eligible-target clades; training/val excluded). In progress, not finished. Do not assume 100% coverage yet.

7. Deviations (v51/DEVIATIONS.md):
D1. AMRFinderPlus was not run on the screened pairs; catalogue=fallback proxy. Any pilot under that deviation would be UNQUALIFIED.
D2. After D3 anchoring, locked regexes still collide (Kp dha*, ndmA, acc*, moxC; Sa housekeeping mecA adapter, freq 0.896, msrAB, freq 1.0): every genome is R+ for Kp cefepime, cefoxitin, piperacillin-tazobactam and Sa erythromycin; N=0 on every pair (a chromosomal AMR-keyword gene, e.g. blaSHV in Kp, is nearly universal, so absence maps to U?). Regexes were not edited after lock.
D3. Before any screen metric, after viewing gene-name matches: v5 matched regexes anywhere in gene name plus annotation text (e.g. "ant" in ordinary words); v5.1 matches at the start of the gene name. Disclosed; regex strings unchanged after lock.
D4. Locked screen uses seed 11. The 4-seed re-run shows large seed sensitivity and must not change the locked gate; it may inform a separately disclosed v5.2.
(D5: no pair passed, so no pilot was run.)

ASK. Numbered sections. Cite as you go. End with one best next plan. For b1–b5: confirmatory / qualified-advisory / exploratory; what to lock before any new number; likely failure modes; estimated odds of an honest positive (range, flag uncertainty, do not invent precision). Compare all five; a bundle or better honest option is allowed.
(a) Is the locked 0-of-11 fail binding under v5.1? How may the descriptive seed-sensitivity be used? What do meropenem's 0.892-vs-0.88 AUROC miss or amikacin/cefoxitin's 4/4 descriptive passes justify without cherry-picking?
(b1) PLAN_v5.2: median over 5 fresh seeds (not {11,23,37,53,71}), disclosed as a second post-hoc design change; pilot only pairs that pass. Lock: the five seeds, median vs mean, whether AUROC/nAUPRC windows stay, tie-breaks, max pairs per species, whether real AMRFinderPlus is mandatory before this new screen.
(b2) Run Kp amikacin and/or cefoxitin now, labelled exploratory, under locked v5.1.
(b3) Other drugs/species. Name only sources already public and already approved, or mark a fetch as needing new student approval. TB Portals excluded. No new sign-ups.
(b4) Label-efficiency endpoint (labels to a pre-specified target AUPRC or nAUPRC). How to pre-register the target and keep comparison to random, margin, and TypiClust fair.
(b5) Catalogue-informed priors or acquisition from real AMRFinderPlus output (gene and POINT calls; U? never N). Wait for the in-progress 3,876-genome annotation?
(c) Novelty still claimable after v5/v5.1, a possible second disclosed amendment, and a null-or-noisy E. coli shakedown? What would make a positive scientifically interesting rather than a seed artefact? Do not invent related work.
(d) Locked parameters for your recommended plan (seeds, gates, endpoints, caps, arms, Holm family, frozen vs exploratory). Failure modes and a stop rule if a new screen also returns 0 pairs.
(e) What to tell a supervisor who wants only positive numbers — honest options only. What must wait for the student and Dr. Singh (development vs confirmatory clade units).
(f) Do-this-next checklist, including whether to wait for the AMRFinderPlus fetch, plus deviations that must stay disclosed.
