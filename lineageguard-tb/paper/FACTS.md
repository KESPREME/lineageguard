# LineageGuard-AMR: citable facts for the paper

Compiled 15 Nov 2026 (IST) by Grok (research assistant). No AI is a paper author.
Rule: every number below was read from the file named beside it this session. Nothing is rounded beyond the source unless marked "(rounded)". If a number is not here, it is not cleared for the paper.

Path shorthand:
- `LG/` = `/workspace/lineageguard/`
- `TG/` = `/workspace/tg/`
- `RC/` = `/workspace/lineageguard/paper/repo_copies/` (byte copies decoded this session from the Origin repo `nipun-gupta/tmp-7983f18cbb93bd4d`, default branch; the original repo path is given in brackets)
- `REPO:` = a line read directly from the Origin repo this session

Evidence status of the whole project: everything on CRyPTIC is development-only or post-hoc. No sealed outer label was opened (INH/RIF seal bundle untouched). No external phenotype was read. No external read was downloaded for Study H. No clinical claim.

---

## 1. Data and cohorts

| Fact | Value | Source |
|---|---|---|
| CRyPTIC release used for bridge truth | v3.4.1 MUTATIONS + PREDICTIONS; ETH catalogue WHO-UCN-GTB-PCI-2023.5 (WHO 2nd ed.) | `TG/prod/BRIDGE2_GATE_PRESPEC.md` "Truth" |
| RIF cohort after subject de-dup | 11,203 isolates (R: L1 119, L2 1,847, L3 370, L4 1,939) | `LG/AMENDMENTS.md` A1 |
| INH cohort after subject de-dup | 11,517 isolates (R: L1 163, L2 2,289, L3 405, L4 2,635) | `LG/AMENDMENTS.md` A1 |
| Study G cohort (ETH, F-included) | L1 598/127, L2 4,112/627, L3 836/52, L4 5,768/779 (n/R); pooled L2–L4 after F exclusion 1,451 R, 9,241 S | `RC/studyG_StudyG_DevResult.md` [outputs/studyG/StudyG_DevResult.md] "Cohort" |
| Study H / FC4 rule-negative cohort | n = 9,281 (L1 487, L2 3,256, L3 755, L4 4,783); resistant 300 (30, 146, 22, 102) | `RC/studyH_O0_FC4_report.md` [outputs/studyH/O0/FC4_report.md] |
| Tree/PC cohort | 11,289 isolates; 10,148 core sites; PC1–20 explain 0.8198694093568258; PC1 0.3441951484343854; FastTree 2.1.11 `-nt -gtr` | `RC/studyH_O0_Part1_report.md` A3 |
| Sealed hold-out content | INH and RIF labels only; ETH, CFZ, EMB have no sealed hold-out | `LG/FailureAnalysis_AtoF.md` §0 |
| External Study H manifest (not used; no reads downloaded) | 1,046 isolates (1,041 by reads, 1,052 runs; 5 by assembly) | `LG/studyH_targeted/production_A47/A47_draft.md` §8 |

## 2. Studies A–F (all DEV-ONLY; all primary hypotheses failed or were vetoed)

| Study | Result | Source |
|---|---|---|
| A (zero-label LLM coefficient edit, RIF/INH) | Not tested: pre-registered headroom veto. Median oracle gain RIF 0.001134, INH 0.002474 vs δ = 0.005 | `LG/Results_Chapter.md` §11 |
| B (50-label editor) | Not tested: veto. Median oracle gain RIF 0.000896, INH 0.002646 vs δ = 0.005 | `LG/Results_Chapter.md` §11 |
| C (source-only methods) | Gate G0 failed: median target-trained ceiling RIF 0.000682, INH 0.003584 | `LG/Results_Chapter.md` §11 |
| D (LLM editor vs equal-label baselines, EMB, k = 50) | Δ(frozen head − editor) mean 0.000057392070197206936; 95% [−0.000060455497010789976, 0.00017251326933924284]; 90% inside ±0.005 (practical equivalence); no-edit kept on 66/80 confirmatory draws | `LG/paper/evidence/StudyD_DevResult.md` |
| Stage 6 (other-drug headroom, ETH) | Brier ceiling median 0.0038508437001524287 vs δ 0.005316659573926244: fail | `LG/paper/evidence/STAGE6_REPORT.md` line 83 |
| E (ordinal MIC + L2-SP, EMB) | EMB primary passed: RPS −15.0% (seed CI 12.1–17.8%; site-cluster CI 8.1–25.5%), 0.09268 → 0.07877 | SECONDARY: `LG/FailureAnalysis_AtoF.md` §1 (summary of `gemini_ask/prompt3.txt`). Re-check against repo `outputs/stage9/EMB.json` before citing |
| E2 (E vs fair 2-parameter refit) | EMB ratio 0.11, CI lower bound 0.049 vs pre-set 0.05: fail | SECONDARY: `LG/FailureAnalysis_AtoF.md` §1. Re-check against `outputs/stage10` |
| F (ETH discrimination, post-audit rerun) | ΔAUROC 0.04570117984383437, ΔAUPRC 0.029861500767750293, Δsens −0.02384291725105192; passes 0 (primary failed). B0 AUROC 0.8418916802517764 → 0.8875928600956108. Margins: sens 0.03, AUROC 0.02, AUPRC 0.02 | `RC/prereg_StudyF_DevResult.md` [prereg/StudyF_DevResult.md] "Before and after" (CIs are beyond the 8 KB read limit; not captured) |

Note: older summaries quote Study F as ΔAUROC +0.042 [0.017, 0.089], Δsens −0.079. Those are the PRE-audit figures (tag `studyF-dev`). Use the post-audit row above.

## 3. Study G (pre-registered two-stage catalogue + ML rescue, ETH; LOLO over L2, L3, L4)

Label in source: "post-hoc-informed internal validation after Study F".

| Fact | Value | Source |
|---|---|---|
| Plan tag | `studyG-plan` = fce8a1994789a8e34cee7aab8dcced64144c656a; seed 20261114 | `RC/studyG_StudyG_DevResult.md` Provenance |
| Gate 0 Stage-1 vs CRyPTIC PREDICTIONS | agreement 0.997168816269129 of 54,041; recall of R 0.9876276512175962 of 10,184 | same, Gate 0 |
| G1 (IUT: Δsens LB > +0.01 AND Δspec LB > −0.03) | **FAIL** | same, G1 |
| Pooled Δsens | 0.07029634734665746, 95% [0.03781798686640678, 0.13043753788504975] | same |
| Pooled Δspec | −0.04469213288605123, 95% [−0.08498622151177297, −0.030773876525844613] | same |
| IUT bootstrap p | 0.9784 (site-cluster bootstrap B = 5000, 0 failures) | same |
| Counts | 102 rescued R of 1,451 R; 413 rescued S of 9,241 S | `LG/PostG_GapResearch.md` §1 |
| Per fold (rescued R/R; rescued S/S; Δsens; Δspec) | L2: 92/622; 366/3,481; +0.148; −0.105. L3: 5/52; 10/783; +0.096; −0.013. L4: 5/777; 37/4,977; +0.006; −0.007 | `LG/PostG_GapResearch.md` §1 (from `T3_folds.csv`, `T8_forest.csv`) |
| Source spend | 0.015 per fold; L2 realised spend 366/3,124 = 0.117 (7.8×) | `RC/studyG_StudyG_DevResult.md`; `LG/PostG_GapResearch.md` §0 item 4 |
| G2a/G2b | Not tested (fixed sequence) | `RC/studyG_StudyG_DevResult.md` |
| FC1 | Pass: rare synonymous ethA AUROC 0.4946960567462436 [0.4889935142790118, 0.5001501442409608] | same |
| FC2 | Pass: AUROC within RIF-R rule-negatives [0.5098240824583622, 0.7963023039658944] | same |
| FC3 | Pass: singleton-allele AUROC [0.5531170502469968, 0.8145914514269891] | same |
| FC4 (in Study G) | **Fail**: pyseer not installed, no genome-wide PCs, fallback logit did not converge | same |
| L2 false-rescue audit | Of 366 S rescues: 284 on the tied tier, 82 above τ; markers S266R 163, A381P 23, P334A 21, N345K 0 | `RC/studyH_O0_Part1_report.md` A2 |
| L2 clade-marker alleles (genotype-only definition) | S266R (lineage2.2.3, carried by 0.972), N345K (lineage1.2.2, 1.000), A381P (lineage2.2.1, 0.761), P334A (lineage2.2.2, 0.796); 357 of 558 L2 S carriers carry one | `LG/PostG_GapResearch.md` §2.2 |
| Late sensitivity analyses (do not replace primary) | s = 0.01: Δsens 0.0544 [0.0224, 0.1037], Δspec −0.0299 [−0.0590, −0.0214]; target-quantile: Δsens LB 0.00805 (not > 0.01) (rounded) | `RC/studyH_O0_Part1_report.md` A1 |

## 4. Study H (phylogeny-guarded rescue, frozen; external test never run)

| Fact | Value | Source |
|---|---|---|
| Design status | Chosen after seeing CRyPTIC ETH labels in F and G; "no CRyPTIC result in Part 2 is evidence of generalisation" | `LG/StudyH_Plan_v1.md` §0 |
| Freeze | A45; plan sha256 5dd17d1b…cdd51; tag `studyH-plan` | REPO: `AMENDMENTS.md` line 445 |
| Locked model | `model_fitch.joblib` sha256 f8509247abfb945c13f343fb6a304001da2f86937cdcbeeb1e54ee3f983cd28b | `TG/scorer/studyh_scorer/outputs/studyH/locked/lock.json` |
| τ | −0.22517993338392062 = max of lineage 0.99 quantiles of rule-negative S scores (L1 −1.0408, L2 −0.2252, L3 −1.6380, L4 −1.7013) (rounded except τ) | lock.json `lineage_quantiles`; REPO `AMENDMENTS.md` A45 |
| Training n | 9,281 rule-negatives, 300 R | lock.json |
| In-sample S spend at τ | L1 1/457, L2 78/3,110, L3 2/733, L4 1/4,681 | lock.json `in_sample_spend` |
| Fitch clade-restricted alleles | N345K only (Fitch m = 1, c ≥ 10). S266R 374 carriers / 9 origins; A381P 204 / 2; P334A 41 / 5. kNN rule flags 7 | lock.json; `RC/studyH_O0_Part1_report.md` A3 |
| FC4 pass rule | pooled β > 0 and one-sided p < 0.025 in both models, and L2 and L4 slopes positive | `RC/studyH_O0_FC4_report.md` |
| FC4 pyseer 1.3.11 LMM (masked convergent ethA exposure) | pooled β 0.16711861988518448, SE 0.00733918896235647; L2 β 0.1970786420573408; L4 β 0.13821131609235954; one-sided p recorded 0.0 (normal tail) | `RC/studyH_O0_Part1_report.md` A3 |
| FC4 Firth logit, PC1–20 + site | pooled β 2.5035549096948744, SE 0.1447641913682419; L2 2.7202575976623344; L4 2.875406241077184 | same |
| FC4 verdict | PASS (association only; kinship from core SNPs with AMR loci removed) | same |
| BLOSUM62-sum exposure | negative slope; not part of pass rule | same |
| Pre-registered endpoints (fixed sequence H1 → H2 → H3) | H1 within-rule-negative AUROC, 12-SNP-cluster bootstrap 2,000 draws, LB > 0.55; H2 ΔAUROC split − unsplit, LB > 0; H3 binary IUT Δsens LB > +0.01 and Δspec LB > −0.03 (margin anchored to Kulkarni 2025 ETH −3.7 pp) | `LG/StudyH_Plan_v1.md` lines 172–176 |
| Plan's original genotyping primary | CRyPTIC `clockwork` (cortex + samtools, adjudicated by minos); the streamed bwa-mem/bcftools targeted pipeline replaced it via later amendments (A46/A47) | `LG/StudyH_Plan_v1.md` line 155; `A47_draft.md` §1 |
| Status after bridge 2 | Exploratory; external test not run | `TG/bridge2/bridge2_gate.json` `one_shot_rule` |

## 5. Targeted genotyping pipeline and bridges

### 5.1 Bridge 1 (pipeline A46, tg-v2.0; seed 20261114; 100 CRyPTIC isolates) — FAIL

| Fact | Value | Source |
|---|---|---|
| G1 per-variant | 1,593/1,608 = 99.07% PASS (0 ours-only, 15 CRyPTIC-only); 5 target genes 152/157 = 96.8% | `TG/BRIDGE_GATE_REPORT.md` |
| G2 ETH prediction (proxy rule) | 98/100 FAIL | same |
| G3 large ethA deletions | 9/9 PASS | same |
| Causes | 3 genome-ordered FASTQs (breadth 51%, 47%, 77%) → 11 of 15 misses; FRS ≥ 0.9 dropped 4 true indels (FRS 0.86–0.89); 1 proxy-rule representation difference | same |
| Re-filter at FRS ≥ 0.75 (in-sample, dev) | 1,598/1,608 = 99.38%; 5 genes 155/157 = 98.73%; 0 new false positives | `LG/studyH_targeted/production_A47/A47_draft.md` §1 |
| Throughput | 3.36 MB/s aggregate at 4 streams; median 168 MB/sample downloaded; ~1.2 MB stored | `TG/BRIDGE_GATE_REPORT.md` |

### 5.2 A47 fixes (pipeline tg-v2.1-A47)

Genome-order check (first 1,000 reads; ordered if non-decreasing in ≥ 90% of steps or span < 10% of genome); full-file retry if capped breadth < 0.95 or median target depth < 30×; QC Q1 genome ≥5× breadth ≥ 0.90, Q2 target ≥5× breadth ≥ 0.98 (deletion spans explained), Q3 median depth ≥ 15×; FRS ≥ 0.75 + ≥ 5 alt reads (the trained feature convention); read-resolved large-deletion tokens; ETH calls only from the locked scorer. Source: `A47_draft.md` §3–4; `TG/prod/BRIDGE2_GATE_PRESPEC.md`.
- Order check on bridge-1 runs: 3 ordered runs span 0.05–0.06% of genome; 5 normal runs ≥ 99.6% (`A47_draft.md` §4a).
- A47 commit: repo commit 06891766b6105dc6a10f6f58ad83875075b64802, message "Record Study H amendment A47 before bridge 2.", committer time 2026-11-14T19:09:32Z = 15 Nov 2026 00:39:32 IST (REPO: list_commits on `prereg/StudyH_A47.md`). Bridge-2 batch start is about 00:40 IST (derived: finish 16:20:06 IST minus wall_s 56,388.2, `TG/bridge2.log`). The box file `A47_draft.md` still carries its old "DRAFT, not committed" header.

### 5.3 Bridge 2 (one-shot; seed 20261115; 100 primaries + 5 activated replacements) — FAIL on G5 only

| Gate | Rule | Result | Source |
|---|---|---|---|
| G1 overall variant agreement | ≥ 99% over ≥ 300 | 1,633/1,640 = 0.99573 PASS (2 ours-only, 5 CRyPTIC-only) | `TG/bridge2/bridge2_gate.json` |
| G2 five-gene agreement | ≥ 98% | 144/145 = 0.9931 PASS (0 ours-only, 1 CRyPTIC-only) | same |
| G3 Stage-1 agreement (locked scorer on our vs CRyPTIC genotypes) | ≥ 99% | 98/98 = 1.0 PASS | same |
| G4 large-deletion recall (5 genes) | 100% | 15/15 PASS | same |
| G5 sampled runs passing QC | ≥ 98% | 98/105 = 0.93333 **FAIL** | same |
| VERDICT | all must pass | **FAIL** → Study H exploratory, no further pipeline iteration for confirmatory claims | same |

Report-only (same file): full-file retries 7; genome-ordered whole-mode runs 0; pairing fallback 1 (ERR4796314); mixed-site median 263; our Stage-1 vs CRyPTIC catalogue prediction 97/98 (1 rule-difference isolate ERR5917684, large ethA/ethR deletion).
- QC failures (all after full file): ERR2510416, ERR3287586, ERR4812092 (Q2 only); ERR4812871, ERR8975182 (Q1+Q2); ERR4813051, ERR4813309 (Q1+Q2+Q3). 6 of 7 in stratum C, 1 in A. 5 replacements activated; stratum C replacements ran out (`TG/bridge2/bridge2_gate_per_isolate.csv`).
- Pre-run truth counts: 163 target-gene variants, 1,524 panel coding variants, 23 large-deletion events in 11 isolates, CRyPTIC ETH calls R 49 / U 37 / S 14 (`TG/prod/BRIDGE2_GATE_PRESPEC.md`).
- Bytes: primaries 17,593,807,805; replacements 880,596,679 (`TG/bridge2.log`). Wall time 56,388 s is inflated by host pauses and is not a pipeline throughput figure.

### 5.4 Gate-script incident (disclose)

- First gate run crashed before any comparison: `ValueError: unexpected '{' in field name` at `bridge2_gate.py` line 83, from brace quoting in the scorer command string passed by the launch script (`TG/bridge2.log`).
- Log marker: `BRIDGE2_GATE_RERUN_AFTER_SCORER_CMD_QUOTING_FIX Sun Nov 15 16:30:09 IST 2026` (`TG/bridge2.log`).
- Re-checked this session: sha256 of `prod/bridge2_manifest.csv`, `prod/bridge2_replacements.csv`, `run_batch.py`, `prod/geno.py`, `prod/bridge2_gate.py`, `prod/BRIDGE2_GATE_PRESPEC.md` all equal the values in `TG/bridge2/inputs.sha256`; `genotypes_isolates.tsv` and `genotypes_variants.tsv` equal `TG/bridge2/genotypes.sha256`. So the gate code and inputs were unchanged by the fix.

## 6. Numbers NOT cleared (do not cite)

- "Four of the QC failures are small files of 18–76 MB": not found in a file this session.
- Any external-cohort R/S count for Study H as a result (labels were never opened for Study H; counts in `PostG_GapResearch.md` §0 are metadata scouting).
- Study E/E2 numbers unless re-checked against repo `outputs/stage9`/`stage10`.
- Study F confidence intervals (not captured).

## 7. Added 15 Nov 2026 (Phase 2): WHO 3rd-edition grading of the four L2 clade-marker alleles

Source: WHO catalogue 3rd ed., Web Annex C "Simplified Graded Mutation List" (iris.who.int bitstream 2a68c6ec-3d79-4698-ae19-3b9165d2ef80, file B09961-eng.xlsx, downloaded this session to `LG/paper/lit2/who3/`; extract in `LG/paper/lit2/who3/who3_ethA_check.txt`).

| Allele (Ethionamide) | Initial grading | Final grading | Change icon |
|---|---|---|---|
| ethA_p.Ser266Arg (S266R) | 3) Uncertain significance | 3) Uncertain significance | 0 |
| ethA_p.Asn345Lys (N345K) | 3) Uncertain significance | 3) Uncertain significance | 0 |
| ethA_p.Ala381Pro (A381P) | 3) Uncertain significance | 3) Uncertain significance | 0 |
| ethA_p.Pro334Ala (P334A) | 3) Uncertain significance | 3) Uncertain significance | 0 |

Note: the legend defines icon 1 as "No change"; icon value 0 is not defined in the legend. Cite only the grading ("uncertain significance in the 3rd edition"), not a change claim. WHO count columns are not cited (different dataset).

Protocol timing: Study G plan tag and the A45 Study H freeze were made in November 2026, after the 3rd edition release (30 Oct 2026). The 2nd edition was used to match CRyPTIC v3.4.1 PREDICTIONS (Gate 0). Do not claim the locks predated the 3rd edition.

## 8. Added 15 Nov 2026 (Phase 2): figure data and L2 strata

- L2 strata of the 366 S rescues: marker only 181, marker plus another ethA allele 26, non-marker missense only 105, LoF or promoter 54, other 0. Eight of the 366 also carry an inhA or fabG1 non-synonymous allele (`RC/studyH_O0_Part1_report.md` A2). Derived: 366 − (163 + 23 + 21) = 159 carry none of the four markers (consistent with 181 + 26 = 207 marker carriers).
- Fitch mask table `TG/scorer/studyh_scorer/outputs/studyH/O0/mask_cryptic.csv`: 306 uncatalogued ethA alleles; 18 have ≥ 10 carriers; Fitch flags 1 (N345K: 147 carriers, 1 origin). S266R 374/9, A381P 204/2, P334A 41/5 (matches §4). kNN rule flags 7 (Part1 A3).
- Fig. 1 per-lineage counts come from `LG/postg_sources/studyG_outputs/T3_folds.csv` (same values as §3 per-fold row).

## 9. Added 15 Nov 2026 (Phase 2): model details used in Methods

- Study G Stage 2: logistic regression, L2 penalty, C = 1.0; rung chosen per target by leave-one-source-lineage-out McClish pAUC (specificity window [0.859, 1]), simplest rung within 1 SE of best; selected L2 B2, L3 B3, L4 B3; label "post-hoc-informed internal validation after Study F"; 24 L2–L4 isolates with catalogue prediction F excluded (7 R, 17 S); bootstrap refits features, model and threshold, B = 5000, seed 20261114 (`RC/studyG_StudyG_DevResult.md`).
- Gate 0 Stage-1 sensitivity 0.8018927444794953, specificity 0.9267470371883939 (same file).
- L2 tied tier: τ equals the score of an isolate whose only B2 feature is one rare non-synonymous ethA allele (`RC/studyH_O0_Part1_report.md` A2).
- Study H locked model: logistic score with features split into convergent vs clade-restricted classes (non-synonymous count, BLOSUM, dosage, min RSA, min distance) plus LoF, promoter, inhA/fabG1; s = 0.01; label "post-hoc-informed development (after Studies F and G)"; lock stamp 2026-11-14T20:38:12 IST (lock.json).
- FC4 core sites 10,148; FastTree on 11,289 isolates (Part1 A3, §1 above).
- Pre-Freeze-1 development: amendment A1 records that the Stage 1 development pilot ran before Freeze 1 (10 Nov 2026, 23:18:43 IST); Freeze 1 sign-off still pending (`LG/AMENDMENTS.md` A1; `LG/paper/main.tex` contributions). NOVELTY.md's "A18" label was wrong; use A1.
- Pipeline depth cap 60×; QC Q2 over the 65 target regions (`TG/prod/BRIDGE2_GATE_PRESPEC.md` lines 24, 36).
- 357 of 558 L2 catalogue-negative S carriers of an uncatalogued ethA missense allele carry one of the four markers (against 20 of 77 R carriers). Marker "share" = share of that sublineage carrying the allele. All four have 0 catalogue-negative carriers outside their own lineage (`LG/PostG_GapResearch.md` §2.1–2.2; `C_variants.csv`).
