# Cloud brief: Study G (ETH), for the Grok coding agent

**Spec:** `/workspace/lineageguard/StudyG_Plan_v2.md` (copy it into the repo as `prereg/StudyG_Plan_v2.md`). Where this brief and the plan differ, the plan wins. Read the plan's §0 change table first.

**Context:** read `Gemini6_CrossCheck.md` and `g_sources/` (counts, power, `Gate0_tolerance_LOCK.md`, `g6/`).

**Data:** CRyPTIC v3.4.1 (Zenodo 22128395). The box copies in `/workspace/lineageguard/data_g/` (`PREDICTIONS`, `EFFECTS`, `MUTATIONS`, `WGS_SAMPLES`) and `.firecrawl/` (`GENOMES`, `UKMYC_PHENOTYPES`, `DST_SAMPLES`, `SITES`) are MD5-verified against Zenodo. Re-download them in the cloud environment and check the MD5s:

| File | MD5 |
|---|---|
| PREDICTIONS | a9eff6b9c527b87a075f2973d052963c |
| EFFECTS | 15bc4e893c0dbcf417cd6e7c94e34517 |
| MUTATIONS | d5feeeae14304006ba67aaaef84cff03 |
| WGS_SAMPLES | ea798f4cfc28525cf394ff9196c93021 |
| GENOMES | ebd82e85f71e36de5da10e776b6afe4e |
| UKMYC_PHENOTYPES | 020b6c0af6c05e19610a59f5ef97b832 |

## Hard rules (stop immediately if any would be broken)

- **Sealed INH/RIF outer labels stay closed.** Do not decrypt, open, list the contents of, or load any `*.lgseal.age2` file or the custodian bundle. Study G needs none of them.
- **Data scope:** dev data only. ETH labels from CRyPTIC L1–L4 only. No external data download (GenTB, BV-BRC, TB Portals) without the user's explicit approval.
- **No tuning on an outer target fold.** The target is never used for rung choice, threshold, penalty, feature definition or any other decision. Fixed penalty C = 1.0.
- **Unlisted variants are never treated as neutral.** They get their own feature terms.
- **Banned features:** katG, rpoB, INH/RIF phenotypes, lineage labels.
- **No causal or clinical wording** in any output. Every results header carries the label "post-hoc-informed internal validation after Study F".
- **Never edit a pre-registered number after the tag.** Any change needs a new dated amendment (A44, …) committed **before** the affected code runs, with its reason.
- **No numbers without evidence.** Every reported number must trace to an output file in the repo.

## Step 1. Pre-registration commit (before any code that reads ETH labels for modelling)

1. Add `prereg/StudyG_Plan_v2.md`, `prereg/Gate0_tolerance_LOCK.md` (sha256 `a98a15e5e7b47e17799e0074e291b3885852936ce516a269eb5219a44d65e9b1`, verify it), `prereg/Gemini6_CrossCheck.md` and `prereg/g_sources/` (scripts and outputs).
2. Write `AMENDMENTS.md` entry **A43**: "Study G pre-registration v2 (changes C1–C13 per plan §0); Study F remains FAIL; G labelled post-hoc-informed internal validation after Study F."
3. Record the hashes of Study F's frozen B1/B2/B3/B5 feature code (G0-f) in A43.
4. Download AlphaFold `AF-P9WNF9-F1` (v6) and UniProt P9WNF9 JSON. Record their sha256 values in A43. Compute RSA (DSSP or FreeSASA, Tien 2013 scale; record tool and version) and Cα distances to the UniProt binding-site residues listed in plan §5. Commit the per-residue table. This step is label-free.
5. Commit, then tag `studyG-plan`. Report the commit SHA.

## Step 2. Gate 0 (tests in `tests/test_gate0_eth.py`; blinded to all LOLO scores; no model fit)

| Test | Requirement |
|---|---|
| G0-a | Per-isolate WHO v2 ETH call (R vs not-R) from our parser vs `PREDICTIONS.parquet` (catalogue WHO-UCN-GTB-PCI-2023.5, DRUG = ETH). Agreement ≥ 99.0% of isolates and ≥ 97.0% of PREDICTIONS R calls. Output the confusion table and a CSV of every disagreeing isolate with its variants. |
| G0-b | In-sample (HIGH quality, day 14, R/S, L1–L4, U = not-R, F excluded and counted): sensitivity in [0.65, 0.85] and specificity in [0.80, 0.97]. Reference values: PREDICTIONS give 0.806 / 0.925; A42 gave 0.811 / 0.923. |
| G0-c1 | 100% of ethA frameshift, stop and start-loss calls go to B1 and 0% to B2. Unit tests on synthetic rows cover `110_del_a`, `Q269!`, `Q269X`, `Q269*`, `M1I`, and minor-allele suffixes such as `746_ins_t:24`. |
| G0-c2 | In-frame indels (length % 3 == 0) go to the non-truncating non-synonymous class, never B1. |
| G0-c3 | **ethA gene deletions (`del_<fraction>`, e.g. `del_0.98`) are counted as truncating (B1).** Test on real rows: EFFECTS has 97 such ethA isolates, graded U 80 / S 17. |
| G0-c4 | Every row has a parsed position or `position_unknown = True`. Upstream ethA indels (including the 125 audit rows) go to the promoter-class feature. Zero rows silently dropped (assert input rows = routed rows). |
| G0-d | Parser in-sample ETH sensitivity ≥ 0.20. |
| G0-e | Per-entry table over all WHO v2 Group 1+2 ETH rows and the 78 gnomonicus R-producing entries (`g_sources/g6/g0e_entries.txt`). Each entry is classed matched / LoF-rule / zero-carrier / unexplained, with alias checks (fabG1 c.-15C>T ≡ inhA_c.-777C>T; mabA ↔ fabG1; etaA ↔ ethA). **Zero "unexplained" entries required.** |
| G0-f | Aggregation rules are recorded and unit-tested: F's B3/B5 by hash; B6 uses the minimum RSA and minimum distance over the isolate's rare non-synonymous ethA variants, plus their count. |
| Stage split | Stage 1 uses only the per-fold de-leaked Group 1+2 rule plus the WHO ethA-LoF expert rule. Assert that gene deletions, upstream indels, S-graded truncations and in-frame indels never set a Stage-1 R call. |

**If any G0 test fails: STOP.** Write `outputs/studyG/GATE0_FAIL.md` (failing test, counts, example rows) and fit nothing.

## Step 3. Dev-only run (only after Gate 0 passes, at the `studyG-plan` tag or a later amendment tag)

- **Folds:** outer targets L2, L3, L4. Source = the other three of L1–L4. L1 is source/descriptive only.
- **Catalogue:** rebuild the de-leaked catalogue per fold from source lineages only (F's procedure).
- **Rung selection:** ladder B1 < B2 < B3 < B5 < B6, run leave-one-source-lineage-out on the source rule-negatives. Use the lineage-stratified McClish pAUC over specificity [0.859, 1], SE by source site-cluster bootstrap (B = 500, seed 20261114), and the 1-SE simplest rung. **B6+ (ethR/mshA) is secondary and excluded from selection.**
- **G1:**
  - Fit on the source rule-negatives.
  - q = 0.015 × S_src / S_src,rule-neg.
  - τ is the (1 − q) quantile of the outer model's scores on source rule-negative S isolates.
  - Ties at τ: a seeded random fraction (seed 20261114) such that the expected source spend equals 0.015 exactly; also compute the expected-value version.
  - Apply τ unchanged to the target.
  - Pooled Δsens and Δspec from per-fold binary calls.
  - Lineage-stratified site-cluster bootstrap, B = 5,000, refitting the full pipeline in each replicate.
  - Success: LB95(Δsens) > 0.01 AND LB95(Δspec) > −0.03.
- **Fixed sequence:** G2a only if G1 passes; G2b only if G2a passes. Each is one-sided at α = 0.025.
  - **G2a:** composite (rule-positives ordered by B0 source log-odds, then rule-negatives by the stage-2 score) vs the B0 graded-catalogue ROC, McClish pAUC over specificity [0.859, 1]. Success: LB > 0.
  - **G2b:** composite vs the B1 composite.
- **Pooled ranking metrics:** lineage-stratified only (pairs within lineage, weighted by n_R × n_S). Raw concatenation is reported once, labelled as an artefact.
- **Falsification checks FC1–FC4:** exactly as in plan §7, including FC3's removal of recurrent-only carriers, and site + plate design in FC4. Use pyseer LMM if it installs; otherwise the specified logistic fallback. Report which one ran.
- **Sensitivity analyses:**
  - wild cluster bootstrap with Webb 6-point weights
  - count of degenerate resamples
  - s = 0.01 and s = 0.02
  - label-free target-quantile thresholding
  - expected-value tie credit
- **CFZ and BDQ:** descriptive, per lineage only. No CFZ/BDQ model endpoints.

## Required output tables (`outputs/studyG/`, CSV + one Markdown report `StudyG_DevResult.md`)

| # | Table | Contents |
|---|---|---|
| T0 | Gate 0 | G0-a confusion; G0-b sensitivity/specificity; G0-c routing counts by class; G0-e per-entry table; pass/fail per test |
| T1 | Cohort | n, R, S, rule-pos R/S, rule-neg R/S, sites, F excluded, by lineage and pooled. Compare with plan §4.1 and explain any difference over 1%. |
| T2 | Rung selection | Per outer fold: inner pAUC ± SE per rung, best rung, selected rung |
| T3 | G1 | Per fold and pooled: τ, tie fraction, source spend, rescued R/S, Δsens and Δspec with 95% CI (site-cluster) and wild-bootstrap CI, IUT p-value, PASS/FAIL |
| T4 | G2 | G2a/G2b pAUC per arm, Δ with CI, tested or not (fixed sequence), PASS/FAIL |
| T5 | Falsification | FC1–FC4 metrics, CIs, pass/fail; the pooled-synonymous secondary |
| T6 | Carrier strata | Within the B6 nonzero pool and the ethA U-missense carrier stratum: n, R, prevalence, absolute AUROC/AUPRC for B2, B3, B5, B6, B2_syn, and the within-stratum comparisons. Never against a constant baseline. |
| T7 | Secondaries | ΔAUROC; Δsens at specificity 0.931 and 0.859; inhA/fabG1-wt Δsens with prevalence-scaled reference; per-site results; calibration; B6+ |
| T8 | Per-lineage forest data | All endpoints |
| T9 | CFZ/BDQ descriptive | Per lineage |
| T10 | Pre-commitment | Which row of plan §11 applies, and the exact claim sentence allowed |

**Reproducibility:** seeds, package versions, commit SHA and the data MD5s go in the report header.

## Stop rules

1. **Gate 0 fails** → stop; write GATE0_FAIL.md; no fit.
2. **Sealed files:** any code path that would touch sealed files → stop and report.
3. **Need to change the spec:** if any pre-registered choice cannot be implemented as written (e.g. the AlphaFold file is unavailable, or DSSP fails), stop before running G1. Write the proposed amendment A44 with its reason, commit it **before** the affected code runs, and flag it in the report. Never change margins, spend, δ, window or sequence.
4. **G1 fails** → do not test G2a/G2b. Report the remaining secondaries and falsification checks descriptively, and stop. No new margins and no re-runs with altered settings.
5. **Data discrepancy:** T1 cohort counts differ from plan §4.1 by more than 2% → stop and report before fitting.
6. **Bootstrap failure:** more than 5% of replicates fail to fit → report and stop, rather than silently dropping them.
7. **After the run:** stop and hand back `StudyG_DevResult.md`. No external-data step, paper edit or message to anyone.
