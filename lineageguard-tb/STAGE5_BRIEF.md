## Stage 5 brief for the coding agent (LineageGuard-AMR; repo nipun-gupta/tmp-7983f18cbb93bd4d)

**Background.**

- Read `Stage4_Gap_Panel.md` (11 Nov 2026) first. Gap IDs (C4-…) and the candidate names refer to it:
  - SSX: sign-safe expanded editing;
  - KEB: knowledge-anchored empirical-Bayes refit;
  - HTM: heterogeneity-aware marginalisation;
  - LFR: label-free recalibration;
  - E8: Group DRO.
- Starting point: `main` at tag `freeze1-rc2` (`17786c83`), with A1–A22 committed.
- Study A (AP-4) and Study B are **reported nulls** (H1 vetoed; H2-d). Nothing in Stage 5 may re-open, re-label or re-analyse them as successes.
- Study C is a **new, separately pre-registered** study.
- The panel was written by one agent playing five roles. No subagents were used.

### Hard boundaries (any violation stops the run)

1. **No unsealing. No held-out reads.**
   - Do not call `unseal`, `read_sealed` or `open_with_private` on real data, or the outer runner. Do not decrypt anything under the sealed stores.
   - Sealed outer folds are touched **once**, and only after T6 (Study C registered and tagged), and only through the custodian process. That run is **not** part of Stage 5.
2. **Which labels you may use (unchanged U3).**
   - fold_L4 source: all arms, including the LLM.
   - fold_L2 and fold_L3 sources: deterministic arms, oracles and ceiling models only. No LLM.
   - fold_L1 source: never label-used.
   - Pseudo-target labels may be used **only** by: (a) oracles, (b) the ceiling model, and (c) the scoring of a method after its fold-local, source-only fit. They are never used to set a hyperparameter of a method.
3. **The LLM is the frozen Grok editor (A19/AP-12) wherever an LLM is used.**
   - Use the same pinned runtime and artefacts as Stage 4.
   - No hosted API, no API keys, no spending, socket guard on.
   - Prompts and packs are frozen and hashed **before** the first call.
   - **No prompt or pack iteration in response to outputs.**
   - Three repeat sessions per prompt; record agreement.
   - Grok's cut-off remains UNVERIFIED. State this in every LLM output file.
4. **Do not change** δ (0.005; rule unchanged), the safety margins, H1/H2, AP-4, or any Study A/B result file. Never edit committed outputs; write new files under `outputs/stage5/`.
5. **Prohibited moves.** Do not:
   - tune on test data;
   - suppress all lineage-associated features;
   - treat Group 3 or unlisted variants as neutral;
   - edit protected coefficients downward or flip any sign;
   - use causal wording;
   - make a clinical claim.
6. **Log every change in `AMENDMENTS.md`** (A23 onward) with:
   - IST and UTC timestamps;
   - what changed and why;
   - "informed by dev pilot / U3 / veto: yes/no";
   - effect on sealed data: none.
7. **Custodian steps deferred.** Keep `data/custodian/seal.key` in place: no delete, no move, no re-seal.
8. **Do not invent.** Every number traces to a JSON with its SHA-256. Write UNKNOWN where a value was not observed. Do not contact anyone.
9. **Budget (hard caps; stop and report when reached):**
   - ≤ 48 CPU-hours total;
   - ≤ 600 Grok calls total (prompts × chunks × 3 repeats), fold_L4 only;
   - ≤ 4 candidate methods plus E8;
   - no extra candidates, no re-ranking.
   - Log the running totals to `outputs/stage5/budget_log.json`.

### Tasks, in order

- **T0. Pre-commit the Study C exploration plan (before any Stage 5 compute).**
  - Write `prereg/StudyC_Exploration_Plan.md`, copying from `Stage4_Gap_Panel.md` §6:
    - the ordered candidate list SSX → KEB → HTM;
    - LFR as an optional add-on, pre-declared as the composite "selected + LFR";
    - E8 as a comparator;
    - gates G0–G3 with the exact thresholds;
    - every grid (below);
    - the budget;
    - the rule "the first method passing G0–G3 per drug is carried forward; pooled dev results act only as vetoes (§12.5 option A)".
  - Append A23: "Study C exploration plan pre-committed; informed by dev pilot: yes (Stage 4 descriptives); sealed: none."
  - Hash-chain entry in `logs/label_access.jsonl`.
  - Tag `studyC-explore-plan`.
  - **Acceptance:** the tag exists before any file in `outputs/stage5/` other than `budget_log.json`.

- **T1. Ceiling gate G0 (dev only).**
  - For every dev pseudo-target (folds L2–L4, the ≥ 100 rule; 6 RIF and 9 INH):
    - fit the **same model family in the same feature space**, trained on the pseudo-target itself;
    - use 5-fold cross-fitting with folds formed by isolate clusters (the existing SNP-cluster definition);
    - choose λ by inner CV inside each training split;
    - record Brier(B0) − Brier(ceiling).
  - Also report:
    - Murphy REL, the calibration slope and CITL for B0 (C4-8);
    - the **addressable share** of R_notprot: the fraction of R isolates without a protected feature that carry at least one non-protected non-silent target-gene variant.
  - Output `outputs/stage5/ceiling.json`.
  - G0 per drug: median ceiling gain ≥ δ. If G0 fails for a drug, stop T2–T4 for that drug and go to T7.

- **T2. SSX (rank 1).**
  1. **Eligibility list.** Build it from the frozen pack:
     - non-protected blocks whose members are all non-silent variants in RIF: rpoB; INH: katG, fabG1–inhA and its promoter, the ahpC region;
     - excluding Group 4/5 and synonymous variants;
     - include pooled gene×consequence aggregates.
     - Hash the list.
  2. **Action space.**
     - Multipliers {0, 0.5, 0.75, 1, 1.25, 1.5, 2} on non-protected blocks.
     - An additive move a ∈ {+0.25, +0.5, +1.0} logit on eligible blocks, including blocks with β = 0.
     - B ≤ 20; κ ≤ 1.0 (the cap applies to upweights and additions).
     - No sign flips, no intercept edits, protected blocks untouched. P is applied after editing.
  3. **Oracle (G1).** Greedy forward, plus beam-20 at B ≤ 5 as a reliability check, using pseudo-target labels. G1 = median H_oracle(SSX) ≥ δ per drug. Report:
     - the step paths, with block, grade, consequence, β sign and action;
     - ΔBrier split by cell (R_notprot, S_notprot, R_prot, S_prot).
  4. **Realised methods (G2).** All selection is fold-local and source-only:
     - **E-SSX** (deterministic): a fixed pack rule. Upweight or add the eligible blocks ranked by pack evidence. B and a are chosen by inner leave-one-source-lineage-out CV on the source.
     - **G-SSX** (Grok, fold_L4 only): Grok proposes actions with evidence IDs from frozen prompts. Same B/κ caps.
     - **Controls:** masked-name Grok, shuffled-annotation Grok, identity editor, and random-eligible R1 (100 draws).
  5. G2 = median Δ ≥ δ/2 and Δ > 0 on at least ⅔ of pseudo-targets. G-SSX is judged on fold_L4 only and labelled "n = 5, descriptive" there.
  6. G3: dev sensitivity/specificity within the protocol margins.

- **T3. KEB (rank 2; run only if SSX fails G1, G2 or G3 for that drug).**
  - Refit with feature-specific penalty factors and prior means. Two variants: factors from pack annotations (E6-type) or from frozen Grok scores (E7-type; fold_L4 only).
  - **Constraints:**
    - protected coefficients keep their sign and stay ≥ the floor that keeps lone carriers above the source-locked threshold;
    - eligible non-protected variants have prior mean ≥ 0.
  - **Grid:** global strength {0.25, 0.5, 1, 2, 4} × factor family {pack, Grok}.
  - The realised fit is selected by inner leave-one-source-lineage-out CV.
  - The oracle over the same grid (using pseudo-target labels) gives G1.
  - Report the drift of every protected coefficient.

- **T4. HTM (rank 3; only if KEB also fails).**
  - Estimate per-feature between-lineage variances τ_v² by empirical Bayes from the source lineages, shrunk toward a prior from either pack rules or frozen Grok transferability ratings.
  - Predict by Gauss–Hermite quadrature over u ~ N(0, diag τ²).
  - Apply the classification-preserving floor for Group 1/2 carriers.
  - τ-scale grid {0.25, 0.5, 1, 2}. Inner leave-one-source-lineage-out selection for the realised method; the oracle over the grid for G1.

- **T5. Add-on and comparators (descriptive, for every method that reached T2–T4).**
  - LFR: EM prior-shift with bias-corrected calibration, label-free, applied after the method, with the floor. Report the estimated target prevalence with a bootstrap CI.
  - E8: lineage Group DRO.
  - All dev results go in one table per drug, with gate outcomes.

- **T6. Freeze and register Study C (only for a drug where a method passed G0–G3).**
  - Write `prereg/StudyC_Preregistration.md` (status REGISTERED), replacing the draft's status line. Keep the draft's estimation-only analyses as secondaries.
  - **Contents:**
    - the selected method, code commit, config, prompt/pack/response hashes, grids and the fold-local selection rule;
    - **Primary:** one-sided superiority Δ = Brier(B0) − Brier(method) > 0 on equal-lineage macro-Brier, outer folds L2–L4, α = 0.05, Holm across drugs. Only drugs that passed the gates enter the family; record the vetoed drugs as such.
    - **Material-gain secondary:** point Δ ≥ δ and lower bound > 0. The words "material gain" may only be used if this holds.
    - **Safety co-primaries:** the protocol's sensitivity/specificity non-inferiority margins.
    - **Key secondaries (own Holm family):** worst-lineage Brier; R_notprot sensitivity and Brier; calibration slope and CITL; drop-site sensitivity analysis (S9); exclusion of WHO borderline-mutation carriers.
    - **Disclosure (C4-4):** outer-target isolates were dev pseudo-targets in other folds. The analysis is a sealed-label re-estimation within an internal benchmark, not independent validation.
    - The Grok cut-off is UNVERIFIED.
  - Append A24. Hash-chain the label log. Tag `studyC-freeze`.
  - The one sealed outer run happens **later**, through the custodian, from that tag only.

- **T7. Report.** Write `STAGE5_REPORT.md` containing:
  - every gate value with its JSON SHA-256;
  - the budget used;
  - every attempt, including failures (the forking-paths log);
  - for a drug where nothing passed, the null wording from `Stage4_Gap_Panel.md` §7, plus the strongest secondary dev findings, labelled "DEV-ONLY, descriptive".

### Acceptance tests (add to the test suite; all must pass)

1. `test_no_sealed_access`: the label-access log shows no sealed reads during Stage 5, and the hash chain is valid.
2. `test_plan_precedes_compute`: the commit time of `studyC-explore-plan` is earlier than every `outputs/stage5/*` file except `budget_log.json`.
3. `test_ssx_sign_safety`: for every SSX edit, sign(β′) = sign(β) or β = 0 with an additive move > 0. The block is on the eligibility list for additions. Protected β′ = β. The intercept is unchanged before P.
4. `test_ssx_caps`: number of edited blocks ≤ 20 and |Δ mean source logit| ≤ κ.
5. `test_no_neutral_or_suppression`: no Group 3/unlisted block is forced to 0 by rule, and no "drop all lineage markers" config exists.
6. `test_keb_protected_floor`: every protected coefficient keeps its sign and stays ≥ the floor, and lone carriers stay ≥ the threshold.
7. `test_floor_classification_preserving`: for HTM and LFR, every Group 1/2 carrier with p_B0 ≥ t has p ≥ t.
8. `test_hparams_source_only`: hyperparameter selection functions receive no pseudo-target label arrays (checked by an argument signature or a sentinel).
9. `test_llm_frozen`: prompt/pack hashes are committed before the first Grok call. There are 3 sessions per prompt, the response hashes are logged, and there are no LLM calls for fold_L2/L3.
10. `test_budget`: totals in `budget_log.json` are within the caps.
11. `test_ab_untouched`: Study A/B output files are byte-identical to the `freeze1-rc2` hashes.
12. `test_gate_rule`: the selected method equals the first in order that passes G0–G3, recomputed from the JSONs.
13. All 73 existing tests still pass.

### If no candidate clears the gates

- Register nothing as a "method" study.
- Keep the draft Study C as estimation-only, and report under §7 of the panel:
  - the null for each drug;
  - the ceiling and REL structural finding;
  - the strongest secondary dev gains with CIs;
  - INH L1 marked non-confirmatory.
- Studies A and B stay nulls.

### Deferred to the end (custodian steps, unchanged)

Appoint the custodian. Do the key transition. Run the single sealed outer evaluation from `studyC-freeze` only.
