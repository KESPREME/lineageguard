## Stage 4 brief for the coding agent (LineageGuard-AMR; repo nipun-gupta/tmp-7983f18cbb93bd4d)

**Background.** Read `Stage3_Gap_Panel.md` (11 Nov 2026). Gap IDs (S3-, B3-, M3-, R3-) refer to it. The amendments are A1–A14 as committed on `main` (HEAD `143aa783`; tag `freeze1-rc1` = `a478c807`). The panel read `veto.json`, `STAGE3_REPORT.md`, `AMENDMENTS.md`, `open_decisions.yaml`, `prompt_sizes.json` and `llm_smoke.json` in full. It read `pilot_fold_L4.json` only partly, because of a byte cap. There is **no Study B code** in the repo.

### Hard boundaries (any violation stops the run)

1. **No unsealing. No held-out reads.**
   - Do not call `unseal`, `read_sealed`, `open_with_private` on real data, or the outer runner.
   - Do not decrypt anything under the sealed stores.
   - "Don't wait for the key" means custodian steps are **deferred to the end**. It never means unsealing.
2. **Which labels you may use.** Source sides only, under the existing U3 conditions:
   - fold_L4 source: all arms, including the LLM.
   - fold_L2 and fold_L3 sources: deterministic arms and the oracle only. No LLM on these sources.
   - fold_L1 source: never label-used.
3. **Models and spending.** No hosted LLM API, no API keys, no spending. The only network downloads allowed are the model/quantisation artefacts you choose in T4, from huggingface.co or a pinned GitHub release of the runtime. Hash every download. After downloading, run with `HF_HUB_OFFLINE=1` and the socket guard.
4. **Do not change** the primary endpoint, δ (0.005; rule unchanged), the margins, H1/H2, or the AP-4 outcome.
5. **Log every change in `AMENDMENTS.md`** with:
   - IST and UTC timestamps;
   - what changed and why;
   - "informed by dev pilot / U3 / veto: yes/no";
   - effect on sealed data: none.
6. **Custodian steps deferred.**
   - Do not re-seal, and do not run `scripts/custodian_transition*`.
   - **Keep `data/custodian/seal.key` in place**: no delete, no move.
7. **Prohibited moves.** Do not:
   - tune on test data;
   - suppress all lineage-associated features;
   - treat Group 3 or unlisted variants as neutral;
   - use causal wording;
   - make a clinical claim.

   In addition: no prompt or pack iteration in response to LLM outputs.
8. **Do not invent.** Every number must trace to a JSON with its SHA-256. Report UNKNOWN where a value was not observed. Do not contact anyone.
9. **Model and weight choice is yours (Grok).** Record the choice and its rationale. No one else picks it.

### Tasks, in order

- **T0. Verify, record AP-4, and tag `freeze1-rc2` (before T2–T6 compute).**
  - **Record the Stage 3 baseline.** Copy into `STAGE4_REPORT.md` §0, with file SHA-256 values:
    - A7 (AP-4) verbatim;
    - the 15-row `veto.json` table, the medians, δ, and the Room points and lower bounds.
  - **Per-chunk token counts.** Compute the **per-chunk** prompt token counts (system + task + one 20-block chunk, with the chat template) for every fold and drug, using the pinned tokenizer. `prompt_sizes.json` holds whole-pack counts only.
    - Report the maximum per-chunk count against `max_prompt_tokens` 16,384.
    - This is a label-free rendering. No model call.
  - **Append A-entries:**
    - **(a) Study A outcome:** "H1-RIF and H1-INH: insufficient headroom (median H_oracle 0.001134 / 0.002474 < δ 0.005); not tested; θ/TOST/safety to be reported descriptively from the deferred custodian run; Study B leads under its own veto; S3–S5 as planned." Use the committed AP-4 wording, with the numbers copied from `veto.json`. If they differ from the relayed values, use the JSON.
    - **(b) AP-11 Study B veto clarification.** Use the definition in `Stage3_Gap_Panel.md` §2: n = 50 draws on dev pseudo-targets (folds L2–L4, ≥100 rule); the greedy oracle in the common action space at the maximum over the grid, relative to P_50(B0); mean over draws; median over pseudo-targets; compared with δ; n = 20 descriptive; Room_B and its pooled lower bound reported. Pre-declared compute fallback: the first 10 pre-registered seeds if a timed dry run exceeds 24 CPU-hours per drug. Mark it "informed by U3/veto: yes; clarification".
    - **(c)** Pre-commitment: "Beam-oracle results are reliability diagnostics; they cannot alter AP-4's outcome."
    - **(d)** Deviation: dev LLM runs and Study B dev work proceed before Freeze 1 final at the user's instruction (11 Nov 2026); custodian steps deferred; no sealed access.
  - **Integrity record (R3-1).** Hash-chain `logs/label_access.jsonl` (each entry carries the previous entry's SHA-256). Commit the SHA-256 of every current sealed ciphertext and of `seal.key`'s *existence record* (path, size and mtime; **not** its contents) into `manifests/freeze1_rc2_manifest.json`.
  - **Tag `freeze1-rc2`, after T4's model pin and the Study B code (T2a) exist.** Order: T0 (a–d) → T2a → T4a → tag → then the compute in T1, T2b, T3 and T4b. The manifest status must read `RELEASE_CANDIDATE — not Freeze 1`.

- **T1. Study A negative-result tables and figures (dev data only).** Generate everything from existing Stage 3 JSONs, and from new dev-only runs where stated. Write to `outputs/stage4/`. Every figure carries a caption with its source JSON hash and the label "DEV-ONLY, descriptive".
  1. Veto table: all 15 fold × drug × pseudo-target rows, with:
     - H_oracle in the common space and in the Stage-2 space;
     - unedited Brier, δ, median, outcome;
     - Room and its 5th-percentile lower bound.

     Add a clarifying output field: "low-room sub-rule not applicable: hypothesis vetoed" (S3-4). Write it to the new file. Never edit committed Stage 3 outputs.
  2. Figure: per-pseudo-target H_oracle dot plot with δ and the median marked, one panel per drug. Mark INH L1 fold_L4 and label it "non-confirmatory pseudo-target".
  3. **Tabulate the diagnostics already in `pilot_fold_L4/L2/L3.json` but missing from `STAGE3_REPORT.md` (M3-2). Do not re-run.** One-axis ΔBrier comparison per pseudo-target:
     - E3 (selected) and nested E3;
     - E4, E5, C1;
     - uniform shrink at 0.75 and 0.5;
     - the R1 distribution, with E3's rank;
     - the oracle, as a κ × B grid, showing the saturation pattern (B3-1).
  4. Murphy decomposition and CITL table (B0, E3, E4, E5, C1). Editable-stratum (protected × R/S) Brier shares as stacked bars. Jaccard indices.
  5. INH L1 greedy-path table (B3-2): step, block, grade class, consequence, β sign, scale, ΔBrier, carriers. Summarise the fraction of the gain from negative-β blocks.
  6. **Oracle reliability (M3-1), only after A-entry (c).**
     - First tabulate the existing fold_L4 beam-50 (B ≤ 5, κ = 0.5) values against greedy at B = 5, κ = 0.5. The panel saw: RIF L2 +0.9%; RIF L3 and INH L1 equal.
     - Then run beam-50 at κ = 0.5 with B ≤ 20 on all 15 eligible pseudo-targets in folds L2–L4. This is deterministic and allowed under U3.
     - Report the beam/greedy ratios and the beam median vs δ, labelled `sensitivity — cannot change AP-4`.
     - If a timed dry run exceeds 12 CPU-hours per drug, use beam width 10. Log that before running.
  7. Sensitivities already defined: RIF L1-inclusive and 5-SNP; the 36-missing-runs drop.
  - Write `outputs/stage4/studyA_descriptive.json` and `make_figures.py` (deterministic; matplotlib; fixed seeds).

- **T2. Study B: implement, freeze, and run on dev pseudo-targets (route R-a; route R-b is deferred).**
  - **T2a. Implement per Protocol v2 §3.3, §10.1, §10.3, §12.3–12.4 and §13.2.** The panel's grep found no Study B code on `main`.
    - Support sampler: a simple random sample of whole 12-SNP blocks to n = 50 / n = 20 isolates. Redraw unless ≥2 R and ≥2 S, and record the redraw rate. Use the pre-registered seed list (write it to `config/studyB_seeds.yaml` if absent, generated from a fixed master seed, and commit it before any draw). Query = the pseudo-target minus the support blocks and their 12-SNP neighbours. Blocks never span support and query.
    - Arms: F1 (intercept-only on k), F2 (warm-start ridge update), F3 (non-protected refit with a source-anchored penalty), **F4 = B\*** (E3 edits + F2-style update), F5 (WeightLoop-style closed-form residual fit within the edit grid), F6 (the Study A LLM policy without labels), and the L_k harness (LLM given per-feature support R/S carrier counts only; **no isolate rows**).
    - P_k: the intercept refit on source + support with unit weights; the threshold stays source-locked.
    - λ for F2/F4: selected **fold-locally** on that fold's pseudo-target simulations by a pre-specified argmin.
    - Common action space (AP-3) and the protected set ({1}) for every editing arm.
    - Hierarchical bootstrap (draws, then query blocks): median, IQR, 10th–90th percentiles, fraction of draws with Δ > 0.
    - The AP-11 Study B oracle and veto.
    - The **custodian runner** for route R-b: a single script that takes `sealed_k`, the seed list and the frozen code, and emits only the pre-registered tables. It refuses to run without the custodian recipient and `--i-have-custodian-confirmation`. **Write and test it on synthetic data only. Do not run it on real data.**
      - The L_k arm in R-b would require the custodian to run the frozen offline LLM. AP-9 currently says "the custodian does not run an LLM" for Study A.
      - Record this as a **separate custodian-consent item**, not as a change to AP-9.
      - Implement L_k in the runner behind a flag that defaults to off.
    - Tests: block separation, redraw logic, no isolate rows in any L_k pack, protected invariance, deterministic outputs, refusal of the custodian runner.
  - **T2b. Run on dev pseudo-targets (after the rc2 tag).**
    - Folds L2, L3, L4; eligible pseudo-targets; both drugs; n = 50 and n = 20; deterministic arms (F1–F5) and the oracle.
    - Outputs: the Study B pilot quantities (across-draw SD of Δ for F1, F2, F4) and the **AP-11 veto** per drug, written mechanically to `outputs/stage4/studyB_veto.json`.
    - **L_k on fold_L4 only, and only if T4 is feasible:** pre-declare in the A-entry 10 draws per pseudo-target, R = 1 (plus 3 realisations on 3 draws as a noise check). Descriptive only.
    - If the Study B veto fires for a drug: record "H2-d: insufficient headroom". No sealed Study B run is needed for that drug.
    - If it does not fire: the confirmatory run waits for the custodian (route R-b). Record measured per-session wall times so the custodian's compute can be stated in advance.

- **T3. Secondaries S5 (and S4 preparation).**
  - **S5 (planted-confound recovery):** run on semi-synthetic data, using the deterministic arms now and the LLM arm if T4 is feasible. Report precision and recall.
  - **S4 (temporal regrading):** implement the WHO 2nd-ed. pack and the regrading join (2nd → 3rd ed.).
    - If the 2nd-ed. catalogue file is not already in the manifest, fetch it from WHO, hash it and record it. If it is unreachable, report UNKNOWN.
    - **Run S4 once only**, after the rc2 tag and with the T4 model, on the fold_L4 source pack. No reruns except for documented crashes with identical code.

- **T4. LLM-arm feasibility under the memory limit (your choice of build).**
  - **T4a. Choose and pin.** Use the constraints and options in `Stage3_Gap_Panel.md` M3-4: Q1 self-quantise from the hash-verified safetensors with llama.cpp; Q2 Microsoft ONNX int4 CPU; Q3 third-party GGUF; Q4 shorter prompts; Q5 a different machine.
    - **You (Grok) pick** the model and quantisation. Record in `config/open_decisions.yaml` → `llm`, and as an AP-8 amendment:
      - the base pin `microsoft/Phi-4-mini-instruct@cfbefacb99257ffa30c83adab238a50856ac3083`;
      - the quantisation type and tool;
      - the tool's commit or version;
      - the exact conversion command;
      - the SHA-256 of every model file;
      - the runtime version, CPU model and flags;
      - threads and batch sizes;
      - the measured peak RSS;
      - your rationale.
    - If you change the model family instead (e.g. to fit memory), record why. The cut-off must be published and before 30 Oct 2026, and the change must happen before any real-pack call.
    - **Any pack pruning or `chunk_blocks` change** must apply to all arms' shared pack. It must be decided from memory and token arithmetic only, and fixed in rc2 before any real-pack call. Prefer reducing `chunk_blocks` over removing fields. Never prune in response to outputs.
    - **Measured constraints** (`llm_smoke.json`):
      - MemAvailable 7,553,507,328 B = **7.03 GiB**;
      - MemTotal 15.6 GiB;
      - balloon 6 GiB (do not rely on it being released);
      - bf16 weights = 7.14 GiB, so **unquantised is infeasible**;
      - KV cache = 128 KiB per token (fp16).
    - Prefill must keep peak memory under the available RAM: SDPA or chunked prefill; last-token logits only. The current `local_hf.py` uses `dtype="auto"` and default attention.
    - Options and observed sizes and hashes are in `Stage3_Gap_Panel.md` M3-4 (Q1–Q5). The choice is yours.
  - **T4b. Smoke test, then determinism, then the dev descriptive check.**
    1. Synthetic or planted pack: record validity, repairs, edits and seconds per chunk.
    2. Determinism: the same chunk twice gives a byte-identical response.
    3. Only if (1) and (2) pass and the peak RSS has ≥0.5 GiB margin: **fold_L4 source pseudo-targets only** (RIF L2 and L3; INH L1, L2 and L3), both drugs, the L and X1 arms, frozen rc2 prompts, R = 5 (expected identical; report Fleiss κ).
  - **Logging:** every prompt and raw response verbatim under `logs/llm_calls/`, with:
    - SHA-256 of the input pack, prompt, response and model files;
    - token counts from the pinned tokenizer;
    - wall time;
    - schema-repair events.
  - **Report (descriptive only):**
    - ΔBrier vs B0, E3, the R1 distribution and C1;
    - S3 edit audit (attenuations on Group 4/5/silent vs Group 3/unlisted; protected-violation attempts blocked; κ vs E3);
    - CPU-hours against the 72 h cap.
  - **No prompt edits after seeing outputs.** A bug fix needs an A-entry and a full re-run, with both runs reported.
  - **If not feasible:** report why, with measured numbers, and stop T4. That is an acceptable outcome.

- **T5. Study C pre-registration draft (separate document, no computation).**
  - Write `prereg/StudyC_Preregistration_DRAFT.md`, "Anatomy of lineage-transfer error", following `Stage3_Gap_Panel.md` §5.
  - **Question and estimands.** The outer B0 Brier decomposition into:
    - CITL and slope;
    - the protected × R/S cells;
    - the editable stratum.

    Plus the share removed by C1. No hypothesis test of any editor.
  - **Data.** Confirmatory = the custodian's one-shot outer run (deferred). Dev pseudo-target values are exploratory.
  - **Disclosure.** State what developers have already seen (the Stage 2/3 fold_L4 cell shares).
  - **Status:** `DRAFT — not registered; needs guide approval; no Study C-specific computation before registration`. Commit it, but **compute nothing for Study C**.

- **T6. Tests.** Extend the suite:
  - Study B tests (T2a);
  - LLM backend load-time hash check for the chosen build;
  - the network guard;
  - prompt-log completeness;
  - the label-access hash chain;
  - the sealed-path guard on all new entry points;
  - byte-identical rerun of T1 and T2b JSONs.

  All tests must pass before the T7 write-up. Report the count.

- **T7. Write-up drafts in the repo.**
  - **`STAGE4_REPORT.md`, in the Stage 3 style:**
    - DEV-ONLY labels;
    - every number traced to a JSON with its hash;
    - the amendment log;
    - the veto and AP-11 outcomes stated mechanically;
    - what was not done, and why.
  - **`results_draft.md`, a thesis results chapter draft:**
    1. Cohort and mapping audit.
    2. Pilot and veto, stated as "insufficient headroom for attenuation-only coefficient editing under protection of Group 1/2 variants". Never "no lineage effect".
    3. Descriptive Study A diagnostics (T1).
    4. Study B dev results and veto.
    5. LLM descriptive check and S3 audit, if run.
    6. S5, and S4 if run.
    7. Limitations: the greedy oracle; the dev-held key and custodian deferral; WHO/CRyPTIC circularity; a small quantised model; internal benchmark only; no clinical validation.
    8. Placeholders, explicitly marked `PENDING CUSTODIAN RUN`, for Study A outer descriptive θ/TOST/safety and any Study B confirmatory result.
  - **Wording rules:**
    - equivalence is not evidence of benefit;
    - oracle headroom is an opportunity, not evidence;
    - lineage-*associated*, not causal;
    - no clinical claim.

Stop after T7. Do not unseal, do not re-seal, do not delete or move `seal.key`, do not run the custodian runner on real data, and do not call any hosted model.

### Deferred to the end (custodian steps, unchanged)

These happen only after Dr. Singh's consent and his `age1…` key:
1. Recipient commit and canary.
2. Re-seal and hash publication.
3. `seal.key` shred and log.
4. Freeze 1 final.
5. Freeze 2.
6. Custodian one-shot Study A outer run (descriptive θ/TOST/safety).
7. Study B custodian run, only for drugs whose Study B veto did not fire.
8. Study C confirmatory estimates, if registered.
