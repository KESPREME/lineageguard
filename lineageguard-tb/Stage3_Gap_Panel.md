# LineageGuard-AMR: Stage 3 Gap Panel (after the AP-4 veto)

**Project:** LineageGuard-AMR (Nipun Gupta, Moksh Maheshwari; guide Dr. A Robert Singh).
**Date:** Wednesday 11 Nov 2026, written 08:26–09:40 IST (UTC+5:30), which is 02:56–04:10 UTC.
**Status:** Development review only. Every number here is DEV-ONLY, from source-side pseudo-targets. No sealed lineage was read in this review. No clinical, causal or publication claim is made.

---

## 0. Method note (read first)

1. **One agent wrote all five reviewer roles.** In this session I had no tool for launching separate specialist agents, so I did not consult or "collaborate with" other agents.
   - Each role in §3 is a section I wrote under that role's brief.
   - §4 is me cross-examining each role from the others' viewpoints.
   - Treat this as a structured self-review, not independent expert review. The Stage 1 and Stage 2 panels carried the same disclosure.
2. **How the repo was read.**
   - The `cursor-origin` connector returned `upstream_failure` on 10 calls between 08:28 and 08:33 IST.
   - It recovered at about 08:37 IST. I then read these files on `main` (HEAD `143aa783d79b`, committed 2026-11-11 02:09:01 IST) with `get_file_contents` and base64-decoded them:
     - `STAGE3_REPORT.md`;
     - `AMENDMENTS.md` (A1–A14);
     - `config/open_decisions.yaml`;
     - `outputs/stage3/veto.json`;
     - `outputs/stage3/prompt_sizes.json`;
     - `outputs/stage3/llm_smoke.json`;
     - `pilot/headroom.py`;
     - `editors/llm_backend/local_hf.py`;
     - `outputs/stage3/pilot_fold_L4.json`. This one only partially: the tool's byte cap truncated it at 262,144 of 425,181 bytes, plus a 499-line INH excerpt. Both truncated copies are kept and labelled as such.
   - I also used `get_git_tree` (the full tree), `list_commits`, and `grep_contents` (to check for Study B code and for the Stage 3 diagnostics).
   - Copies and SHA-256 values are in `stage3_repo_copies/` (`SHA256SUMS.txt`).
   - The `freeze1-rc1` tag points at commit `a478c807c273` (per `STAGE3_REPORT.md`). The veto outputs were committed afterwards, in `143aa783`, as planned. I read `main`.
3. **Evidence labels.**
   - **[O]** observed in a file or page I read this session.
   - **[S3]** a Stage 3 repo output (O, from the files above).
   - **[P]** Protocol v2.
   - **[D]** `Decisions_and_Stage2_Gap_Panel.md`.
   - **[C]** my arithmetic.
   - **[I]** inference or opinion.
   - **UNVERIFIED** could not be checked.
4. **What I computed.** Only arithmetic on repo outputs and a memory estimate from the pinned `config.json`. I read no CRyPTIC data and called no LLM.
5. **Corrections to the brief's summary.** Two points in the summary I was given differ from what I read:
   - **Memory.** Available memory was 7,553,507,328 bytes, which is **7.55 GB = 7.03 GiB**, not 7.55 GiB. `MemTotal` was 16,780,623,872 B (15.6 GiB), and a memory balloon held 6,442,450,944 B (6 GiB) [S3 `llm_smoke.json`].
   - **Prompt tokens.** The 31,839 and 18,261 counts are **whole-pack** token counts of the rendered system-plus-task string, without the chat wrapper. They are not per-chunk counts [S3 report; `prompt_sizes.json`].

---

## 1. (A) What AP-4, as committed, says happens now

**Committed text.** `AMENDMENTS.md` entry **A7** (commit `18f799f8`, 2026-11-11 01:23:27 IST). Quoted verbatim:

> "## A7. AP-4. What happens if Family A is vetoed (U8)
> - **Status:** PROPOSED, adopted provisionally for Freeze-1-rc, pending guide sign-off. Written and committed before any U3 pilot output is computed or viewed.
> - **What changed:** If the pre-registered veto fires, Family A is labelled "insufficient headroom" and is not tested. θ, the TOST interval, and the safety co-primaries are still computed and reported as descriptive results. Study B (H2) becomes the lead confirmatory family, under its own pre-registered veto. Secondaries S3, S4, and S5 are reported as planned.
> - **Reason:** The consequence of a veto has to be fixed before the cross-fold headroom numbers exist. Deciding it afterwards would be a forking path."

**Machine-readable form** in `config/open_decisions.yaml` → `u8.if_family_a_vetoed`:
- `label: insufficient_headroom`
- `hypothesis_tested: false`
- `still_reported_descriptively: [theta, tost, safety_coprimaries]`
- `lead_confirmatory_family: study_B_under_its_own_preregistered_veto`
- `secondaries_reported_as_planned: [S3, S4, S5]`

**The protocol rule it applies** (Protocol v2 §11.1):

> "Headroom no-go. If the source-only pilot's median H_oracle < δ for a drug and study, that hypothesis is reported as **"insufficient headroom"** and not tested (Section 12.4)."

**Ordering check [O, `list_commits`].**
- AP-4 was committed at 19:53:27Z.
- `freeze1-rc1` was committed at 20:26:26Z.
- The fold_L2 U3 pilot stamp is 20:27:12Z.
- The veto was committed at 20:39:01Z.

So AP-4 predates every U3 output, as it claims. These are git committer timestamps, which the committer sets; they are not an external timestamp.

**The veto [S3 `veto.json`].** δ = 0.005; `floor_binds: true`. The statistic is the median, over eligible pseudo-targets in folds L2–L4, of greedy H_oracle in the common action space, at the maximum over B ∈ {5, 10, 20} and κ ∈ {0.1, 0.25, 0.5}.

| Drug | n eligible | Median H_oracle (common) | Median (Stage 2 G4/5-only space) | Share of δ [C] | ≥ δ | Room point / 5th-pct LB | Outcome |
|---|---:|---:|---:|---:|---|---|---|
| RIF | 6 (L1 excluded: 87 resistant 12-SNP blocks) | 0.0011342 | 0.0010525 | 22.7% | 0 of 6 | 0.000267 / 0.000176 | **insufficient_headroom; not tested** |
| INH | 9 | 0.0024736 | 0.0005297 | 49.5% | 1 of 9 (fold_L4 L1: 0.0066782) | 0.001812 / 0.001209 | **insufficient_headroom; not tested** |

**Mechanical consequence for Study A, with nothing added:**
- H1-RIF and H1-INH are labelled "insufficient headroom" and are not tested. Family A has no hypothesis left for Holm.
- θ_A, TOST and the safety co-primaries are still to be "computed and reported as descriptive results". These are *outer* (sealed-lineage) quantities. They can only come from the custodian's one-shot run (Protocol §5.2.4; AP-9), which is deferred.
- Study B leads, "under its own pre-registered veto".
- S3, S4 and S5 proceed as planned.
- AP-4 is still marked **PROPOSED … pending guide sign-off**. It was fixed before U3, so it binds. It must not be rewritten now that the outcome is known (gap S3-2).

---

## 2. (B) Study B: pre-registration status, the veto, and the route

**Pre-registered? Yes, in Protocol v2 [P].**
- **§3.3:** H2 and the support design.
  - Random whole-block support of n = 50 (primary) or n = 20, redrawn until it has ≥2 R and ≥2 S, with the redraw rate reported.
  - 50 draws, from a pre-registered seed list.
  - A disjoint, block-separated query set.
  - B\* = F4: E3 edits plus a warm-started ridge update, with λ chosen in the pilot.
  - L_k sees support-set per-feature R/S carrier counts only.
  - P_k is the source-plus-support intercept refit.
  - "A failed Study A is never relabelled as Study B."
- **§10.1:** hierarchical bootstrap.
- **§10.3:** Family B, α = 0.025, with Holm over H2-RIF and H2-INH at n = 50.
- **§5.2.3 and §5.2.5:** the custodian draws support from `sealed_k`; query sets stay sealed; support is released only after Study A results are locked.
- **§12.3:** the pilot computes "Study B quantities … using pseudo-target support draws".
- **§12.4:** the veto applies "for each drug and study".

**Implemented? No.** A `grep_contents` search of all code and config on `main` for "study b", "support set" and "query set" finds only:
- the AP-4 label strings (`config/open_decisions.yaml`, `eval/headroom.py`);
- call-count constants (`scripts/stage2_bootstrap.py`).

There is no sampler, no F1–F5, no B\*, no L_k harness and no Study B veto code [O].

**Does the Study A veto touch Study B? No.** It removes H1 only. AP-4 and §12.4 give Study B its own veto, which has **not** been computed.

**The gap (S3-1, Critical).** §12.3 defines H_oracle only for the zero-label setting ("after P"). The Study B veto quantity has no operational definition, and the Study A results are now known.

**My selection for that definition: AP-11.** It is a clarification, to be committed and tagged before any Study B number is computed. It is the literal transfer of §12.3/§12.4 to the Study B setting:
- For each fold in {L2, L3, L4}, drug, and eligible pseudo-target P (≥100 resistant 12-SNP blocks, AP-2):
  - take the 50 pre-registered n = 50 support draws from P's blocks;
  - query = P minus the support blocks and their 12-SNP neighbours;
  - H_oracle,B(draw) = Brier_Q(P_50(B0)) − Brier_Q(P_50(greedy oracle edit)), using the common action space (AP-3), the maximum over the same (B, κ) grid, and selection on query labels;
  - H_oracle,B(P) = the mean over draws, matching the E_draws in the θ_B estimand.
- The veto is the **median over folds and eligible pseudo-targets**, compared with δ = 0.005. n = 20 is descriptive.
- Room_B = H_oracle,B − H_F4 is reported, with the same 5th-percentile pooled lower bound procedure used in Stage 3.
- **Pre-declared compute fallback:** if a timed dry run shows more than 24 CPU-hours per drug, use the first 10 seeds of the list. This is declared in AP-11 *before* the dry run's results are seen.
- Mark it "informed by U3/veto: yes; clarification; no change to endpoint, δ, margins or H1/H2".

**Written expectation [I].** P_50 refits the intercept on target labels for every arm, including B0. That removes calibration-in-the-large, where much of the editable gain appears to sit (§3.3 M3-3). The Study B veto may therefore also fire. If it does, that is a result.

**Routes for running Study B without developers seeing held-out data:**

| Route | Description | Developers see held-out rows? | Verdict |
|---|---|---|---|
| R-a | Implement all of Study B. Run it on **dev pseudo-targets** (source sides of folds L2–L4; deterministic arms and oracle; the LLM arm on fold_L4 only, per the U3 conditions) to get the §12.3 quantities and the AP-11 veto | No | **Do now (pre-registered pilot work)** |
| R-b | Developers write, test (on synthetic data) and freeze a custodian runner. The custodian draws support from `sealed_k` with the pre-registered seeds, runs it once, and releases only the pre-registered tables. The LLM runs in a frozen offline container on the custodian's machine | No (aggregate tables only) | **Deferred; only for drugs whose AP-11 veto does not fire** |
| R-c | The custodian releases support-set summaries to developers to run L_k | Yes (50-isolate summaries) | Rejected: it conflicts with the user's constraint, and R-b achieves the same thing |
| R-d | Developers draw support from sealed data | Yes | Forbidden |

**Chosen route: R-a now; R-b later, only if needed.**
- R-b conflicts with AP-9's "the custodian does not run an LLM" for Study B's L_k arm. That needs a separate, explicit custodian consent item.
- L_k is about 600–800 sessions at one realization per draw [O, Stage 2 call table in `scripts/stage2_bootstrap.py`]. Its custodian-side compute must be measured from dev timings before anyone asks Dr. Singh to run it.

---

## 3. Reviewer roles (all written by me; see §0)

### 3.1 Statistician

**S3-1. The Study B veto quantity is undefined while Study B leads. Severity: Critical.**
- **Fix:** AP-11 (§2), committed and tagged `freeze1-rc2` before any Study B number exists.

**S3-2. AP-4 binds but is unsigned. Severity: High (process).**
- **Fix:** ask Dr. Singh to sign AP-2, AP-3 and AP-4 *as committed*, or to record a dissent. Any change is a new amendment marked "informed by veto: yes". The pre-registered outcome is still the one reported.

**S3-3. How far below δ, and what the 15 values say. Severity: Medium (interpretation).**
- **RIF:** all 6 values lie between 0.000113 and 0.001503, at most 30% of δ [S3; C].
- **INH, sorted** [S3]: 0.000209, 0.000399, 0.000424, 0.000464, **0.002474** (median), 0.003294, 0.003714, 0.003834, 0.006678.
  - The three L1 pseudo-targets (0.0033, 0.0037, 0.0067) and the two L4 pseudo-targets (0.0025, 0.0038) are the upper five.
  - L2 and L3 are all below 0.0005.
- So the INH headroom is concentrated in the lineage-as-pseudo-target identity (L1, L4), not spread evenly [C/I].
- The 6 and 9 values are not independent: each lineage recurs across folds, with overlapping training sets. The median is a decision statistic, so no CI or p-value should be attached to it.
- **Fix:** publish this table with δ marked (Stage 4 T1).

**S3-4. A confusing field in `veto.json`. Severity: Low.**
- `room_pooled_bootstrap.hypothesis_still_tested: true` is the §12.4 "low-room" sub-rule's semantics. It sits beside `veto.hypothesis_tested: false`.
- **Fix:** add a clarifying field ("not applicable: hypothesis vetoed") in a new output file. Do not edit the committed file.

**S3-5. Descriptive θ/TOST/safety need the deferred outer run. Severity: Medium.**
- **Fix:** keep the Freeze-2 pipeline (AP-9: all Study A vectors, including the LLM arm, produced on `source_k` and hashed).
- Label every eventual outer number "descriptive; hypothesis not tested (insufficient headroom)".

**S3-6. Multiplicity bookkeeping. Severity: Low.**
- Family A is empty. Family B Holm runs over whichever H2 hypotheses survive AP-11.
- **Fix:** note this in the analysis log.

### 3.2 TB genomics / biology

**B3-1. The veto is a property of the setup, not evidence that lineage shift is absent. Severity: High (interpretation).**

What the veto answers: *within attenuation-only multipliers on non-protected blocks, with B ≤ 20, a contribution cap κ ≤ 0.5 logit, and a source-intercept refit after each edit (`pilot/headroom.py`), can a label-informed edit gain ≥ 0.005 Brier on the median pseudo-target?* The answer is no.

The data say why [S3]:
- **Protected-S dominates the RIF loss.** On fold_L4 RIF L2, 66.3% of the B0 Brier sum sits in "S with a protected feature" (n = 158, mean Brier 0.569). A further 16.6% sits in "R without a protected feature" (n = 27, mean 0.832).
  - The protected-S cell is outside the action space by design. Hypothesis, not tested: protected-variant carriers with MICs at or below the 0.5 mg/L ECOFF, or phenotype misclassification near the ECOFF.
- **Budget is not binding; κ is.** On fold_L4 RIF L2, common-space greedy H_oracle is:

  | κ | B = 5 | B = 20 |
  |---|---:|---:|
  | 0.1 | 0.000486 | 0.000486 |
  | 0.25 | 0.000966 | 0.000966 |
  | 0.5 | 0.001287 | 0.001289 |

  L3 shows the same pattern (κ = 0.5: 0.000912 at B = 5, 0.000979 at B = 20). Gains saturate within about 5 blocks and rise with the allowed size of the edit [C].
  - That is the signature of a few large-β, lineage-associated blocks plus a calibration-like shift. It is not the signature of many independently mis-weighted variants [I].
- **INH headroom lives mostly in Group 3/unlisted blocks.** The median rises from 0.00053 in the Stage 2 (Group 4/5-only) space to 0.00247 in the common space, which also allows {0.75, 0.5} on Group 3, unlisted and pooled blocks [S3; C].
  - These are uncertain-significance variants, likely including lineage-associated alleles. Partial attenuation is allowed. Neutralisation (scale 0) is not, and the audit confirms all 154 zero-scale oracle steps are silent or Group 4/5 [S3].
- **Not evidence of no shift.** Unexplained resistance and calibration effects exist:
  - INH L1 on fold_L4 has 13 resistant isolates with no protected feature, carrying 38.7% of the B0 Brier sum [S3 excerpt];
  - Stage 2 showed C1 gains [D].
- **Fix.** Mandatory wording: "insufficient headroom *for attenuation-only coefficient editing with Group 1/2 protection and κ ≤ 0.5 logit*". Never "no lineage effect". Say lineage-*associated*, never lineage-*caused*.

**B3-2. INH L1's 0.00668. Severity: Medium.**
- The oracle path, with grade class, consequence, β sign and stratum carrier fractions, is logged in `pilot_fold_L4.json` (`oracle_path`) [O, code via grep]. I could not read that part because of the byte cap.
- **Fix:** tabulate the INH L1 path by grade class and β sign (Stage 4 T1).
  - If the gain comes mainly from attenuating negative-β (susceptibility-direction) Group 3/unlisted blocks, describe it as calibration-like. Do not describe it as knowledge-driven.

**B3-3. Mapping. Severity: Low (closed).**
- Verified in the report [S3]:
  - 43 rows `amino_acid_level_match_codon_verified`;
  - all 7 rpoB Group 1/2 rows match grade and class;
  - 5 collisions split;
  - on the fold_L4 INH source, genotype only, all 90 non-null L203L carriers are c.609G>A (grade 1); c.607C>T has 0 carriers.
- Residual items:
  - 6 of 1,000 FASTA cross-check pairs disagreed, all outside the study genes;
  - Marin BED provenance is unknown (fetches returned 404/403/429).
- **Fix:** keep the regression tests. Report both items as limitations.

**B3-4. A follow-up question with real TB value. Severity: Medium (opportunity).**
- Where does cross-lineage error live (protected-S, unprotected-R, calibration)? See §5.

### 3.3 ML methods

**M3-1. Reliability of the greedy oracle. Severity: Low–Medium (better than feared).** Evidence [S3, `pilot_fold_L4.json`], comparing the beam-50 (B ≤ 5, κ = 0.5, common space) result with greedy at B = 5, κ = 0.5:

| Pseudo-target | Beam | Greedy | Difference |
|---|---:|---:|---|
| RIF L2 | 0.0012991 | 0.0012874 | +0.9% |
| RIF L3 | 0.0009119 | 0.0009119 | equal |
| INH L1 | 0.0066623 | 0.0066623 | equal |

INH L2 (0.000362) and INH L3 (0.000180) beam values were also read. Their greedy B = 5 values were beyond the byte cap.

Two biases pull in opposite directions:
- greedy approximation pulls headroom **down**;
- selecting and scoring on the same pseudo-target labels pulls it **up** (in-sample optimism).

For the veto to be wrong, true in-grid optima would need to be about 4.4× (RIF) or about 2.0× (INH) the greedy medians [C]. With beam ≈ greedy at B ≤ 5, and saturation by B ≈ 5–10, that is implausible [I].
- **Remaining gaps:**
  - the beam was run on fold_L4 only;
  - it was not run at B = 20;
  - it was not reported in `STAGE3_REPORT.md`.
- **Fix:** write a pre-commitment ("beam results cannot alter AP-4"). Then run beam-50 at κ = 0.5 and B ≤ 20 on all 15 pseudo-targets, and report the beam/greedy ratios as a reliability diagnostic.

**M3-2. Diagnostics computed but not reported. Severity: Medium.**
- `pilot_fold_L4.json` contains (a repeat of Stage 2's M-5):
  - Murphy decompositions (B0, E3, E4, E5, C1);
  - nested E3;
  - uniform shrink;
  - editable-stratum cells;
  - Jaccard indices;
  - E3 rank among R1.

  `STAGE3_REPORT.md` reports none of them [O].
- Examples [S3]:
  - RIF primary: E3 beats all 200 R1 seeds (rank 1). Uniform shrink to 0.5 on 33 blocks gives 0.032642 vs B0 0.033309 on RIF L2.
  - Nested E3:
    - select on L3, score on L2: −0.000948;
    - select on L2, score on L3: −0.000026 (negative = better than B0).
  - INH: E3 selects identity, and no R1 seed beats it.
- **Fix:** Stage 4 T1 tabulates these from the existing JSONs. No re-run is needed.

**M3-3. Calibration-like nature of the gains. Severity: Medium (interpretation).**
- **Fix:** put E3, nested E3, uniform shrink, the R1 distribution, C1 and the oracle on one ΔBrier axis per pseudo-target, so readers see that the edit gains are comparable to recalibration and generic shrinkage.

**M3-4. LLM-arm compute under about 7 GiB. Severity: High (feasibility). The choice is Grok's.**

*Arithmetic [O: pinned `config.json`: 32 layers, 8 KV heads, head_dim 3072/24 = 128, bf16]:*
- **Weights.** bf16 weights are 7,672,066,216 B = **7.14 GiB**, more than the **7.03 GiB** available. Unquantised bf16 is infeasible, and fp32 even more so.
- **KV cache.** In fp16 it is 2 × 32 × 8 × 128 × 2 B = **128 KiB per token**:
  - ≈ 0.6 GiB at 5k tokens;
  - ≈ 2.0 GiB at 16,384 tokens (the pre-registered cap);
  - ≈ 3.9 GiB at 31,839 tokens [C].
- **Prompt length.** The 31,839 / 18,261 figures are whole-pack counts. At 7 and 4 chunks of 20 blocks, the mean per-chunk pack is about 4.5k tokens, plus system and task text [C]. Per-chunk maxima were not reported: UNVERIFIED.
- **HF CPU pitfalls [I]:**
  - eager attention materialises heads × L² scores;
  - full-sequence logits at vocab 200,064 are about 0.8 MB per token in fp32.

  The current `local_hf.py` loads with `dtype="auto"` and 4 threads [O]. It needs SDPA/chunked prefill and last-token-only logits, or a different runtime.
- **Balloon.** The VM had 6 GiB held by a memory balloon [S3]. Whether it can be released is UNVERIFIED and should not be relied on.

*Options (Grok picks):*

| Option | Observed facts | Provenance | Constraints |
|---|---|---|---|
| Q1. Self-quantise the hash-verified safetensors with llama.cpp at a pinned commit (e.g. Q8_0 or Q4_K_M) and run offline | Third-party builds of these types are 4.08 GB (Q8_0) and 2.49 GB (Q4_K_M) [O, HF pages] | Strongest: the chain starts at the AP-8 hashes. Record the llama.cpp commit, the command and the GGUF SHA-256 | Fix threads, batch and ubatch; greedy; byte-identical rerun test. Conversion peak memory is UNVERIFIED |
| Q2. Microsoft ONNX int4 CPU (`microsoft/Phi-4-mini-instruct-onnx` @ `fc04c8f93df696602fd9f300a30d1bf2e3081347`, `cpu-int4-rtn-block-32-acc-level-4`) via onnxruntime-genai | `model.onnx.data` 4,856,573,952 B (sha256 `cb0267fa…2131`) [O] | First-party. `tokenizer.json`, `config.json`, `vocab.json`, `added_tokens.json` and `special_tokens_map.json` hashes equal the pinned base files in `llm_smoke.json` [O]. The README does not name the converted base revision | About 4.5 GiB of weights plus KV: fits at about 5k-token chunks, tight near 16k [C]. Vendor CPU throughput 3.5–24 tokens/s [O, README] |
| Q3. Third-party GGUF (e.g. bartowski imatrix) | As above | Weaker: an extra party and imatrix data | Only if Q1 fails |
| Q4. Shorter prompts | — | — | Applies to the *shared* pack for all arms. Fixed before any real-pack call, from memory and token arithmetic only. Prefer a smaller `chunk_blocks`. Never prune in response to outputs |
| Q5. Another machine | — | Platform change | Same pin, full logging; never a hosted LLM API |

Whatever the pick, it is an amendment to AP-8 ("Phi-4-mini-instruct @ cfbefacb, quantised as X by Y"), committed with all hashes before any real-pack prompt. Results speak only to that build.

**M3-5. LLM dev-check scope. Severity: Medium.**
- U3 approved deterministic arms only on the fold_L2/L3 sources [O, `open_decisions.yaml` → `u3.conditions`].
- **Fix:**
  - run the LLM descriptive check on fold_L4 source pseudo-targets only (RIF L2/L3; INH L1/L2/L3);
  - use prompts frozen in `freeze1-rc2`;
  - make one pre-declared run set;
  - do no prompt iteration on outputs.

### 3.4 Reproducibility / security

**R3-1. No custodian; the developer side holds `seal.key`; the folds are not re-sealed. Severity: High (integrity claim).**
- **Fix:**
  - keep `seal.key` in place (a hard rule);
  - keep the sealed-path guards;
  - hash-chain `logs/label_access.jsonl`;
  - commit sealed-ciphertext SHA-256 values in each rc manifest;
  - describe the seal truthfully: an audit trail, with a developer-held symmetric key until the custodian transition.

**R3-2. Freeze ordering. Severity: Medium.**
- AP-11, the quantised model pin, any chunk change and the Study B code all need `freeze1-rc2` before use.
- **Fix:** log the dev LLM and Study B runs before Freeze 1 final as a deviation, in the style of A1 ("user instruction: custodian steps deferred").

**R3-3. Truncated reads. Severity: Low.**
- **Fix:** Stage 4 copies the needed numbers from the full JSONs, with hashes.

**R3-4. Quantised CPU determinism. Severity: Medium.**
- **Fix:** fix threads and batch, record the runtime version and CPU flags, and run a byte-identical rerun before any batch.

**R3-5. LLM logging. Severity: Low.**
- **Fix:**
  - verbatim prompt and response logs with SHA-256 under `logs/llm_calls/`, listed in the manifest;
  - `HF_HUB_OFFLINE=1` and the socket guard asserted.

### 3.5 Devil's advocate

- **DA3-1. "The veto was designed to fire."** It was *predicted*, in AP-5 and S-1, before U3. Predicting a null is honest. The fair critique is the design (protection plus attenuation-only plus κ ≤ 0.5), and B3-1 states it.
- **DA3-2. "Study B is the rescue."** No. It was pre-registered as a separate family, and relabelling is forbidden. The real risk is the undefined veto, which AP-11 closes if it is committed first.
- **DA3-3. "INH L1 0.0067 proves an LLM could help."** No. It is one non-confirmatory pseudo-target, found with labels, and probably calibration-like (B3-2).
- **DA3-4. "Why run a quantised 3.8B model at all?"** AP-4 still needs descriptive θ and S3/S4 outputs. A null speaks to this build only.
- **DA3-5. "Study C is p-hacking."** Only if it tests a post-hoc hypothesis. §5 makes it estimation-only, registered first, with confirmatory numbers from the sealed run and full disclosure of what has already been seen.

---

## 4. Cross-role discussion

- **Statistics vs ML on the beam.** Statistics accepts a full-grid beam run only with a written no-change commitment.
  - *Agreed.* The B ≤ 5 data already suggest the veto is robust.
- **Biology vs statistics on INH L1 and L4.** Biology wants the path table. Statistics insists it stays descriptive.
  - *Agreed.*
- **Security vs "don't wait".** Proceed, but tag rc2 first, log the deviation, stay source-side, and never unseal.
  - *Agreed.*
- **Devil's advocate on Study C.** Optional, estimation-only, separately registered, and must not delay the write-up.
  - *Agreed.*

---

## 5. Follow-up question

**Recommendation: one NEW, separately registered estimation study, "Study C: anatomy of lineage-transfer error". It is not a rescue of Study A.** It needs Dr. Singh's approval.

**Question.** For B0 under leave-one-lineage-out (LOLO), how is the outer Brier loss split? The parts are:
- CITL;
- calibration slope (Murphy reliability);
- the protected × R/S cells;
- the editable stratum.

And what share does label-free source recalibration (C1) remove?

**Why it is justified.** It is the TB-relevant question that B3-1 exposes. It needs no LLM, and it tells future catalogue-based models where cross-lineage accuracy is lost.

**Guardrails:**
- register it before any Study C-specific computation;
- estimands with CIs only, and no editor superiority test;
- confirmatory values come only from the deferred custodian run;
- dev values are exploratory;
- disclose that fold_L4 cell shares were already seen in Stages 2–3.

**Not justified now.** A study of a "different edit space" (up-weighting, larger κ, editing protected features) would act as a rescue after the veto. Protected-feature edits also breach the safety rules. Mention it as future work only.

---

## 6. What can be reported now (descriptive, non-confirmatory)

**Allowed, labelled "DEV-ONLY, descriptive":**
- the 15-row veto table with δ;
- the Stage-2-space comparison;
- Room and its lower bounds;
- the INH L1 headroom with its path composition;
- the κ-vs-B saturation pattern;
- E3 / nested E3 / uniform shrink / R1 rank / C1 / oracle on one axis;
- Murphy and CITL;
- the editable-stratum cells;
- Jaccard indices;
- the mapping audit;
- the beam/greedy ratios.

**Not allowed:**
- any test result, or a "superior" or "equivalent" label for H1;
- outer numbers before the custodian's run;
- "shortcut removal" language;
- causal language;
- clinical claims.

---

## 7. Write-up readiness

| Part | Ready? | Missing |
|---|---|---|
| Methods | Mostly | AP-11, the quantisation amendment, Study B implementation |
| Dev results and veto | Yes | Figures; tabulating the unreported diagnostics (M3-2) |
| Study A outer descriptive θ/TOST/safety | No | Custodian run (deferred) |
| Study B | No | Code; the AP-11 veto; possibly a custodian run |
| LLM descriptive and S3 | No | Feasibility and runs |
| S4 / S5 | No | Harness; the S4 WHO 2nd-ed. pack |
| Limitations | Draftable now | — |

---

## 8. Consolidated gap list

| ID | Gap | Severity | Concrete fix | Stage 4 task |
|---|---|---|---|---|
| S3-1 | Study B veto quantity undefined; Study B not implemented | **Critical** | AP-11 committed and `freeze1-rc2` tagged before any Study B number; implement per §3.3 | T0, T2 |
| B3-1 | Risk of reading the veto as "no lineage shift" | **High** | Mandatory scoped wording; cells, κ saturation and calibration context in every table | T1, T7 |
| M3-4 | LLM infeasible unquantised at 7.03 GiB | **High** | Grok picks a build (Q1–Q5); AP-8 amendment with hashes before any real-pack call | T4 |
| R3-1 | No custodian; developer-held key | **High** | Hash-chained access log; ciphertext hashes in the manifest; truthful wording; deferred transition | T0 |
| S3-2 | AP-4 binding but unsigned | **High (process)** | Guide signs as committed, or records a dissent | Guide note |
| M3-2 | Diagnostics computed but unreported | Medium | Tabulate from existing JSONs | T1 |
| M3-1 | Oracle reliability beyond fold_L4, B ≤ 5 | Low–Medium | Full-grid beam after the no-change commitment | T1 |
| B3-2 | INH L1 headroom composition | Medium | Path table by grade and β sign | T1 |
| M3-3 | Calibration-like gains | Medium | One-axis comparison | T1 |
| M3-5 | LLM scope and prompt freeze | Medium | fold_L4 only; rc2 prompts; one run set | T4 |
| S3-3 | Veto table and concentration | Medium | Publish the 15-row table | T1 |
| S3-5 | Descriptive θ needs the outer run | Medium | Keep the Freeze-2 pipeline; defer | — |
| R3-2 | Freeze ordering | Medium | `freeze1-rc2`; deviation entry | T0 |
| R3-4 | Quantised determinism | Medium | Fixed threads and batch; byte-identical test | T4 |
| B3-4 | Study C opportunity | Medium | Separate pre-registration draft | T5 |
| S3-4 | Confusing `hypothesis_still_tested` field | Low | Clarifying field in a new output | T1 |
| S3-6 | Multiplicity note | Low | Analysis log | T7 |
| B3-3 | FASTA 6/1000; Marin BED provenance | Low | Limitations | T7 |
| R3-3 | Truncated reads in this review | Low | Copy from full JSONs with hashes | T0 |
| R3-5 | LLM logging | Low | Verbatim logs plus manifest | T4 |

**Top five:** S3-1 (Critical); B3-1, M3-4, R3-1 and S3-2 (High).

---

## 9. Sources actually fetched or read this session

**Local:**
- `STAGE3_BRIEF.md`;
- `AMENDMENTS.md` (local copy, A1–A3);
- `config_snapshot/*.yaml`;
- `Decisions_and_Stage2_Gap_Panel.md`;
- `LineageGuard_Protocol_v2.md` §3, §5, §10–§14;
- `STAGE2_REPORT.md` (parts);
- `gemini_check/studyB_calcs.txt`.

**Origin repo `nipun-gupta/tmp-7983f18cbb93bd4d`, via `cursor-origin`:** the files listed in §0.2, `get_git_tree`, `list_commits` and two `grep_contents` searches. Copies are in `stage3_repo_copies/`.

**Web (copies in `stage4_panel_sources/`):**
- https://huggingface.co/microsoft/Phi-4-mini-instruct/raw/cfbefacb99257ffa30c83adab238a50856ac3083/config.json
- https://huggingface.co/api/models/microsoft/Phi-4-mini-instruct-onnx
- https://huggingface.co/api/models/microsoft/Phi-4-mini-instruct-onnx/tree/main/cpu_and_mobile/cpu-int4-rtn-block-32-acc-level-4
- https://huggingface.co/microsoft/Phi-4-mini-instruct-onnx/raw/main/README.md
- https://huggingface.co/bartowski/microsoft_Phi-4-mini-instruct-GGUF/raw/main/README.md
- The second-state GGUF size table: seen only in a WebSearch result, page not saved.

**Not verified:**
- per-chunk token maxima;
- the oracle path content;
- greedy B = 5 values for INH L2/L3 (byte cap);
- the ONNX build's base revision;
- llama.cpp conversion memory;
- CPU throughput on the agent VM;
- whether the memory balloon can be released.

## 10. Hashes (SHA-256)

**`stage4_panel_sources/`:**
- `phi4mini_config_at_cfbefacb.json` `ac65d86061d3d0d704ee2511fd0eb8713ef19eb6eedba17c3080a4165d5b933b`
- `phi4mini_onnx_api.json` `6ad1a15e99f46a0588e9ee1aefe82aa93db986d741bd160f76abb93f426290d0`
- `phi4mini_onnx_tree_cpu.json` `df1c66e65d421ad09071bb3fd315d4a2185fbae72d9118cf596cacc27f05aab2`
- `phi4mini_onnx_README.md` `a7b2d46a8e5bd4c98a06a20dd4ffe9a031294ff9ff366a801189d942651342fe`
- `bartowski_gguf_README.md` `f4e57ba1e6c4b72c024977ee62548d38be88b7a6cdffcea1502cae24380b98e2`

**`stage3_repo_copies/`:** see `SHA256SUMS.txt`. Among them:
- `veto.json` `728e5e47…67c3c`
- `AMENDMENTS.md` `e3e0150d…6b9`
- `STAGE3_REPORT.md` `1e01d652…a2a`

*No sealed data was read, no LLM was called, nobody was contacted, and nothing was purchased.*
