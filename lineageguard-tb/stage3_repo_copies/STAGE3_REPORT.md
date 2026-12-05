# Stage 3 report

LineageGuard-AMR. Draft protocol v2. Development work only.

This report records what Stage 3 measured. It is not an evaluation of a sealed lineage. No sealed file was decrypted. `unseal` and `read_sealed` were not called. `scripts/run_stage1.py` was not run. `data/custodian/seal.key` is still present and was not deleted. The real folds were not re-sealed. No hosted or external model API was called. The pinned Phi-4-mini weights were downloaded and hash-checked. They were not loaded, and they saw no pack.

Nothing here is a clinical claim or a causal claim. The primary endpoint, the value of δ, the margins, and H1/H2 were not changed. Oracle headroom is an opportunity under a pre-registered rule. It is not evidence that an editor helps. An equivalence result, had one been produced, would not be evidence of benefit either. No equivalence claim is made below.

The headroom numbers are DEV-ONLY. They use source labels from fold_L2, fold_L3, and fold_L4. The fold_L1 source was not label-used: `load_source(..., "L1")` raises `PermissionError`. Fold_L2 and fold_L3 were read only after the annotated tag `freeze1-rc1` (`a478c807c27352006d1e1890319d881646b9cbdc`) existed, and only because `config/open_decisions.yaml` has `u3.approved: true`.

Numbers come from these files, and from nowhere else:

- `outputs/stage3/mapping_fixes.json`
- `outputs/stage3/variant_positions.json`
- `outputs/stage3/pilot_fold_L4.json` (stamp 2026-11-10T20:15:10Z / 2026-11-11T01:45:10+05:30)
- `outputs/stage3/pilot_determinism.json`
- `outputs/stage3/pilot_fold_L2.json` (stamp 2026-11-10T20:27:12Z / 2026-11-11T01:57:12+05:30)
- `outputs/stage3/pilot_fold_L3.json` (stamp 2026-11-10T20:28:58Z / 2026-11-11T01:58:58+05:30)
- `outputs/stage3/veto.json` (stamp 2026-11-10T20:32:10Z / 2026-11-11T02:02:10+05:30)
- `outputs/stage3/action_space_zero_audit.json`
- `outputs/stage3/prompt_sizes.json` (stamp 2026-11-10T20:35:11Z / 2026-11-11T02:05:11+05:30)
- `outputs/stage3/llm_smoke.json`
- `AMENDMENTS.md`

## Tests

`PYTHONPATH=. python3 -m pytest -q` after the prompt and age tests: 66 passed, 0 failed.

That run includes the Stage 1 and Stage 2 tests and `tests/test_stage3_t1.py`, `test_stage3_t2.py`, `test_stage3_t3.py`, `test_stage3_t5.py`, `test_stage3_t6.py`, `test_stage3_headroom.py`, and `test_stage3_age.py`.

## Amendment log added in Stage 3

| Id | What | Status | Informed by a pilot | Effect on sealed data |
|---|---|---|---|---|
| A4 / AP-1 | Protein-level WHO rows match at amino-acid level when the reference codon translates and at least one listed genomic position lies in that codon. | clarification | no | none |
| A5 / AP-2 | Eligible means ≥100 resistant 12-SNP blocks. The veto is the median of H_oracle at the maximum over the (B, κ) grid, over eligible pseudo-targets in folds L2, L3, and L4. | PROPOSED, provisional for Freeze-1-rc | yes, fold_L4 only | none |
| A6 / AP-3 | One action space. Group 3, unlisted, and pooled non-silent blocks cannot be set to 0. | PROPOSED, provisional | yes, fold_L4 only | none |
| A7 / AP-4 | If Family A is vetoed: label "insufficient headroom", hypothesis not tested; θ, TOST, and the safety co-primaries stay descriptive; Study B leads under its own veto; S3–S5 stay as planned. | PROPOSED, provisional, written before any U3 output | yes, fold_L4 only | none |
| A8 / AP-5 | Expectation only. No rule change. | expectation | yes, fold_L4 only | none |
| A9 / AP-6 | Swapping the primary endpoint to INH. | considered and rejected | yes | none |
| A10 / AP-7 | Changing δ or its floor. | considered and rejected | yes | none |
| A11 / AP-8 | Editor is local Phi-4-mini at the pinned revision. Llama-3.2-3B-Instruct is an optional gated replicate and was not downloaded. | PROPOSED | no | none |
| A12 / AP-9 | The custodian would score frozen vectors. Not executed. | clarification | no | none |
| A13 / AP-10 | Standard age, salt inside the payload. Not applied to the real folds. | tooling | no | none |
| A14 | The prompt states the per-block multiplier set from AP-3. | clarification of AP-3 | no | none |

`freeze1-rc1` is a release candidate, not Freeze 1. The manifest is `manifests/freeze1_rc1_manifest.json`.

## Mapping fixes

From `outputs/stage3/mapping_fixes.json`.

- 43 protein rows that previously matched on the amino-acid name alone are now class `amino_acid_level_match_codon_verified`. The count is `name_only_codon_verified_count`.
- All 7 Group 1/2 rpoB rows in `rpob_group12` have `grade_matches: true` and `class_matches: true`, with the codon check against the annex and the local genome. Group 1/2 unmapped-and-observed stays empty: every grade block in `summary.by_drug` has `rows_unmapped_and_observed: 0`.
- Five grade collisions are split in `grade_conflicts_before_split`. The collapsed grade, used only when the allele is unresolved, is the more severe one: INH fabG1 L203L grades 1 and 3 (kept 1); INH katG P241P grades 4 and 5 (kept 4); INH katG P29P grades 4 and 5 (kept 4); RIF rpoB T229T grades 4 and 5 (kept 4); RIF rpoC G1071G grades 4 and 5 (kept 4).
- On the fold_L4 INH source, genotype only, the 90 non-null L203L carriers are all `c.609G>A` (grade 1). `c.607C>T` (grade 3) has 0 carriers. Unresolved calls logged: 0. `BINARY_PHENOTYPE` was not read for that count. This is not a cohort-wide count.
- Tokens graded before the split: 3803.
- Each drug's feature matrix logged 1 collision row that the allele did not resolve (`collision_log_rows` in the three pilot files).

## Genome positions

From `outputs/stage3/variant_positions.json`.

- Study genes rpoB, fabG1, and katG: 131,610 SNV rows checked, 0 mismatches between the derived coordinate, `NUCLEOTIDE_INDEX`, and the position in the variant string. 5,912 rows were skipped because they are not SNVs.
- FASTA cross-check, seed 20261111: 1,000 pairs compared, 994 agreed. Six did not. Two PE24 calls (`2706663g>t`) have the alternate base at the variant coordinate, but the derived coordinate is 2706918, so the formula disagrees with the variant string for that gene. Four calls (ponA1 twice, vapB17, eccD1) match the derived coordinate and the reference base of the variant, and the archive has the reference base rather than the alternate. Those six are not study-drug genes. The formula is not claimed to be universal.
- 36 cohort accessions are absent from the Marin block table. They are excluded from the resistant-block eligibility counts. In the bootstrap each is its own block, and a second scheme drops them.
- The local Marin BED SHA-256 is `bf6005f9c7798c489414e676fa1f0bec869cd711bf473a2034c09324e25cb4b6`. The three attempts to fetch a journal or farhat-lab copy returned HTTP 404, HTTP 403, and HTTP 429. No comparison was possible. Whether the local file matches the journal file is unknown.

## Action-space parity

`tests/test_stage3_t3.py` passed. On the synthetic rows in that file:

- A Group 4 synonymous block may use 1, 0.75, 0.5, or 0.
- A Group 3 missense block may use 1, 0.75, or 0.5, and may not use 0. The validator rejects 0 with `scale_not_in_action_space` after the protected-block check.
- A protected block may use 1 only.
- The Stage 2 switch (`legacy_group45_only`) gives a Group 3 block no attenuation.
- The E3 grid has 73 points: identity, then 36 Group 4/5 points, then 36 Group 3 points at threshold + 1 with multipliers 0.75 and 0.5. `e3_grid_stage2()` is the first 37 points.

`outputs/stage3/action_space_zero_audit.json`, read off `pilot_fold_L4.json`: 154 oracle steps use scale 0, and all 154 are silent or Group 4/5. Zero steps fall outside that class. The greedy-versus-beam unit test passed on synthetic data (`tests/test_stage3_t5.py`). The veto uses the greedy oracle, not the beam.

Two runs of `scripts/stage3_pilot.py` match once the timestamps are removed (`outputs/stage3/pilot_determinism.json`, `core_equal_ignoring_stamps: true`).

## Headroom and the mechanical veto

H_oracle is the greedy gain in Brier against the unedited model, at the maximum over B ∈ {5, 10, 20} and κ ∈ {0.1, 0.25, 0.5}. The mechanical call uses the common action space. AP-2 does not name a space. AP-3 made the common space the one every editor is held to. The Stage 2 Group 4/5 space is reported beside it. δ is max(0.005, 0.05 × the median unedited Brier of the eligible pseudo-targets). The floor binds for both drugs (`floor_binds: true` in `veto.json`). δ is 0.005. It was not changed.

A pseudo-target is eligible when it has at least 100 resistant 12-SNP blocks on that fold's source, excluding the 36 accessions with no block. RIF L1 has 87 such blocks on every fold that contains it, so it is not in the median. INH L1 has 131 and is included. The 5-SNP counts are in the pilot JSON under `resistant_block_counts` for folds L2 and L3, and in `block_counts_fold_L4_*.json`. RIF L1 has 100 resistant 5-SNP blocks. That set was not scored. On fold_L4 the 5-SNP lineage set is the same as the L1-inclusive sensitivity, and that grid was not scored a second time.

Common-space H_oracle, from `veto.json`:

| Drug | Fold | Lineage | Unedited Brier | H_oracle |
|---|---|---|---|---|
| RIF | L2 | L3 | 0.03674444064549634 | 0.00021117711780446052 |
| RIF | L2 | L4 | 0.03949621339653631 | 0.0015025547259418723 |
| RIF | L3 | L2 | 0.03017608788120599 | 0.00011331657728630429 |
| RIF | L3 | L4 | 0.03628328630502187 | 0.0013818930486267575 |
| RIF | L4 | L2 | 0.03330923938352329 | 0.0012889623804714298 |
| RIF | L4 | L3 | 0.040077543318471145 | 0.0009793901717126338 |
| INH | L2 | L1 | 0.050256515005668856 | 0.0032935845702830313 |
| INH | L2 | L3 | 0.03745252668181209 | 0.000424218898658367 |
| INH | L2 | L4 | 0.03623013974877331 | 0.002473586841962201 |
| INH | L3 | L1 | 0.04572054515733301 | 0.0037144047898539576 |
| INH | L3 | L2 | 0.028296239983746672 | 0.0004643523469639553 |
| INH | L3 | L4 | 0.03572344453845015 | 0.00383421031837574 |
| INH | L4 | L1 | 0.05351125878262608 | 0.006678214004192398 |
| INH | L4 | L2 | 0.02977307501020309 | 0.0003994415862622405 |
| INH | L4 | L3 | 0.034400997902864876 | 0.00020865066503282514 |

RIF: 6 eligible pseudo-targets, median H_oracle 0.0011341762760920318, which is below 0.005. Outcome `insufficient_headroom`. Hypothesis tested: false.

INH: 9 eligible pseudo-targets, median H_oracle 0.002473586841962201, which is below 0.005. One of the nine, fold_L4 lineage L1, is 0.006678214004192398 and is above 0.005. The veto uses the median, not the maximum. Outcome `insufficient_headroom`. Hypothesis tested: false.

The Stage 2 Group 4/5 space gives the same call. Its medians are 0.0010524716232734772 (RIF, n = 6) and 0.000529672471103651 (INH, n = 9).

AP-4 is applied to both drugs, as written in A7 and copied into `veto.json`: label `insufficient_headroom`; the hypothesis is not tested; θ, TOST, and the safety co-primaries would still be reported descriptively; Study B leads under its own veto; secondaries S3, S4, and S5 stay as planned. No threshold, grid, or upstream file was edited after these numbers were computed.

Room is H_oracle minus H_E3. Section 12.4 names a pooled bootstrap lower bound and does not give the resampling formula. The bound in `veto.json` is the 5th percentile of the sample-size-weighted mean of paired 12-SNP block-bootstrap draws of that difference (2,000 draws). RIF point 0.0002670829179033981, lower 0.00017586380572784459. INH point 0.0018122495939729606, lower 0.0012086601184943871. Both lower bounds are above 0, so the separate label "low expected LLM room" is not applied. That label would not have cleared the veto anyway. The veto already says the hypothesis is not tested.

Selected E3 points, for the record, not as a new decision: fold_L4 RIF `B20_k0.25_t2_m0.0` (mean Brier 0.035926262452641355 against identity 0.036693391350997216) and INH identity (0.03922844389856469). Fold_L2 RIF `B20_k0.25_t2_m0.0`, INH `B5_k0.25_t2_m0.0`. Fold_L3 RIF `B5_k0.5_t2_m0.5`, INH `B5_k0.1_t2_m0.0`. Feature counts: fold_L4 RIF 132 (26 protected), INH 74 (15 protected); fold_L2 RIF 151 (30), INH 95 (17); fold_L3 RIF 199 (32), INH 105 (18).

## LLM harness

`outputs/stage3/llm_smoke.json`.

The three pinned files match:

- `tokenizer.json` `382cc235b56c725945e149cc25f191da667c836655efd0857b004320e90e91ea` (15,524,095 bytes)
- `model-00001-of-00002.safetensors` `bc703090b63eda16f639fa4de7ac54635c23105ab1da2f6ec4d3403151d38ee6` (4,903,637,712 bytes)
- `model-00002-of-00002.safetensors` `7ff79b9d2d31076bac2663393451f6530f4fc8ca49b09002116c92c373dba983` (2,768,428,504 bytes)

The other downloaded config and tokenizer files are hashed in that JSON. `MemAvailable` was 7,553,507,328 bytes. The memory balloon still held 6,442,450,944 bytes. That is below the 12 GiB bar, so the weights were not loaded. Status: `skipped`. There is no generation call, so there is no measured CPU seconds per call and no repair count. `trust_remote_code` stayed false. Llama-3.2-3B-Instruct was not downloaded. No CRyPTIC pack was sent to a model.

Token counts are from the pinned `tokenizer.json` via `tokenizers` 0.23.3 (`outputs/stage3/prompt_sizes.json`, `model_called: false`). They count the rendered system-plus-task string. They do not add a chat-template wrapper, because the string was not sent to a model. `who_tier`, `genomic_position`, and `bootstrap_stability` are null: the grade table does not carry tier or position, and no per-block stability statistic was computed.

| Fold | Drug | Blocks | Characters | Tokens | Chunks of 20 | X1 tokens |
|---|---|---|---|---|---|---|
| L4 | RIF | 127 | 88612 | 31839 | 7 | 26208 |
| L4 | INH | 74 | 52207 | 18261 | 4 | 14870 |
| L2 | RIF | 146 | 101442 | 36554 | 8 | 30141 |
| L2 | INH | 94 | 65855 | 23177 | 5 | 18966 |
| L3 | RIF | 196 | 135098 | 48823 | 10 | 40207 |
| L3 | INH | 104 | 72775 | 25685 | 6 | 20967 |

The rendered prompts contain no lineage code, the word "lineage", or a named lineage alias as a whole word. An amino-acid token such as L203L is a mutation name and is not a lineage label.

## What remains blocked on the custodian

- Dr. A Robert Singh is recorded as the proposed custodian, status `PROPOSED_PENDING_CONSENT_AND_PUBLIC_KEY`. There is no consent on file and no `age1` public key. `config/custodian_recipient.txt` does not exist.
- The transition scripts (`scripts/custodian_reseal.py`, `scripts/custodian_canary.py`, `scripts/custodian_shred_seal_key.py`) exit 2 without `--i-have-custodian-confirmation` and a recipient file. They were not run. A throwaway `age` 1.1.1 round trip, including `age -d`, passed in `tests/test_stage3_age.py`. Upstream age is BSD-3-clause; the Debian packaging notes are GPL-3.0+. The salt in that test sat inside the encrypted payload. The real folds still use the symmetric seal, not age.
- `seal.key` was not deleted. The folds were not re-sealed. Freeze 1 final is not tagged.
- Also still open, and not custodian-only: guide sign-off on the margins (m_se 0.02, m_sp 0.01) and on AP-2, AP-3, and AP-4; the registry choice; the primary SNP mask (`mask_list_path` is null). The U4 feasibility script was not run.

## What was not done, and why

- No sealed read, no outer evaluation, no re-seal, no deletion of `seal.key`.
- No change to the endpoint, δ, the margins, or H1/H2 after the veto. No amendment is marked "informed by U3" as a rule change. A7 was written before any U3 number existed.
- The Phi weights were not loaded, because free RAM was under 12 GiB. No CPU-seconds-per-call figure exists.
- The gated Llama replicate was not downloaded.
- Prompts were not sent to a model.
- The 5-SNP lineage set on folds L2 and L3 was counted and not scored.
- The Marin journal BED was not retrieved, so its hash is unknown.
- Six of 1,000 FASTA pairs disagreed, as listed above. They were not patched.
