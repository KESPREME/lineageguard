## Stage 3 brief for the coding agent (LineageGuard-AMR; repo nipun-gupta/tmp-7983f18cbb93bd4d)

Background: `Decisions_and_Stage2_Gap_Panel.md` (11 Nov 2026). Gap IDs (S-, B-, M-, R-) and amendment IDs (AP-) refer to that file.

### Hard boundaries

These carry over from Stage 2 and are updated where marked. Any violation stops the run.

1. **No sealed reads.** Do not call `unseal`, `read_sealed`, `open_with_private` on real data, or the outer runner. Do not decrypt anything under the sealed stores.
2. **Which labels you may use.**
   - Allowed: the source side of fold_L4 (L1–L3).
   - **New:** the source sides of fold_L2 (L1, L3, L4) and fold_L3 (L1, L2, L4), but only for task T8, only after T7 has passed, and only if `config/open_decisions.yaml` has `u3.approved: true`.
   - Never label-use the fold_L1 source.
   - Never join labels to anything for a lineage outside the source side being piloted.
3. **Label-free work on all isolates is allowed.** This covers genotype, positions, blocks, WHO mapping and pack building. Do not run `data_build/custodian/resistant_block_feasibility.py` (U4).
4. **No hosted LLM.** No API client, API key or network LLM call.
   - **New:** you may download `microsoft/Phi-4-mini-instruct` at revision `cfbefacb99257ffa30c83adab238a50856ac3083` from huggingface.co, once. Verify the SHA-256 values in T9 before loading.
   - After that, run inference with `HF_HUB_OFFLINE=1` and with network blocked.
   - In Stage 3 the real model may be called only on synthetic or planted packs. It must never be called on a CRyPTIC-derived pack or on held-out data.
5. **Do not change the primary endpoint, δ, the margins, or H1/H2.**
   - Every config or protocol-facing change goes into `AMENDMENTS.md` with:
     - IST and UTC timestamps;
     - what changed;
     - the reason;
     - "informed by dev pilot (fold_L4 source / U3): yes/no";
     - effect on sealed data: none.
   - Changes that touch the comparator definition (AP-3) or the veto consequence (AP-4) are logged as **PROPOSED, adopted provisionally for Freeze-1-rc, pending guide sign-off**.
6. **Do not re-seal the real folds. Do not delete or move `data/custodian/seal.key`.** No custodian public key exists yet.
7. **Do not invent.** Hash every download. Report UNKNOWN where a value was not observed. Trace every number to an output JSON.
8. **Contact and money.** Do not contact anyone. Do not spend money.
9. **Prohibited moves.** Do not:
   - tune on any test data;
   - suppress all lineage-associated features;
   - treat Group 3 or unlisted variants as neutral;
   - use causal wording;
   - make a clinical claim.

### Tasks, in order

- **T0. Decisions and amendments.**
  - Update `config/open_decisions.yaml`:
    - `custodian.identity: null`, `custodian.proposed: "Dr. A Robert Singh"`, `custodian.status: PROPOSED_PENDING_CONSENT_AND_PUBLIC_KEY`, `custodian.recipient: null`;
    - the `llm.*` fields per AP-8: provider `local-open-weights`; `snapshot_id: microsoft/Phi-4-mini-instruct@cfbefacb99257ffa30c83adab238a50856ac3083`; `stated_training_cutoff: "June 2024 (publicly available data); trained Nov–Dec 2024 — HF model card"`; `open_weights_replicate: optional`; `open_weights_model: meta-llama/Llama-3.2-3B-Instruct@0cb88a4f764b7a12671c53f0838cd831a0843b95`;
    - `budget: {total_usd: 0, total_inr: 0, cpu_hours_cap: 72 (PROPOSED), max_new_tokens_per_chunk: 1536, max_prompt_tokens: 16384, chunk_blocks: 20}`;
    - `u3: {approved: true, basis: "user delegated the choice to the panel on 11 Nov 2026 (message pt26u); panel selected approve-with-conditions", conditions: [after freeze1-rc1, deterministic arms + oracle only, fold-local selection, fold_L1 source not label-used, no sealed reads]}`;
    - `action_space` per AP-3;
    - `u8` per AP-4.
  - Append AP-1 … AP-10 to `AMENDMENTS.md` as A4–A13, keeping the panel's status labels: AP-6 and AP-7 are recorded as *considered and rejected*.

- **T1. WHO mapping fixes (B-1, B-2).**
  - **Amino-acid-level rows.** For protein-coding rows in protein-level genes, rename the match class to `amino_acid_level_match_codon_verified`.
    - Check that the reference codon translates to WHO's reference amino acid.
    - Check that at least one WHO-listed position lies in the codon.
    - Output all 43 rows with their codon, positions and token.
  - **Regression tests** for the 7 Group 1/2 rpoB rows. Expected values come from `stage3_panel_sources/verify_rpoB_name_only.out`: D435Y grade 1; K446Q, G442E, T444P, N437Y, Q436N, S431G grade 2.
  - **Position match** is required only for:
    - nucleotide-level genes (fabG1 coding region, furA, aftA);
    - promoter and intergenic rows;
    - indels;
    - rRNA.
  - **Split `fabG1 L203L`** into `fabG1_c.609G>A` (= `inhA_c.-154G>A`, grade 1, protected) and `fabG1_c.607C>T` (= `inhA_c.-156C>T`, grade 3), using genome positions from T2.
    - Collision policy: position-specific where resolvable; otherwise the most severe grade, with a per-isolate log.
    - Apply the same policy to `katG P241P`, `katG P29P`, `rpoB T229T` and `rpoC G1071G`.
  - **Report** the genotype-only carrier counts of each L203L allele on the fold_L4 source ids.

- **T2. Genome positions for VARIANTS (B-3, R-5).**
  - Derive the genome position from `GENE` + `GENE_POSITION`/`CODON_IDX`/`NUCLEOTIDE_INDEX`, using `AL123456.3.ft` and taking strand into account. Assert that the reference base equals NC_000962.3.
  - Cross-validate ≥1,000 random (sample, SNV) pairs against the `FASTA_FILES.encoded` substitution lists. The required agreement is 100%; report any mismatch.
  - Never write decoded FASTA to disk.
  - **The 36 runs missing from the archive:**
    - exclude them from eligibility counts;
    - give each its own block in the bootstrap;
    - run a sensitivity analysis with them dropped.
  - **Marin BED provenance:** fetch the original from farhat-lab or the journal supplement if reachable, and compare its hash with `masks/marin-rlc.bed`.

- **T3. Action-space parity (M-1, AP-3).**
  - One `ActionSpace` object is shared by the validator, E1–E5, R1, R2, the oracle and the LLM backend:
    - Group 4/5 and silent: {1, 0.75, 0.5, 0};
    - Group 3, unlisted and pooled non-silent: {1, 0.75, 0.5};
    - protected: {1}.
  - E3 gets the pre-specified Group 3/unlisted branch. It uses the same annotation points with `threshold + 1`, and multipliers {0.75, 0.5}. This is added to the existing grid with identity first. Do not otherwise extend the grid.
  - Test that every editor's accepted (block, multiplier) set is identical.
  - Keep a switch that reproduces the Stage 2 behaviour (E3 restricted to Group 4/5) for the oracle "both spaces" report only.

- **T4. fold_L4 re-run after T1–T3 (S-4, S-6, M-2, B-4).**
  - **RIF:** the pseudo-targets are L2 and L3 (L1 fails ≥100 at 12 SNPs). Also run L1-inclusive and 5-SNP-blocks variants, labelled `sensitivity`.
  - **INH:** the pseudo-targets are L1, L2 and L3.
  - **Report:**
    - selected points and the E4/E5 choices;
    - E3's rank among the 200 R1 seeds;
    - a descriptive uniform-shrink diagnostic (all eligible blocks at 0.75 and at 0.5);
    - the nested E3 estimate (select on two pseudo-targets, score on the third);
    - Murphy decomposition and calibration-in-the-large for B0, E3, E4, E5 and C1;
    - the editable-stratum Brier decomposition (protected × R/S cells);
    - Jaccard indices.
  - Do not alter the grid, δ or any rule in response to these numbers.

- **T5. Oracle upgrades (M-3, B-5).**
  - Log the greedy path: step, block, scale, ΔBrier, grade class, consequence, sign of β, carriers and stratum carrier fractions.
  - Report H_oracle in both action spaces.
  - Add an exhaustive (or beam width 50) oracle for B ≤ 5 on the fold_L4 source, as a labelled sensitivity.
  - Unit test: greedy ≤ exhaustive on synthetic data.
  - The pre-registered veto still uses the greedy oracle at the maximum over the grid (AP-2).

- **T6. Pre-freeze sanity test suite.** It must pass before T7.
  - **Editing mechanics:**
    - protected-set invariance (property test with random proposals);
    - identity edit ⇒ predictions identical to B0 after P;
    - O1 logit-offset equivalence;
    - intercept refit: mean p = prevalence within 1e-8;
    - deterministic tie-breaks and budget clipping.
  - **Selection:** grid argmin reproducible from the JSON.
  - **Blocks and features:**
    - blocks never cross inner partitions;
    - inner vocabulary fitted on inner-training lineages only (M-4; fix it if not).
  - **Pack and prompt hygiene:**
    - pack-column whitelist and the banned-column test;
    - no lineage names or aliases in any pack or prompt (`L1`–`L7`, `lineage`, `Beijing`, `Euro-American`, `East-Asian`, `Indo-Oceanic`, `East-African-Indian`, `Haarlem`, `LAM`, sub-lineage codes such as `2.2.1`) except in the X6 arm;
    - pack hash unchanged when only target-side files are perturbed.
  - **Boundaries:**
    - sealed-path guard on every development entry point;
    - outer runner refusal;
    - network guard (socket blocked) for the LLM harness;
    - no environment-variable API keys read.
  - **Determinism and statistics:**
    - two full pilot runs produce byte-identical JSON;
    - Holm, TOST and the five-way outcome label on synthetic known values;
    - bootstrap pairing;
    - the planted-confounder test (existing).
  - **Label access log:** every label-reading entry point appends (fold, path, UTC/IST, git commit) to `logs/label_access.jsonl`.

- **T7. Freeze-1 release candidate (R-3).**
  - Create the annotated git tag `freeze1-rc1`, plus `manifests/freeze1_rc1_manifest.json`. The manifest holds the SHA-256 of:
    - the protocol, `AMENDMENTS.md` and all `config/*`;
    - the prompt templates and pack-builder code;
    - the pilot, editor, oracle and metric code;
    - the WHO files and the data manifest;
    - the block TSVs and mask BEDs;
    - `requirements.lock`;
    - the model pin record (T9).
  - The manifest lists the commit hash.
  - Mark it `status: RELEASE_CANDIDATE — not Freeze 1`. Freeze 1 final needs:
    - the custodian recipient and re-seal;
    - the guide's sign-off on margins, AP-2, AP-3 and AP-4;
    - the registry choice (U11).
  - **Do not re-seal. Do not delete `seal.key`.**

- **T8. U3 pilots, fold_L2 and fold_L3 source sides only.**
  - **Gate:** T7 tag exists and `u3.approved: true`.
  - **Pseudo-targets:** per fold and drug, every source lineage with ≥100 resistant 12-SNP blocks.
  - **Arms:** B0, B1, B2, E1–E5, C1, R1 (200 seeds), R2 scaffold and the oracle (greedy; both spaces). No LLM.
  - Selection is fold-local, by the pre-registered argmin.
  - **Outputs:**
    - the Section 12 statistics;
    - paired block bootstrap (2,000 replicates; singleton, sub-lineage and 12-SNP schemes);
    - the dominant-site drop.
  - **Veto.** Then compute the pre-registered veto mechanically (AP-2): per drug, the median over eligible pseudo-targets in folds L2, L3 and L4 of H_oracle at the maximum over the grid, compared with δ. Also report Room's pooled bootstrap lower bound.
  - Write `outputs/stage3/veto.json`, and apply AP-4 as written.
  - Change nothing upstream in response. Any proposed change is a new amendment marked "informed by U3: yes".

- **T9. LLM-editor harness (no real-pack calls).**
  - `editors/llm_backend/`:
    - keep `StubBackend`;
    - add `MockBackend` (deterministic canned outputs, including invalid JSON, protected-edit attempts, out-of-grid values and budget overflow, to exercise the validator and the single schema-repair retry);
    - add `LocalHFBackend`.
  - `LocalHFBackend` requirements:
    - load only from a local directory whose files match:
      - `model-00001-of-00002.safetensors` `bc703090b63eda16f639fa4de7ac54635c23105ab1da2f6ec4d3403151d38ee6`;
      - `model-00002-of-00002.safetensors` `7ff79b9d2d31076bac2663393451f6530f4fc8ca49b09002116c92c373dba983`;
      - `tokenizer.json` `382cc235b56c725945e149cc25f191da667c836655efd0857b004320e90e91ea`;
    - hash the remaining config and tokenizer files at download and record them;
    - `trust_remote_code=False`, `do_sample=False`, `torch.manual_seed(20261111)`, `torch.use_deterministic_algorithms(True)`, a fixed thread count;
    - pinned `torch` and `transformers` versions in `requirements.lock`;
    - refuse to run if any pack row carries a sealed or target marker;
    - log the full prompt, the raw response, all hashes, token counts (from the pinned tokenizer), wall time, CPU model and threads.
  - Aggregation: 5-realization median with ties toward the larger multiplier (§8.4). Report Fleiss κ, which is expected to be 1 under greedy decoding.
  - **Smoke test**, only if ≥12 GB of RAM is free: run `LocalHFBackend` on one synthetic or planted pack. Report validity, repairs, edits and seconds per chunk. Otherwise skip, and report the skip.
  - The replicate backend (Llama-3.2-3B) is wired as config only. Do not download it; it needs the user's own licence acceptance.

- **T10. Prompt templates and the whitelisted pack.**
  - **Pack row schema (whitelist, nothing else):**
    - `block_id`;
    - member features (`gene`, CRyPTIC token, WHO `variant`, `genomic position`);
    - `grade_after_rules` per drug;
    - WHO `effect` and `tier`;
    - consequence class;
    - BLOSUM62;
    - RRDR codon distance and 5UHC pocket distance;
    - gene functional class;
    - `beta_sum` (scaled);
    - source carriers and source R/S among carriers;
    - stratum carrier fractions (anonymised S-codes);
    - bootstrap stability;
    - `protected`;
    - `allowed_multipliers` (from T3).
  - Version the templates in `config/prompts/`:
    - system;
    - task;
    - the X1 annotation-only variant (no β or source statistics);
    - synthetic-only exemplars.
  - Render packs and prompts for:
    - fold_L4 (both drugs);
    - fold_L2 and fold_L3, after T8 is allowed.
  - Report characters, blocks, chunks at 20, and **real token counts** from the pinned tokenizer.
  - Do not send these prompts to any model in Stage 3.

- **T11. Sealing transition preparation (R-1, AP-10).**
  - Replace the `LGAGE1` format with standard `age`, using the `age` binary (preferred) or `pyrage`. Record the version, and check the licence.
  - Test with throwaway `age-keygen` keys, including a round trip through the official `age -d`.
  - Put the commitment salt inside the encrypted payload.
  - Write `scripts/custodian_transition.md` and the scripts for the R-1 steps:
    1. commit the recipient, with an out-of-band check;
    2. the canary round trip;
    3. re-seal;
    4. publish hashes;
    5. shred `seal.key` and log it;
    6. tag Freeze 1 final.
  - The scripts must refuse to run without `config/custodian_recipient.txt` holding an `age1…` key and `--i-have-custodian-confirmation`. **Do not run them.**

- **T12. Report.** Write `STAGE3_REPORT.md` in the Stage 2 style:
  - DEV-ONLY labels throughout;
  - every number traced to a JSON;
  - the amendment log;
  - the veto result stated mechanically;
  - the report wording rules from M-6 and S-2 (equivalence is not evidence of benefit; oracle headroom is an opportunity, not evidence);
  - a list of what was not done, and why.

Stop after T12. Do not run real-pack LLM calls, do not re-seal, and do not compute any outer result.
