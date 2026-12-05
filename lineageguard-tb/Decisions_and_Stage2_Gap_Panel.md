# LineageGuard-AMR: Decisions on the Three Open Questions and Stage 2 Gap Panel

**Project:** LineageGuard-AMR (Nipun Gupta, Moksh Maheshwari; guide Dr. A Robert Singh).
**Date:** 11 Nov 2026. Panel written 01:00–01:45 IST (UTC+5:30), which is 19:30–20:15 UTC on 10 Nov 2026.
**Status:** Development review only. Every pilot number quoted is DEV-ONLY. All of them come from the fold_L4 source side (L1, L2, L3), as reported in `STAGE2_REPORT.md` and `outputs/stage2/pilot_fold_L4.json`. No sealed lineage was read. No clinical, causal or publication claim is made.

## 0. Method note (read first)

- **One agent wrote all five reviewer roles.** No separate agents were launched; this session has no tool for spawning sub-agents. Each role in §3 is a section I wrote under that role's brief, and the discussion in §4 is me re-reading each role from the others' viewpoints. Treat this as a structured self-review, not independent expert review. The same disclosure applied to the Stage 1 panel.
- **What I read.**
  - Locally: `LineageGuard_Protocol_v2.md`, `STAGE1_REPORT.md` and `STAGE2_BRIEF.md` in full; `Stage1_Gap_Panel.md` (headline findings, §10 decision list and §11 sources).
  - From the Origin repo `nipun-gupta/tmp-7983f18cbb93bd4d`, via the `cursor-origin` `get_file_contents` tool, base64-decoded:
    - `STAGE2_REPORT.md` (26,832 bytes);
    - `AMENDMENTS.md` (3,930 bytes);
    - `config/open_decisions.yaml` and `config/study.yaml`;
    - `outputs/stage2/pilot_fold_L4.json`;
    - `editors/deterministic.py`, `editors/random_edit.py`, `pilot/headroom.py` and `core/age_seal.py`;
    - `config/prompts/system.txt` and `task_template.txt`.
  - Where the local copies are:
    - `STAGE2_REPORT.md` and `AMENDMENTS.md` in `/workspace/lineageguard/`;
    - the two YAML files in `config_snapshot/`;
    - the code and JSON in `stage2_repo_copies/`.
  - Decoded byte counts match the sizes the repo listing reports.
- **Transcripts.** `/workspace/cloud-agent-transcripts/` holds two files, dated 7 Nov and 10 Nov 2026 23:30 IST. Both predate the Stage 2 output stamps (00:23–00:40 IST, 11 Nov), so no Stage 2 coding-agent transcript was available. I did not rely on them.
- **Evidence labels.**
  - **[O]** observed in a source fetched or read this session.
  - **[S2]** a figure from `STAGE2_REPORT.md` or `pilot_fold_L4.json`.
  - **[P]** Protocol v2.
  - **[C]** my arithmetic on those figures.
  - **[I]** inference or design opinion.
  - **UNVERIFIED** could not be checked.
- **What I computed myself.** Only label-free checks:
  - a codon check of the 7 rpoB rows against the WHO workbook and an NCBI reference fetch;
  - the fabG1 codon-203 reference bases.

  No CRyPTIC phenotype was read by me. No LLM was called.

---

## 1. Decisions on the three open questions

### D1. Custodian (U1): **PROPOSED, Dr. A Robert Singh, pending his consent and his `age` public key**

- **Why him.** He is not a developer. Protocol §1.1 already names him as the recommended custodian. As guide he is already accountable for the freeze and the deviation log.
- **Independence caveat [I].** The guide supervises the developers and has an interest in the project succeeding. The custodian role is procedural, which mitigates this. The custodian:
  - holds the private key;
  - runs the frozen evaluation script once;
  - releases only pre-registered tables.

  The fallback is a nominated lab member who does not touch models or prompts. That person must be named by Dr. Singh, not by the developers.
- **What only the user can do.** Nipun must ask him; I did not contact anyone. A draft is in `Custodian_Request_Draft.md`.
- **What stays blocked until his public key arrives:**
  - re-sealing the real folds;
  - retiring and deleting `data/custodian/seal.key`;
  - Freeze 1 final. A Freeze-1 *release candidate* can still be tagged (see §6).
- **Simplification worth recording (protocol-consistent, [I]).** In Study A no arm ever sees target data. Every edited coefficient vector, including the LLM's, can therefore be computed on `source_k` and hashed at Freeze 2. The custodian's one-shot run then only *scores* frozen vectors on `sealed_k`. This means:
  - the custodian never runs an LLM;
  - held-out data can never reach a prompt, by construction.

### D2. Editor LLM (U7, open-decisions `llm`/`budget`): **open-weights primary, `microsoft/Phi-4-mini-instruct` at revision `cfbefacb99257ffa30c83adab238a50856ac3083`**

**Selection rules applied.**
1. The training cut-off must be *published* and before 30 Oct 2026.
2. The version must be pinned and reproducible.
3. Zero cost to the user.
4. Runnable on a CPU box or a free tier.

**Candidates checked this session:**

| Candidate | Published cut-off (source fetched this session) | Pin | Licence / access | Feasibility here | Verdict |
|---|---|---|---|---|---|
| `microsoft/Phi-4-mini-instruct` (3.8B) | "static model trained on offline datasets with the cutoff date of June 2024 for publicly available data"; "Trained between November and December 2024"; release Feb 2025 [O, model card at the pinned revision] | HF commit `cfbefacb99257ffa30c83adab238a50856ac3083` (2025-12-10, README-only change). Weight LFS SHA-256: `model-00001-of-00002.safetensors` `bc703090b63eda16f639fa4de7ac54635c23105ab1da2f6ec4d3403151d38ee6` (4,903,637,712 B); `model-00002-of-00002.safetensors` `7ff79b9d2d31076bac2663393451f6530f4fc8ca49b09002116c92c373dba983` (2,768,428,504 B); `tokenizer.json` `382cc235b56c725945e149cc25f191da667c836655efd0857b004320e90e91ea` [O, HF API tree] | MIT, not gated [O] | About 7.7 GB of bf16 weights [C, from the LFS sizes]. 128K context [O]. CPU-feasible; speed UNVERIFIED until benchmarked | **Primary** |
| `microsoft/phi-4` (14B) | "cutoff dates of June 2024 and earlier for publicly available data"; release 12 Dec 2024 [O, model card] | HF commit `2db69c1c3e91a05d2c64a3185acfbaf36f744e25` (2026-07-14, generation-config stop-token change) [O] | MIT, not gated [O] | About 29 GB bf16 [I, 14B × 2 bytes]. Not feasible on this box (15 GB RAM) or, I believe, a free Colab GPU without quantisation [I]. Quantising changes the model | Alternative **only** if a ≥32 GB RAM machine exists. Must be chosen *before* any real-pack LLM call, never after |
| `meta-llama/Llama-3.2-3B-Instruct` | "Knowledge cutoff December 2023"; "pretraining data has a cutoff of December 2023" [O, model card] | HF commit `0cb88a4f764b7a12671c53f0838cd831a0843b95` [O, HF API] | Llama 3.2 Community License; gated ("manual") [O]. Needs Nipun's own free HF account and licence acceptance | 3.2B, CPU-feasible [I] | **Optional open-weights replicate** (a different model family) |
| Hosted Gemini API (free tier) | Not checked per model: UNVERIFIED | — | On the pricing page, free-tier rows say "Used to improve our products: Yes", and several current models list the free tier as "Not available" [O, ai.google.dev pricing page] | — | **Rejected as primary.** It conflicts with protocol §18.1, "no training on our prompts", and no cut-off was verified |
| Qwen2.5-7B-Instruct, OLMo-2-1124-7B-Instruct, granite-3.3-8b-instruct, gemma-3-4b-it | I fetched only the HF API metadata (sha, gating). I did **not** verify a cut-off: UNVERIFIED | — | — | — | Not selectable under rule 1 |

**Why Phi-4-mini is the primary.**
- Its cut-off is published.
- Its training dates (Nov–Dec 2024) bound its knowledge well before:
  - the WHO 3rd-edition data cut-off (5 Jul 2025 [P]);
  - the 30 Oct 2026 release.

  S4 (temporal regrading) is therefore *not contaminated by the 3rd edition*.
- It may know the WHO 2nd edition (2023) and the CRyPTIC papers from 2022. Both must be disclosed [I].
- It is MIT-licensed, ungated, small enough for CPU, and pinned by commit plus weight hashes.

**Honest limitation [O + I].** The model card itself says the model "does not have the capacity to store too much factual knowledge". A null result from this arm therefore speaks to *this pinned small model*, not to "LLMs". That makes the annotation-only arm X1 and the R1/E3 contrasts essential.

**Settings to pre-register (proposed; the team signs off at Freeze 2):**
- Runtime: `transformers` with the native Phi-3 implementation (`trust_remote_code=False`), in a pinned environment (exact `torch` and `transformers` versions in the lock file), on a single fixed execution platform. The CPU box is the primary; the platform is recorded, because bf16-on-CPU and fp16-on-GPU numerics differ.
- Decoding:
  - greedy (`do_sample=False`, i.e. temperature 0);
  - `torch.manual_seed(20261111)`;
  - `torch.use_deterministic_algorithms(True)`;
  - a fixed thread count.
- Limits:
  - `max_new_tokens` = 1,536 per chunk;
  - prompt ≤ 16,384 tokens, counted with the pinned model's tokenizer;
  - chunk size 20 blocks, sorted by gene then position (§8.3).

  At chunk size 20, Stage 2 measured 7 RIF chunks and 4 INH chunks on fold_L4 [S2].
- Nondeterminism (§8.4). Keep R = 5 realizations. With local greedy decoding they are *expected* to be identical. Report that as a determinism check (Fleiss κ = 1 expected); do not hide it. This is a clarification, not a change.
- **Budget.** US$ 0 / INR 0. The compute cap is proposed as 72 CPU-hours for all LLM pilot runs. The §11.2 80% rule applies to CPU-hours instead of money. The 72-hour figure is a placeholder that the team must confirm. It is not derived from a benchmark.

**How Stage 3 handles the Stage 2 "no external LLM" ban.** The ban stays for hosted APIs. Stage 3 may:
1. Download only the pinned revision from huggingface.co, and verify the SHA-256 of every LFS file against the values above.
2. Afterwards, run with `HF_HUB_OFFLINE=1` and a socket-blocking test, with no API keys anywhere.
3. Call the real model in Stage 3 **only on synthetic or planted packs** (smoke test). Real-pack LLM pilot runs wait until after Freeze 1, as protocol §1.2 places Freeze 1 before the pilot.
4. Log every prompt and response verbatim, with SHA-256 hashes of the inputs, the prompt, the response and the model files.
5. Never include held-out data. Packs are built from `source_k` only, and an audit test fails if a sealed path, a target accession or a lineage name (outside X6) is in any prompt.

**Open-weights replicate.** Yes, optional and Tier 2: `meta-llama/Llama-3.2-3B-Instruct` @ `0cb88a4f764b7a12671c53f0838cd831a0843b95`. Nipun must accept the licence himself. The HF token stays outside the repo. Its weight hashes must be recorded at download, because I could not list them; the repo is gated.

**Not a blocker.** Every value above was verified this session. The one UNVERIFIED item is CPU wall time, which Stage 3 measures.

### D3. U3, source-side pilots on fold_L2 and fold_L3: **APPROVE, with conditions**

**Leakage analysis [I].**
- The fold_L2 source (L1, L3, L4) and the fold_L3 source (L1, L2, L4) expose L4 labels and L4-as-pseudo-target transfer results. L4 is the held-out lineage of fold_L4.
- This is exactly the residual leave-one-lineage-out (LOLO) caveat that protocol §12.5 pre-registers. It is mitigated by option A: global use of the pilot is veto-only, and tuning is fold-local.
- L4 labels already sit in plaintext on the developer side, inside the fold_L1, L2 and L3 source tables (§5.2.2 note). Running U3 therefore adds *exposure of results*, not access to new data.
- I found no leakage mechanism beyond the pre-registered one, **provided** the following conditions hold. Without U3, the §12.4 veto ("median across folds and pseudo-targets") cannot be computed at all.

**Conditions:**
1. Run only after the Freeze-1 release-candidate tag. That tag freezes the pilot script, the E3 family and grid, the action space, the veto definition and the U8 consequence (AP-4).
2. Deterministic arms (B0, E1–E5, C1, R1, R2 scaffold) and the oracle only. No LLM runs on these sources in Stage 3.
3. Fold-local selection only. Results from fold_L2/L3 must not change anything in fold_L4, any global rule or the prompt templates without a logged amendment marked "informed by U3".
4. fold_L1 source remains label-unused. A fold_L1 pilot is a separate decision.
5. No sealed read anywhere.

**Approval record.** Nipun delegated the choice ("select the best", message pt26u). `open_decisions.yaml` should record U3 as approved on that basis. **If Nipun does not regard that as explicit approval, he should change the YAML before Stage 3 starts.** The Stage 3 brief gates the task on the YAML entry.

---

## 2. Stage 2 facts the panel relied on (DEV-ONLY)

- **δ.** About 5% of the source Brier is 0.0019, so the floor binds: δ = 0.005 [S2/P].
- **H_oracle**, maximum over the grid (B = 20, κ = 0.5) [S2], with share of δ [C]:

  | Drug | L1 | L2 | L3 |
  |---|---|---|---|
  | RIF | 0.001135 (23% of δ) | 0.001061 (21%) | 0.001139 (23%) |
  | INH | 0.006691 (134%) | 0.000510 (10%) | 0.000321 (6%) |

- **Selected E3 gain (macro).**
  - RIF: 0.038313 − 0.037979 = 0.000334, which is 6.7% of δ [C].
  - INH: 0, because the identity edit was selected [S2].
- **R1 (200 seeds, RIF).** Mean 0.038123, SD 0.000151, minimum 0.037761 [S2].
  - The *average random edit* beats identity by 0.000190 [C].
  - E3 beats the random mean by only 0.000144, about 0.95 random-SD [C].
  - The best random seed beats E3 [S2].
- **C1 ΔBrier vs B0 (INH)**: L1 0.001286, L2 0.001053, L3 0.000919 [S2]. Calibration alone beats every INH editor point on this fold.
- **B0 Brier-sum shares by cell** [S2, `brier_decomposition_b0`]:

  | Drug | Target | S with protected feature | R with no protected feature |
  |---|---|---|---|
  | RIF | L2 | 0.683 (161 isolates) | 0.131 |
  | RIF | L1 | 0.368 | 0.446 |
  | RIF | L3 | 0.381 | 0.310 |
  | INH | L1 | 0.270 | 0.388 (13 isolates, mean Brier 0.91) |
  | INH | L2 | 0.302 | 0.454 |
  | INH | L3 | 0.312 | 0.551 |

- **Action spaces (read from the code) [O, `editors/deterministic.py`, `editors/random_edit.py`, `pilot/headroom.py`].**
  - E3 can attenuate only Group 4/5 blocks.
  - R1 and the oracle can attenuate *any* non-protected block, including Group 3, unlisted and pooled blocks.
  - The LLM system prompt also allows attenuation of Group 3 and unlisted blocks; it only forbids treating them as neutral [O, `system.txt`].
- **Sealing.** `core/age_seal.py` is a custom "LGAGE1" X25519 + HKDF + HMAC format. It reads a raw 32-byte public key [O]. It is **not** the standard `age` file format, and it cannot take the `age1…` key that `age-keygen` prints [O, age README].

---

## 3. Reviewer roles (all written by me; see §0)

### 3.1 Statistician

**S-1. The headroom veto will probably remove Family A, and what happens next is not pre-registered. Severity: Critical.**
- On fold_L4 the median H_oracle is 0.00113 for RIF (0.0011 if L1 is dropped under the ≥100 rule) and 0.00051 for INH, against δ = 0.005 [C].
- For INH, the cross-fold median can reach δ only if at least 5 of up to 9 pseudo-target values are ≥ 0.005. Two of the 3 seen so far are below 0.001 [C].
- For RIF, every value seen is about a fifth of δ [C].
- On present evidence, "insufficient headroom" is the likely outcome for both drugs [I].
- Open decision U8 (what happens if Family A is vetoed) is still unset. If it is decided *after* the U3 numbers are seen, that decision is a forking path.
- **Fix.** Pre-register U8 in Freeze-1-rc, before U3 runs; see AP-4.
  - Per §11.1, a vetoed hypothesis is labelled "insufficient headroom" and is not tested.
  - θ, the TOST interval and the safety co-primaries are still computed and reported, as descriptive results.
  - Study B (H2) becomes the lead confirmatory family, under its own pre-registered veto.
  - The S3/S4/S5 secondaries are reported as planned.

**S-2. RIF is headroom-capped, not "under-powered". Severity: High (interpretation).**
- Per-lineage paired standard errors are about 0.0001–0.0007 [S2, T7]. Simulated power at θ = δ would very likely be high [I].
- The binding constraint is that θ ≥ δ is out of reach: the greedy oracle, an optimistic upper reference that selects on target labels, reaches about 0.0011.
- **Implications to state honestly:**
  - if RIF is tested, the best plausible result is "superior, below MEI" or "practically equivalent";
  - the TOST equivalence (90% CI within ±0.005) is *almost guaranteed by construction* unless the LLM harms by more than about 0.004 [I], so equivalence must not be presented as evidence of LLM value;
  - the informative RIF content is safety (no harm) and the S3 edit audit.
- **Fix.** Add a pre-registered *expectation statement* (AP-5; no rule change): "RIF: insufficient headroom expected; if tested, equivalence is uninformative about benefit."

**S-3. Do not make INH the primary. Severity: High (process).**
- Holm in §10.3 treats RIF and INH symmetrically. "Primary" is a narrative and sample-size label only [P]. Swapping it changes no test, no α and no decision.
- The INH headroom seen so far sits in L1, which is never a confirmatory target [P].
- The swap would be results-driven. The Stage 2 numbers have been seen, so it would be a textbook researcher-degrees-of-freedom move.
- **Fix.** Record it as considered and rejected (AP-6). Leave δ unchanged as well (AP-7).

**S-4. E3's dev estimate is selected in-sample. Severity: Medium.**
- The E3 point is the argmin of the mean Brier over the same three pseudo-targets on which ΔE3 is then reported. The bootstrap standard errors ignore that selection.
- **Fix.** Add a nested estimate: select on two pseudo-targets and score on the third. Report it beside the current figure, as a diagnostic only.

**S-5. The veto quantity is under-specified. Severity: Medium.**
- Three questions are open:
  - Which (B, κ)? The protocol says "best achievable within the allowed grid", which is the maximum over the grid.
  - Which folds? Confirmatory folds only (L2, L3, L4), or fold_L1 too?
  - Which pseudo-targets? Only those meeting the ≥100 rule?
- Should L1 pseudo-targets count towards a veto about confirmatory lineages? The protocol does not exclude them, so they count.
- **Fix.** Clarify in AP-2 as "maximum over the grid; folds L2, L3, L4; eligible pseudo-targets only". Do not change the median rule.

**S-6. RIF L1 has 87 resistant blocks, fewer than 100. Severity: Medium.**
- The rule is pre-registered, and the result is robust to the mask (87 Marin, 88 PE/PPE at 12 SNPs; 84 at 25 SNPs) [S2].
- So RIF L1 is not a pseudo-target in any fold, and it stays descriptive only as an outer target.
- The Stage 2 RIF E3 selection averaged over L1, L2 and L3, which is inconsistent with the rule.
- **Fix.**
  - Re-run the fold_L4 RIF selection on L2 and L3 only (primary) and report the L1-inclusive run as a sensitivity.
  - A *pre-declared* relaxed-threshold sensitivity is allowed and must be labelled as such. At 5 SNPs, RIF L1 has 100 Marin and 107 PE/PPE resistant blocks [S2], so it meets the rule there.
  - Never change the primary rule silently.
  - INH L1 (131) stays eligible.

### 3.2 TB genomics / biology

**B-1. The 43 name-only rows: amino-acid matching is WHO's own grading unit for protein-coding genes. Severity: Low (verified for the 7 Group 1/2 rows); Medium as a process fix.**
- **WHO definitions [O, Annex B `Description_of_terms_used`]:**
  - `variant` is "Mutation in amino acid coding format";
  - `genomic position` is "Genomic position in H37Rv for indels, intergenic and ribosomal mutations";
  - only fabG1 (within inhA), furA (within katG) and aftA (within embC) are "analysed on the nucleotide level" [O, `Gene_Coordinates`; WHO 3rd ed. text footnotes 13–14, local PDF SHA-256 `a889eebc…af195`, matching the Stage 1 manifest].

  For rpoB missense rows the position list is therefore not a defined join key. The amino-acid name is.
- **My codon check** (`stage3_panel_sources/verify_rpoB_name_only.py` and `.out`; rpoB CDS start 759807 from `Gene_Coordinates`; reference bases fetched from NCBI efetch, NC_000962.3:761092–761147). For all 7 rows the H37Rv reference codon translates to the WHO reference amino acid:

  | Row | WHO grade | Reference codon | Required change |
  |---|---|---|---|
  | D435Y | 1 | GAC | 761109 G>T |
  | K446Q | 2 | AAG | 761142 A>C |
  | G442E | 2 | GGG | 761131 G>A |
  | T444P | 2 | ACC | 761136 A>C |
  | N437Y | 2 | AAC | 761115 A>T |
  | S431G | 2 | AGC | 761097 A>G |
  | Q436N | 2 | CAG | two bases, 761112 and 761114 |

  - Six rows need one base change, and that base is the only in-codon position in WHO's list.
  - Q436N needs two changes; WHO lists only 761112 inside the codon.
  - The other listed positions fall in adjacent codons (e.g. D435Y lists 761107 and 761108, which are codon 434). That is consistent with WHO pooling positions from multi-nucleotide calls [I].
- Correction to the Stage 2 wording: only **D435Y** is grade 1; the other six are grade 2 (interim) [O].
- I did **not** inspect the CRyPTIC tokens for these rows; I have no CRyPTIC tables on this box. The remaining 36 rows are unchecked.
- **Fix.**
  - Reclassify protein-coding rows in protein-level genes as "amino-acid-level match (WHO unit), reference codon verified".
  - Require position matching only for nucleotide-level genes, promoters/intergenic, indels and rRNA.
  - Add regression tests for these 7 rows.
  - List and check the other 36 the same way.

**B-2. fabG1 L203L over-protection. Severity: Medium.**
- Codon 203 of fabG1 is CTG at 1674046–1674048 [O, NCBI efetch: `GGGGCGCTGCAAT` from 1674040].
- Two different alleles give the same "L203L" token:
  - c.607C>T (`inhA_c.-156C>T`, grade 3);
  - c.609G>A (`inhA_c.-154G>A`, grade 1) [O, Annex B].
- WHO analyses the fabG1 coding region *at the nucleotide level* because the −154G>A change creates an alternative inhA promoter [O, WHO 3rd ed. text]. The CRyPTIC amino-acid token loses that resolution.
- **Policy:**
  1. **Position-specific grade wherever the nucleotide is resolvable.** Split the token into two features (`fabG1_c.609G>A` protected; `fabG1_c.607C>T` grade 3) using genome positions from VARIANTS or FASTA_FILES.encoded (B-3).
  2. If a collision cannot be resolved for an isolate, use the **most severe** grade (protect) and log it. Over-protection only shrinks the editable space, whereas under-protection could attenuate a Group 1 determinant.
  3. Apply the same rule to the four Group 4/5 collisions (`katG P241P`, `katG P29P`, `rpoB T229T`, `rpoC G1071G`).
- **Report** how many of the 90 fold_L4-source L203L carriers [S2] are c.609 versus c.607. These are genotype-only counts.

**B-3. VARIANTS.parquet has no genome-position column. Severity: Medium.**
- It has `GENE`, `GENE_POSITION`, `CODON_IDX`, `NUCLEOTIDE_INDEX`, `VARIANT` and `VCF_IDX` [S2].
- **Fix.**
  - Derive the genome position from the gene coordinates in `AL123456.3.ft` plus `GENE_POSITION`/`NUCLEOTIDE_INDEX`, respecting strand.
  - Check that the reference base equals NC_000962.3.
  - Cross-validate against the per-sample substitution lists in `FASTA_FILES.encoded`, which are genome-indexed and label-free: at least 1,000 random (sample, SNV) pairs, with 100% agreement required.
  - For B-2, the FASTA archive alone gives each sample's base at 1674046 and 1674048 directly.

**B-4. Biology of the low RIF headroom. Severity: High (interpretation; no code bug).**
- On RIF L2, 68% of B0's Brier sum comes from 161 *phenotypically susceptible isolates carrying a protected feature* [S2]. Attenuation-only edits of non-protected blocks cannot remove that loss [I].
- Plausible contributors, not tested here:
  - rpoB mutations that confer MICs near the 0.5 mg/L ECOFF;
  - phenotypic misclassification at the ECOFF.
- **Fix.** Report this decomposition as a pre-registered secondary (U6, "editable-stratum Brier") so a null result is read correctly. Do not relax protection; protection is a safety rule, not a tuning knob.

**B-5. INH L1: where the oracle headroom probably sits. Severity: Medium (diagnostic gap).**
- Non-protected contribution on INH L1 is dominated by *negative* β mass (mean −1.53 logits per row against +0.24) [S2]. The 13 resistant L1 isolates without a protected feature have a mean Brier of 0.91 [S2].
- Hypothesis [I]: the oracle gains by attenuating negative, susceptibility-direction coefficients on lineage-associated non-protected blocks. That would be partly a covert recalibration toward L1.
- The oracle does not log which blocks it chose [O, `headroom.py`], so this cannot be checked from the Stage 2 outputs.
- **Fix.** Log the oracle path with block annotations (grade class, consequence, β sign, stratum carrier fractions).
- No wording should say that any of these variants "cause" anything.

### 3.3 ML methods

**M-1. The action space is asymmetric. Severity: High (comparator parity).**
- E3 is restricted to Group 4/5 blocks. The LLM, R1 and the oracle can attenuate Group 3, unlisted and pooled blocks too [O].
- Consequences:
  - an LLM win could come from a larger action space rather than better knowledge;
  - "Room = H_oracle − H_E3" mixes the two.
- That breaks the equal-information *and equal-action* premise of θ_A.
- **Fix (AP-3, needs guide sign-off; panel-selected Option B).** Use one common action space for *every* editor, including the oracle and R1:
  - Group 4/5 and silent: {1, 0.75, 0.5, 0};
  - Group 3, unlisted and pooled non-silent: {1, 0.75, 0.5}. **No zero**, so they are never neutralised [P §10.6 forbids treating them as neutral].
  - E3 gains a pre-specified branch for the second class, scored with the same annotation points at a stricter threshold.
- **Option A** restricts the LLM and R1 to Group 4/5. It is simpler, but it reduces the LLM to roughly E2, so the panel did not select it.
- Either way:
  - report the oracle in both spaces;
  - fix the choice in Freeze-1-rc, *before* U3;
  - flag it as informed by the dev pilot, because Stage 2 showed the INH E3 null and the oracle headroom.

**M-2. On RIF, the E3 gain looks like generic shrinkage. Severity: High (interpretation).**
- The average random matched-budget edit beats identity, and E3 sits only about 0.95 random-SD better [C].
- C1 (calibration only) beats every INH editor point [S2].
- **Fix.**
  - Report E3's rank among the 200 R1 seeds.
  - Add a descriptive "uniform shrink of all eligible blocks" diagnostic at 0.75 and 0.5. This is not a new arm and has no test.
  - Keep L vs R1 and L vs C1 prominent (S1).
- A future LLM gain on RIF that does not beat R1's distribution is not evidence of knowledge use.

**M-3. The oracle is greedy and opaque. Severity: Medium.**
- It is a lower bound on the true oracle [O, docstring], so the veto is conservative only in one direction, and it logs no path.
- **Fix.**
  - Log the path (B-5).
  - Add an exhaustive or beam oracle for B ≤ 5 on the fold_L4 source as a sensitivity; it never replaces the pre-registered greedy veto.
  - Unit-test greedy ≤ exhaustive on synthetic data.

**M-4. Inner vocabulary parity. Severity: Low; check needed.**
- If the per-fold vocabulary (≥5 carriers) is fitted on the whole fold source, pseudo-target-only variants enter inner models with β ≈ 0. In the outer test, target-only variants are absent instead.
- I did not read `features/` and cannot confirm which applies: UNVERIFIED.
- **Fix.** Fit the vocabulary on inner-training lineages only, and add a test.

**M-5. Missing Stage 2 deliverables. Severity: Low.**
- The edited-block Jaccard index is in the JSON only: median 0.60 for RIF and 0.71 for INH over 666 pairs [S2]. It is not in the report.
- Murphy decompositions for E4, E5 and C1 were not reported.
- **Fix.** Add both to the Stage 3 report.

**M-6. LLM-arm opportunity, not evidence. Severity: Medium.**
- E3 misses the INH L1 headroom because its score never fires on the blocks the oracle uses. Under the current code it *cannot*, if those blocks are Group 3 or unlisted (M-1).
- For the LLM this is an *opportunity*:
  - a model with real biological priors could pick lineage-marker coefficients that do not transfer;
  - but the headroom is on a non-confirmatory pseudo-target and was found with target labels.
- Nothing here is evidence that an LLM will find it.

### 3.4 Reproducibility and security

**R-1. The sealing format is incompatible with standard `age`, and seal.key remains. Severity: High.**
- The repo's "LGAGE1" format uses raw 32-byte public keys and custom HKDF + HMAC framing [O]. A custodian using `age-keygen` gets an `age1…` key [O, age README] that this code cannot read.
- Custom cryptography also means the custodian cannot decrypt with a standard, independent tool.
- **Fix.**
  - Re-implement the seal using the standard `age` binary, or the `pyrage` bindings (PyPI `pyrage` 1.4.0 exists [O]; its licence field was empty in the PyPI JSON, so check its licence: UNVERIFIED).
  - Test with throwaway `age-keygen` keys and a round trip through the official `age -d`.
- **Transition, once the real key arrives:**
  1. Commit the custodian's `age1…` recipient to `config/custodian_recipient.txt` and verify it with him out-of-band, by reading back the last 8 characters.
  2. Do a **canary** round trip: encrypt a dummy file; he decrypts it and returns its SHA-256.
  3. Re-seal every real fold to the recipient. Put the commitment salt *inside* the encrypted payload, and wipe it from the developer side.
  4. Publish the ciphertext SHA-256 values and the salted commitments.
  5. Shred `seal.key` and the old symmetric ciphertexts, and log `deleted: true` with hashes.
  6. Tag Freeze 1 final.

  None of this happens in Stage 3.

**R-2. Sealing is an audit trail, not secrecy. Severity: Medium (disclosure).**
- Labels are derivable from the public CRyPTIC release. L4 labels are already in plaintext in the other folds' source tables.
- **Fix.**
  - Say so in the report.
  - Make the outer runner refuse unless the commit hash, the manifest hash and the custodian key are all present.
  - Add a file-access log for every label-reading entry point (fold, path, timestamp).

**R-3. Freeze ordering. Severity: Medium.**
- Freeze 1 has not happened, although two pilots have run (A1) and U3 will add a third.
- **Fix.**
  - Tag `freeze1-rc1` with a SHA-256 manifest *before* U3.
  - Freeze 1 final needs:
    - the custodian key and re-seal;
    - Dr. Singh's margin sign-off (§18.5);
    - the registry choice (U11).

**R-4. Determinism and provenance of the LLM. Severity: Medium.**
- **Fix.**
  - Verify the weight hashes at load.
  - Pin the environment.
  - Record the CPU model and thread count.
  - Test that two identical runs give identical bytes.

**R-5. Other data hygiene. Severity: Low.**
- The 36 cohort runs absent from the FASTA archive were dropped from the 12-SNP scheme [S2].
  - **Fix.** For eligibility counts, exclude them (conservative). For the bootstrap, give each its own block, and run a sensitivity with them dropped.
- The Marin BED came from a mirror repository [S2].
  - **Fix.** Fetch the journal supplement or the farhat-lab original and compare hashes.

### 3.5 Devil's advocate

**DA-1.** If the veto fires for both drugs, the "primary" study is a description of why attenuation-only editing *cannot* matter under protected Group 1/2. Is that a Major Project contribution? *Response:* yes. It is a pre-registered benchmark finding, provided the editable-stratum decomposition (B-4) is reported. The genuine tests then sit in Study B and S3–S5. Framing is decided now (AP-4), not later.

**DA-2.** Picking a small 3.8B model sets the LLM up to fail. *Response:* this is a fair risk. The alternatives are:
- a hosted model, which would cost money, use the data for training on the free tier, and have no verified cut-off;
- a 14B model, which this hardware cannot run unquantised.

Disclose the limitation, and keep Phi-4 14B as a *pre-declared* alternative chosen before any real-pack call, only if the hardware exists.

**DA-3.** The action-space amendment (M-1) is itself results-informed: we saw INH E3 select identity. *Response:* agreed. That is why it is flagged as informed by the dev pilot and needs guide sign-off. The justification is the parity principle, not the INH number. Both oracle spaces are reported.

**DA-4.** U3 lets developers see L4 transfer numbers before the fold_L4 outer test. *Response:* this is pre-registered (§12.5) and inherent to LOLO. Conditions 1–3 of D3 limit its use to veto and fold-local tuning. The residual risk is human: insights leaking into "global" prompt design. That is disclosed, and prompt templates are frozen in Freeze-1-rc.

**DA-5.** Equivalence is near-guaranteed (S-2). Someone will still headline "the LLM is as good as the expert rule". *Response:* AP-5 puts the caveat in writing before any result.

---

## 4. Discussion (cross-role)

- **Statistician vs ML on M-1 (Option A vs B).** The statistician preferred Option A, because it has fewer moving parts and less forking. ML and biology preferred Option B, because Option A tests a question nobody asked ("can an LLM pick among Group 4/5 better than E2?").
  - **Resolution:** Option B, plus mandatory reporting in both spaces, adopted provisionally for Freeze-1-rc and subject to the guide.
- **Biology vs statistics on L1.** Biology noted that INH L1 carries the only above-δ headroom and is the lineage with the most published background effects (Fenner et al., cited in Protocol v2 §2; not re-opened today). Statistics insisted L1 stays descriptive as an outer target, and that L1 pseudo-targets only enter the veto under the existing rule.
  - **Agreed.**
- **Security vs timeline.** Security wanted no pilot before the real re-seal. Statistics noted that U3 does not touch sealed files and that the veto is needed for planning.
  - **Resolution:** run U3 after Freeze-1-rc. The re-seal waits for the key.
- **Devil's advocate vs everyone on δ.** All roles agreed: no δ change and no primary swap (AP-6, AP-7).

---

## 5. Consolidated gap list

| ID | Gap | Severity | Fix | Stage 3 task |
|---|---|---|---|---|
| S-1 | Veto likely fires; consequence U8 unset | **Critical** | AP-4 in Freeze-1-rc before U3 | T0, T7 |
| M-1 | E3 vs LLM/R1/oracle action-space asymmetry | **High** | AP-3 common action space; oracle in both spaces | T3 |
| R-1 | Custom seal format; seal.key remains | **High** | Standard `age`; canary; transition plan; no re-seal yet | T11 |
| M-2 | RIF E3 gain ≈ random shrinkage; C1 beats INH editors | **High** | R1 rank; uniform-shrink diagnostic; S1 prominence | T4 |
| S-2/B-4 | RIF headroom-capped; loss sits in protected-S cell | **High** | AP-5 expectation; editable-stratum secondary (U6) | T0, T4 |
| S-3 | Temptation to swap primary to INH / change δ | High (process) | AP-6/AP-7 rejected and logged | T0 |
| B-2 | fabG1 L203L collision | Medium | Position-specific split; most-severe fallback | T1 |
| B-3 | VARIANTS has no genome position | Medium | Derive + validate vs reference and FASTA archive | T2 |
| S-6 | RIF L1 fails ≥100; Stage 2 E3 used L1 | Medium | Re-select on L2/L3; L1 and 5-SNP as labelled sensitivities | T4 |
| S-5 | Veto quantity under-specified | Medium | AP-2 clarification | T0 |
| S-4 | In-sample E3 estimate | Medium | Nested estimate | T4 |
| M-3/B-5 | Greedy oracle; no path log | Medium | Log path; exhaustive B ≤ 5 sensitivity | T5 |
| M-6 | LLM-opportunity framing | Medium | Report wording rule | T12 |
| R-3 | Freeze ordering | Medium | `freeze1-rc1` before U3 | T7 |
| R-2/R-4 | Audit-trail framing; LLM determinism | Medium | Access log; hash-verified load; byte-identical rerun | T6, T9 |
| B-1 | 43 name-only rows | Low (7 verified) / Medium (process) | Reclassify as amino-acid-level; codon test; check other 36 | T1 |
| M-4 | Inner vocabulary parity | Low (UNVERIFIED) | Check and fix | T6 |
| M-5 | Jaccard and Murphy (E4/E5/C1) unreported | Low | Report | T12 |
| R-5 | 36 missing runs; Marin BED provenance | Low | Rules above; hash vs original | T2 |

**Top five:**
1. S-1 (Critical).
2. M-1 (High).
3. R-1 (High).
4. M-2 (High).
5. B-2 with B-3 (Medium; correctness of protection).

---

## 6. Amendment proposals (to be logged in `AMENDMENTS.md` as PROPOSED; none changes the endpoint, the δ value, the margins or H1/H2)

| ID | Type | Content | Informed by dev pilot | Needs |
|---|---|---|---|---|
| AP-1 | Clarification | WHO join semantics: amino-acid-level for protein-coding rows in protein-level genes; nucleotide-level for fabG1/furA/aftA, promoters, indels and rRNA; collision policy = position-specific, else most severe | no (label-free mapping audit) | — |
| AP-2 | Clarification | Pseudo-target eligibility uses 12-SNP blocks (both masks agree for RIF L1). Veto statistic = H_oracle at the maximum over the (B, κ) grid, median over eligible pseudo-targets in folds L2, L3, L4. L1-inclusive and 5-SNP runs are labelled sensitivities | yes | guide sign-off at Freeze 1 |
| AP-3 | Design (comparator) | Common action space for all editors including oracle and R1: Group 4/5 and silent {1, 0.75, 0.5, 0}; Group 3, unlisted and pooled {1, 0.75, 0.5}; E3 gets a pre-specified Group 3/unlisted branch. Oracle reported in both spaces | **yes**; researcher-degrees-of-freedom risk disclosed | guide sign-off; adopted provisionally in Freeze-1-rc |
| AP-4 | Clarification (U8) | If vetoed: "insufficient headroom", no test; θ/TOST/safety reported descriptively; Study B leads under its own veto; S3–S5 as planned. Fixed before U3 | yes | guide sign-off |
| AP-5 | Expectation statement | RIF: veto expected; if tested, equivalence is uninformative about benefit; safety and S3 are the informative outputs | yes | — |
| AP-6 | Considered, **rejected** | Relabel INH as primary. No inferential effect under symmetric Holm; results-driven | yes | — |
| AP-7 | Considered, **rejected** | Change δ or its floor | yes | — |
| AP-8 | Protocol §8.1 change | Primary LLM = open-weights `microsoft/Phi-4-mini-instruct` @ `cfbefacb…3083` (weight hashes recorded); no hosted API arm (zero budget; free-tier data-use terms); replicate `meta-llama/Llama-3.2-3B-Instruct` @ `0cb88a4f…3b95` (optional). R = 5 kept; identical greedy runs reported as a determinism check | no (cost, reproducibility, cut-off) | team + guide |
| AP-9 | Clarification §5.2 | Study A edited coefficient vectors for every arm are produced on `source_k` and hashed at Freeze 2; the custodian's single run only scores them | no | custodian consent |
| AP-10 | Tooling | Replace LGAGE1 with standard `age`; canary protocol; salt inside the payload | no | — |

---

## 7. Next step

1. **Nipun (not the agent).**
   - Send the custodian request (`Custodian_Request_Draft.md`) to Dr. Singh. Separately ask him, as guide, to sign off the margins (m_Se 2 pp, m_Sp 1 pp), AP-3 and AP-4.
   - Confirm or edit the U3 approval entry.
2. **Coding agent.** Execute `STAGE3_BRIEF.md`, in this order: T0–T7 (fixes, tests, Freeze-1-rc), then T8 (U3 pilots and the mechanical veto computation), then T9–T12.
3. **After Stage 3**, and only once the custodian key arrives:
   - re-seal;
   - Freeze 1 final;
   - real-pack LLM pilot runs (fold-local);
   - Freeze 2.

---

## 8. Sources actually fetched or read this session (11 Nov 2026 IST)

**Fetched over the network:**
- HF model card, `microsoft/phi-4`: https://huggingface.co/microsoft/phi-4 (WebFetch).
- HF model card, `microsoft/Phi-4-mini-instruct`: https://huggingface.co/microsoft/Phi-4-mini-instruct (WebFetch). README at the pinned revision: https://huggingface.co/microsoft/Phi-4-mini-instruct/raw/cfbefacb99257ffa30c83adab238a50856ac3083/README.md (curl; copy in `stage3_panel_sources/`).
- HF API, for revision, commits and tree: `https://huggingface.co/api/models/microsoft/Phi-4-mini-instruct` with `/commits/main`, `/tree/cfbefacb…` and `/revision/cfbefacb…`; `https://huggingface.co/api/models/microsoft/phi-4` with `/commits/main`; `https://huggingface.co/api/models/meta-llama/Llama-3.2-3B-Instruct` (curl).
- Metadata only (sha and gating), no cut-off checked: the HF API entries for `meta-llama/Llama-3.1-8B-Instruct`, `allenai/OLMo-2-1124-7B-Instruct`, `google/gemma-3-4b-it`, `Qwen/Qwen2.5-7B-Instruct` and `ibm-granite/granite-3.3-8b-instruct`.
- HF model card, `meta-llama/Llama-3.2-3B-Instruct`: https://huggingface.co/meta-llama/Llama-3.2-3B-Instruct (WebFetch).
- Gemini API pricing page: https://ai.google.dev/gemini-api/docs/pricing (curl; copy saved).
- age README: https://raw.githubusercontent.com/FiloSottile/age/main/README.md (curl; copy saved).
- PyPI JSON for `pyrage`: https://pypi.org/pypi/pyrage/json (curl).
- NCBI efetch, NC_000962.3:761092–761147 and 1674040–1674052: `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000962.3&seq_start=…` (curl; copies saved).

**Repo files** (via `cursor-origin` `get_file_contents`): the files listed in §0.

**Local files read again:**
- WHO Annex B workbook `panel_sources/B09960-eng.xlsx`; its SHA-256 `2d3348e9…1860` matches the Stage 1/2 manifests.
- The WHO 3rd ed. main text `gemini_check/who3.pdf`/`who3.txt`; SHA-256 `a889eebc…af195` matches the Stage 1 manifest.

**Not verified:**
- the CRyPTIC tokens for the 7 rpoB rows and the other 36 name-only rows;
- `features/` vocabulary fitting;
- CPU wall time for Phi-4-mini;
- the `pyrage` licence;
- Gemini model cut-offs;
- the Llama-3.2-3B weight hashes (gated).
- The Fenner et al. citation is carried from Protocol v2; I did not re-open it today.

*No sealed data was read, no LLM was called, nothing was sent to anyone, and nothing was purchased.*
