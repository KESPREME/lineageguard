# Study H bridge gate: result (14 Nov 2026, run 21:14–22:42 IST)

**Verdict: FAIL** (pre-specified in `prod/BRIDGE_GATE_PRESPEC.md`, written before the run). The external run stays blocked. `run_external.sh` refuses to start because `bridge_gate.json` says PASS=false.

| Gate | Rule | Result |
|---|---|---|
| G1 per-variant | ≥ 99% over ≥ 300 | **PASS**: 1,593 / 1,608 = 99.07% (0 ours-only, 15 CRyPTIC-only). Target genes alone: 152 / 157 = 96.8% (secondary, no floor) |
| G2 ETH prediction | ≥ 99/100 | **FAIL**: 98 / 100 |
| G3 large ethA deletions | all detected | **PASS**: 9 / 9 |

All 100 isolates processed (`failed: []`). 9 needed a second attempt because of mid-run restarts. 1 used the R1/R2 out-of-lockstep fallback (ERR4796270).

## Causes of all disagreements (each checked in the BAM/VCF)

1. **Position-ordered FASTQ.** ERR2184288, ERR2184543 and ERR2510676 have reads ordered along the genome, apparently from coordinate-sorted submissions. The "first N reads" cap then covers only part of the genome: breadth was 51%, 47% and 77%.
   - This caused 11 of the 15 CRyPTIC-only variants (4 + 2 + 5).
   - It also caused one G2 discordance: in ERR2184288, ethA/ethR fell in the uncovered half, so the large-deletion rule called a false `ethA del_1.0` and the prediction became R where CRyPTIC says U.
   - The plan's QC (breadth ≥ 95%) would reject all three, but the gate counts them.
2. **FRS ≥ 0.9 drops some true indels.** At homopolymers or repeats, reads that end inside the run cannot show the indel, so the observed FRS is 0.86–0.89. This caused 4 CRyPTIC-only indels:
   - ERR4811339 ethA 1307_ins_c (45/51 reads);
   - ERR4809073 ethA 1194_ins_gtg (54/61) and 869_ins_a (59/66);
   - ERR2510600 pncA 391_ins_g (63/71).

   bcftools called all four; our filter removed them.
3. **Prediction-rule representation (genotype correct).** In ERR4797044 we detected the deletion (ethA del_0.39 + ethR del_1.0). CRyPTIC encodes it as the promoter indel `ethA -38_del_…` + `ethR del_0.95` and predicts U. Our pre-specified proxy rule, "any large ethA deletion = R", gave R. This is a scoring-rule difference, not a calling error. The repo scorer's own rule decides this for real.

There were no ours-only (false-positive) variants anywhere.

## Proposed v2.1 fixes (NOT applied; need a new amendment and a fresh bridge, because they were found on this bridge)

- **(a) Order check:** if genome ≥ 5× breadth is < 0.95 after the capped pass, re-fetch the whole files and re-map. Flag `position_sorted_fastq`.
- **(b) Indel FRS:** use ≥ 0.75 for indels and keep ≥ 0.9 for SNPs. Alternatively, keep 0.9 but emit 0.75–0.9 indels as `is_minor`.
- **(c) Large deletions:** emit them for the scorer and let the repo scorer apply WHO rules. Drop the proxy "→ R" in the gate.
- **(d) Re-validate on a fresh 100-isolate bridge** (new seed, excluding these 100 and the 5 pilot isolates), with the same G1–G3. Cost measured here: about 16 GB and about 1.5 h at 4 streams.

## Disclosed changes after the A46 commit (made during the run, before the gate was computed)

Two crash fixes in `run_batch.py`; neither changes any call.
- Pairing fallback when ENA R1/R2 are out of lockstep (ERR4796270).
- A division-by-zero fix when a whole gene lies inside a called deletion (ERR4797044).

## Throughput (measured)

| Metric | Value |
|---|---|
| Transfer | 11.11 GB in 3,305 s for the final segment |
| Aggregate rate | 3.36 MB/s with 4 parallel streams |
| Per-stream median | 1.50 MB/s |
| Per sample | median 168 MB (mean 162 MB) downloaded, median wall 185 s, about 1.2 MB stored |
| Whole bridge | about 88 min wall for 100 isolates (21:14–22:42 IST, with 2 restarts) |

**External estimate** (1,041 read samples + 5 assemblies): about 168 GB at the measured mean, or about 171 GB from the metadata model. At 3.36 MB/s that is about 14 h. Per-sample pacing from the bridge (about 53 s per isolate at 4 streams) gives about 15–16 h. Fix (a) adds whole-file downloads for position-ordered runs, an unknown share (3/100 in the bridge).
