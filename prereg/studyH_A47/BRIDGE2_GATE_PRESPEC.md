# Bridge-2 gate pre-specification (amendment A47)

Written 2026-11-15 IST, before any bridge-2 sample was downloaded (revised 00:25 IST, still before any download: QC rule, deletion encoding, G3 reference). This file, `bridge2_gate.py`, `run_batch.py` (tg-v2.1-A47) and the manifests below are frozen once A47 is committed. Their hashes are written to `bridge2/inputs.sha256` at launch.

## Set

- Primary: `bridge2_manifest.csv`. It holds 100 CRyPTIC isolates selected by genotype only, with seed 20261115 (`select_bridge2.py`).
- Strata are the same as bridge 1: A 8 large ethA deletions, B 12 ethA small indels, C 60 ethA/fabG1/inhA carriers, D 20 random.
- Excluded: the 5 pilot isolates and all 100 bridge-1 isolates (seed 20261114). Overlap was checked and is 0.
- Replacements: `bridge2_replacements.csv` holds 10 pre-ordered, stratum-matched draws (A 2, B 2, C 4, D 2), drawn after the primary set.
  - A replacement is used only when an isolate fails QC on the full file.
  - The replacement taken is the next unused one in the same stratum, by `replacement_rank`. Failing primaries are processed in sample_id order.
  - A replacement that itself fails QC activates the next one. When a stratum runs out of replacements, no further replacement is made.
  - Processing failures, meaning a sample still not done after 3 attempts × 3 passes, are not replaced. They count as QC failures in G5.
- Truth: CRyPTIC v3.4.1 MUTATIONS (non-null, non-minor rows) and PREDICTIONS for ETH (catalogue WHO-UCN-GTB-PCI-2023.5).
  - Counted before the run: 163 target-gene variants and 1,524 panel coding variants.
  - Large-deletion events in the 5 genes: 23 in 11 isolates (ethA 13, ethR 10).
  - CRyPTIC ETH catalogue calls: R 49, U 37, S 14.

## Pipeline

`run_batch.py` tg-v2.1-A47 with the A47 rules:

- depth cap 60×;
- genome-order check, with whole-file mode if a run is ordered;
- full-file retry trigger, carried from the bridge-1 caller and fixed in A47, not written in A46: the capped data give genome ≥5× breadth < 0.95 or median target depth < 30×;
- QC exclusion only after the full file (rule below);
- FRS ≥ 0.75 (the trained feature convention, `features/matrix.py:passes_allele_frequency`), plus ≥ 5 supporting reads as a QC guard, for SNPs and indels;
- large deletions: read-resolved breakpoints give explicit tokens clipped to each gene+promoter window, plus `del_<coding fraction>` when the fraction is ≥ 0.5; unresolved depth calls give `del_<coding fraction>` only;
- pairing-fallback log flag;
- report-only mixed-site count;
- lineage from the same VCF.

QC pass, on the final (full-file if retried) data, requires all three:
- Q1 genome ≥5× breadth ≥ 0.90;
- Q2 ≥5× breadth across the 65 target regions ≥ 0.98, with positions inside a called large deletion (depth run or read-resolved extent) counted as explained;
- Q3 genome median depth ≥ 15×.

## Analysis set

QC-passing isolates: QC-passing primaries plus QC-passing activated replacements.

## Gates (all must hold)

- G1 overall variant agreement ≥ 99% over ≥ 300 compared variants.
  - Compared set, matching rules and exclusions are the same as bridge 1: the 5 target genes (coding plus promoter windows) and the coding regions of 23 panel genes.
  - CRyPTIC large deletions are excluded here and tested in G4. Our calls at CRyPTIC null or minor positions are excluded and counted.
  - Indels match exactly, or by gene, type and length with a position within 10 nt.
- G2 5-gene variant agreement ≥ 98%. Same rule as G1, restricted to ethA, ethR, fabG1, inhA and mshA.
- G3 ETH Stage-1 call agreement ≥ 99% of the analysis set.
  - Both calls come from the locked scorer bundle (`/workspace/tg/scorer/studyh_scorer`, `scripts/score_external.py`, column `stage1`, values R / rule_negative).
  - Our call: the scorer run on our `scorer_input_long.tsv`. Reference call: the same scorer run on CRyPTIC's own MUTATIONS rows for the 5 genes, with their FRS, null and minor flags.
  - Agreement is R vs non-R.
  - Why not CRyPTIC's catalogue prediction: the locked Stage-1 rule does not set R on an ethA gene deletion, while CRyPTIC's catalogue does. Scoring CRyPTIC's own genotypes already disagrees with its catalogue on 2 of the 100 bridge-2 isolates (ERR4813309, ERR5917684; both large ethA/ethR deletions). A catalogue-based G3 would therefore fail at 98% even with perfect genotyping. That check was run before any bridge-2 read was downloaded, on CRyPTIC genotype tables only.
  - The agreement of our Stage-1 calls with CRyPTIC's catalogue prediction (R vs non-R; U and S = non-R) is reported, not gated.
  - No proxy rule is used. If the scorer cannot be run, the gate is BLOCKED, not PASS, and the external run stays locked.
  - Every analysis-set isolate must receive a Stage-1 call.
- G4 large-deletion recall 100%.
  - Every CRyPTIC large deletion (`del_x`, or a deletion ≥ 50 bp) in any of the 5 target genes, in the analysis set, must be detected.
  - Detected means our large-deletion rule fires in the same gene, or we call a deletion indel ≥ 50 bp in that gene.
- G5 ≥ 98% of sampled runs pass QC after any full-file retry. Sampled runs are the primaries plus all activated replacements.

PASS = G1 and G2 and G3 and G4 and G5.

## Reported but not gated

- full-file retries;
- whole-file (genome-ordered) runs;
- pairing fallbacks;
- mixed-site counts (0.15 ≤ FRS ≤ 0.85, DP ≥ 10; report-only, no exclusion);
- our large deletions without a CRyPTIC counterpart;
- per-isolate discordances;
- Stage-1 vs CRyPTIC catalogue prediction, with the rule-difference isolates listed.

## One-shot rule

Bridge 2 is run once. If VERDICT = FAIL, Study H becomes exploratory and there is no further pipeline iteration for confirmatory claims. Thresholds, parameters and the replacement list are not changed after any bridge-2 data are seen. A BLOCKED verdict, where the scorer is unavailable, is not a FAIL. It is resolved only by making the locked scorer runnable, with no pipeline change.
