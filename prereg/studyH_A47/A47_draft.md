# Amendment A47: Study H targeted genotyping, alignment fixes and one-shot bridge 2

Status: amendment A47. The genotyping executor revised the draft at 2026-11-15 00:25 IST. Factual corrections against the repo are recorded in `AMENDMENTS.md`. Nothing in it has been run on bridge-2 reads or on external data.

## 1. Provenance

- **Pipeline under A46.** Commit `ad6c5456`, tag `studyH-pipeline`, does not contain `run_batch.py`. The committed A46 text specifies the 60× leading-read cap and a called-variant filter of FRS ≥ 0.9. The bridge-1 caller used for that run, tg-v2.0, also required DP ≥ 3 and QUAL ≥ 20.
- **Bridge 1** (seed 20261114, 100 CRyPTIC isolates) **failed its pre-specified gate** (`BRIDGE_GATE_PRESPEC.md`, written before the run).
  - G1 per-variant: 1,593 / 1,608 = 99.07% (PASS). 0 ours-only, 15 CRyPTIC-only. In the 5 target genes: 152 / 157 = 96.8%.
  - G2 ETH prediction (proxy rule): 98 / 100 (FAIL).
  - G3 large ethA deletions: 9 / 9 (PASS).
  - Full report: `/workspace/tg/BRIDGE_GATE_REPORT.md`. The failed bridge is reported in full.
- **Two crash fixes were made to `run_batch.py` after the A46 commit**, during bridge 1 and before the gate was computed. Neither changes any call:
  - (i) when ENA R1/R2 files are out of lockstep (ERR4796270), all reads are mapped unpaired;
  - (ii) the coverage QC no longer divides by zero when a whole gene lies inside a called deletion (ERR4797044).
- **Audit of the failure** (bridge-1 files only; `audit_a46.py`):
  - The 5 target-gene misses:
    - 3 true ethA insertions at homopolymers with FRS 0.88–0.89, removed by the 0.9 filter: ERR4811339 1307_ins_c (45/51 reads); ERR4809073 1194_ins_gtg (54/61) and 869_ins_a (59/66).
    - 2 in genome-ordered FASTQs, where the read cap covered only part of the genome: ERR2184288 c-28t (51% breadth); ERR2510676 1242_del_t (77%).
  - Re-filtering the same VCFs at FRS ≥ 0.75 with ≥ 5 supporting reads:
    - overall 1,598 / 1,608 = 99.38%; 5 genes 155 / 157 = 98.73%;
    - 5 new true positives, 0 new false positives, 0 calls at CRyPTIC null or minor positions;
    - the 10 remaining misses all come from the 3 genome-ordered runs.

## 2. Blinding attestation

- No external-cohort FASTQ, assembly or phenotype label has been downloaded, opened or inspected for this amendment.
- Sealed outer labels (`*.lgseal.age2`) and the custodian bundle have not been listed, decrypted or loaded.
- External information used: accession-level ENA metadata only (file sizes, base counts, submitted format), with no phenotype.
- All bridge work uses public CRyPTIC genotype tables and reads. No phenotype table is read.
- The locked scorer bundle has no isolate phenotype table and no sealed labels (its README).

## 3. Framing

These changes restore alignment with the locked specification. They do not add analytic freedom.

- **Read sampling.** The A45/A46 plan assumed that a 60× read cap is a random subsample. Genome-ordered submissions break that assumption, so A47 detects them and uses the whole file.
- **Variant filter.** The 0.9 FRS cut-off was a pipeline default. The locked features use FRS ≥ 0.75. `scripts/studyh_freeze.py:89-91` drops null and minor rows, then calls `passes_allele_frequency` (`features/matrix.py:36-47`) with threshold 0.75. That function rejects a null row, keeps a numeric FRS only if it is ≥ 0.75, and keeps a missing FRS only when the row is not minor. The scorer sets `FRS_MIN = 0.75` at `scripts/score_external.py:50`.
- **Deletions.** A47 encodes them the way CRyPTIC's MUTATIONS table (the training data) does.
- **ETH calls.** These now come from the locked scorer instead of a proxy rule.

## 4. Rules (pipeline tg-v2.1-A47; all parameters are logged in every `genotype.json`)

- **(a) Genome-order check.** Before the capped download, fetch the first 1.5 MB of R1 and map its first 1,000 reads single-end.
  - The run is genome-ordered if consecutive mapped positions are non-decreasing in ≥ 90% of steps, or the positions span < 10% of the genome.
  - If ordered, the whole file is used with no cap (`GENOME_ORDERED`).
  - Checked on bridge-1 runs: the 3 known ordered runs span 0.05–0.06% of the genome; 5 normal runs span ≥ 99.6%.
- **(b) Full-file retry trigger.** This trigger was not written in A46. It is carried from the bridge-1 caller and is fixed here. If the capped data give genome ≥5× breadth < 0.95 or median target depth < 30×, the whole file is downloaded and the sample redone (`FULL_FILE_RETRY`). There is no retry if the capped request already covered the whole files.
- **(c) QC, decided only on the final data.** An isolate passes only if all three hold:
  - Q1 genome ≥5× breadth ≥ 0.90;
  - Q2 ≥5× breadth across the 65 target regions ≥ 0.98, counting positions inside a called large deletion (depth run, or read-resolved extent) as explained;
  - Q3 genome median depth ≥ 15×.

  Failures are excluded and listed with reasons (`QC_EXCLUDED`). A genome-wide 0.95 cut-off was rejected because normal isolates at more than 120× sit at 0.948 (lineage deletions and low-complexity regions). It measures the genome, not whether the target loci can be scored. Q2 measures the scored loci directly.
- **(d) Variant filter.** FRS ≥ 0.75, the trained convention (section 3), for SNPs and indels. A ≥ 5 supporting-read floor is added as a QC guard on top of that convention, together with DP ≥ 3 and QUAL ≥ 20.
- **(e) Pairing-fallback flag.** Each use writes `PAIRING_FALLBACK` to `batch.log` and sets `pairing_fallback` in `genotype.json`.
- **(f) Mixed sites (report-only).** A per-isolate genome-wide count of sites with 0.15 ≤ FRS ≤ 0.85 at DP ≥ 10. It is a flag for sensitivity tables only: not an exclusion and not a free parameter.
- **(g) Lineage.** The Coll 2014 barcode is called from the same VCF under the same filter.
- **(h) ETH calls come only from the locked scorer bundle** (`scripts/score_external.py`; Stage-1 column `stage1`, values R / rule_negative; frozen model f8509247, τ = −0.22517993338392062). No proxy rule. If the scorer cannot run, the bridge gate is BLOCKED, not PASS.
- **Large-deletion encoding** (repo grammar confirmed in `score_external.py`):
  - `del_<fraction>` on ethA sets the LoF feature but not Stage-1.
  - An explicit token with a non-positive coordinate is an ethA upstream indel (promoter feature).
  - A coding indel whose length is not a multiple of 3 is a frameshift: on ethA it sets LoF and Stage-1 R.
  - Because frame decides Stage-1, no explicit token is ever synthesised from approximate depth breakpoints.
  - **Read-resolved deletions.** Each depth-called deletion (≥ 50 bp at depth ≤ 1, genome median ≥ 15×) is checked for exact breakpoints from reads in the target BAM: a CIGAR deletion ≥ 50 bp, or split reads whose two pieces flank the gap (same strand, MAPQ ≥ 20; microhomology resolved; ≤ 5 untemplated junction bases allowed). The deletion is resolved when ≥ 3 reads support the same left-normalised breakpoints. It is then encoded the way CRyPTIC MUTATIONS encodes large deletions:
    - one explicit gumpy-style token per target gene, clipped to that gene's gene-plus-promoter window;
    - plus `del_<coding fraction>` when the fraction is ≥ 0.5. In CRyPTIC v3.4.1 the 355 non-null, non-minor `del_x` rows are all in ethA (80) or ethR (275). fabG1, inhA and mshA have none. Each of those 355 rows sits beside an explicit indel token in the same gene. The lowest such fraction is `del_0.52`, not 0.527.
  - **Unresolved deletions** are emitted as `del_<coding fraction>` only. An unresolved deletion with no coding overlap is reported and not emitted.
  - **Check on bridge-1 (dev).** All 11 depth-called large-deletion events in 9 isolates were resolved, with 15–54 supporting reads.
    - The 5 coding or short upstream tokens match CRyPTIC exactly: 664_del (351 bp), −33_del (157), 780_del (169), 901_del (164), 867_del (68). ERR4810974's 53_del (1,418) also matches.
    - The ethA −38 tokens that are clipped at the promoter edge are 1 bp longer than CRyPTIC's (926 vs 925, 612 vs 611, 905 vs 904). Their class (upstream indel) is unaffected.
- **Assemblies.** Coverage-derived `del_<fraction>`; other calls unchanged.

## 5. Bridge 2 (one-shot)

- **Selection.** 100 CRyPTIC isolates by genotype only, seed **20261115** (`select_bridge2.py` → `bridge2_manifest.csv`).
  - Strata are the same as bridge 1: A 8, B 12, C 60, D 20.
  - All 100 seed-20261114 isolates and the 5 pilot isolates are excluded.
  - 10 pre-ordered, stratum-matched replacements (A 2, B 2, C 4, D 2) are used only for isolates that fail QC on the full file.
- **Gate** (`BRIDGE2_GATE_PRESPEC.md`, `bridge2_gate.py`). It passes only if G1–G5 all hold, on QC-passing isolates:
  - G1: overall variant agreement ≥ 99% over ≥ 300 sites;
  - G2: 5-gene agreement ≥ 98%;
  - G3: Stage-1 agreement ≥ 99%, locked scorer on our calls versus the same scorer on CRyPTIC genotypes. The catalogue comparison is report-only;
  - G4: 100% large-deletion recall in the 5 genes;
  - G5: ≥ 98% of sampled runs passing QC after any full-file retry.
- **G3 was revised after the bridge-2 sample was fixed.** The 100 isolates and the 10 replacements were already drawn by seed 20261115. G3 was then changed after scoring those isolates' CRyPTIC genotype truth tables. Those tables have no phenotype column. The scores were taken before any bridge-2 read was downloaded.
- **G3 reference.** It is the locked scorer run on CRyPTIC's own genotypes, not CRyPTIC's catalogue prediction.
  - The locked Stage-1 rule does not set R on an ethA gene deletion, while the catalogue does. Scoring CRyPTIC's own genotypes disagrees with the catalogue on 2 of 100 isolates in bridge 1 (ERR3287781, ERR4822406) and 2 of 100 in bridge 2 (ERR4813309, ERR5917684). All 4 have large ethA plus ethR deletions with `del_x`.
  - A catalogue-based G3 would fail at 98% with perfect genotyping. The bridge-2 count was computed from CRyPTIC genotype tables before any bridge-2 read was downloaded.
  - Agreement with the catalogue is reported, not gated.
- **Stopping rule.** If bridge 2 fails, Study H becomes exploratory, with no further pipeline iteration for confirmatory claims. The external run starts only after A47 is committed and bridge 2 passes.

## 6. Pre-specification dev check on bridge 1 (already failed; unblinded CRyPTIC dev data)

This is not evidence for the A47 pipeline. The rules were developed on these same data, so the numbers are in-sample and optimistic. Bridge 2 is the test.

- **Data used.** Full-file data for the 6 runs that rule (a) or (b) sends to the whole file (ERR2184288, ERR2184543, ERR2510676, ERR3287511, ERR4811813, ERR4812065). These were downloaded on 2026-11-14/15 for this check. The stored capped data were used for the other 94. All were re-genotyped with tg-v2.1-A47.
- **Distributions (100 isolates):**

| Measure | Min | 5th pct | Median | Max |
|---|---|---|---|---|
| Genome ≥5× breadth | 0.932 | 0.970 | 0.990 | 0.998 |
| Target-region ≥5× breadth | 0.976 | 0.989 | 1.000 | 1.000 |
| Genome median depth | 23× | 42× | 60× | 135× |

- **QC failures:**
  - Q1: 0; Q2: 1 (ERR4812065, a 23× run; target breadth 0.976); Q3: 0; combined: 1.
  - The old 0.95 / 30× rule would fail 3: ERR4811813 (0.948 at 135×), ERR3287511 (0.948 at 127×) and ERR4812065.
  - Projected G5: 99%.
- **Concordance:**
  - Across all 100 isolates: overall 1,608 / 1,608 and 5 genes 157 / 157, with no discordance.
  - On the 99 QC-passing isolates: 1,596 / 1,596 overall and 156 / 156 in the 5 genes.
  - Large deletions: 12 / 12.
- **Locked scorer:**
  - Stage-1 on our genotypes agrees with Stage-1 on CRyPTIC's genotypes for 100 / 100 isolates (99 / 99 QC-passing). The Stage-1 variant lists are identical.
  - Against CRyPTIC's catalogue prediction: 98 / 100, and 97 / 99 QC-passing. The 2 differences, ERR3287781 and ERR4822406, are the rule difference above: the tokens are the same as CRyPTIC's, and CRyPTIC's own genotypes score rule_negative.
- **Environment note.** The scorer ran in a separate venv on Python 3.14.10. That venv's direct pins included pyarrow 26.0.1. The earlier bundle `requirements.txt` omitted pyarrow. This commit records the pin list, including `pyarrow==26.0.1`, in `prereg/studyH_scorer_requirements.txt`.

## 7. Reporting

- The failed bridge 1 is reported in full.
- The primary analysis stays as frozen in A45. H1, H2 and H3, τ = −0.22517993338392062, and the pass criteria in plan §5 are unchanged. The external set remains reads plus the 5 BV-BRC assemblies.
- Pre-specified sensitivity tables:
  - reads-only;
  - by cohort;
  - by lineage;
  - by mixed-site flag;
  - QC-excluded isolates listed, with reasons.
- Predictive association is not described as causation. No clinical-validation claim is made without an independent clinical evaluation.

## 8. Resource estimates (from ENA metadata; no reads downloaded)

The external manifest has 1,046 isolates (1,041 by reads, 1,052 runs; 5 by assembly).

| Quantity | Value |
|---|---|
| Full FASTQ total | 842.4 GB |
| Capped total | 176.5 GB |
| Mean run size | 801 MB full, 168 MB capped |

- **Genome-ordered share.** It cannot be estimated from metadata. `submitted_format` is `FASTQ;FASTQ` for all bridge-1 runs, ordered or not, and blank for 930 of the 1,052 external runs. The order check decides at run time.
- **Retry rates.** Bridge 1 had 3 ordered runs and 2 more whole-file retries under rule (b).
- **Transfer:**
  - about 222 GB at bridge-1 rates;
  - about 284 GB at 8.5% ordered and 6% retried;
  - about 360 GB under a 20% ordered stress case.
- **Wall time** at the measured 3.36 MB/s with 4 streams:
  - about 18–20 h at bridge-1 rates;
  - about 24–28 h at the upper rates.
- **Bridge 2:** about 17–20 GB and about 2 h.

## 9. Approval record

The owner's messages are quoted here. Argon's critique was a consulted review only. Argon is not an author.

- 2026-11-14, t50u: "If it's necessary and can be done with our grok premium usage then ok". This approved the streamed external test.
- 2026-11-14 23:36 IST, t51u: "Consult with argon than see whatever is best and comes in our usage". This delegated the A47 choice after the Argon review.
