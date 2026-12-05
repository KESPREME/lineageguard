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

- **Read sampling.** The A45/A46 plan assumed that a 60× read cap is a random subsample. Genome-ordered submissi