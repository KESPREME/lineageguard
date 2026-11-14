# LineageGuard-AMR

Stage 1 code for a student major project by Moksh Maheshwari and Nipun Gupta, guided by Dr. A Robert Singh.

The study asks whether a frozen, WHO-catalogue-grounded language model, restricted to attenuation edits of a source-trained penalised logistic regression, improves *Mycobacterium tuberculosis* resistance prediction on sealed held-out major lineages, beyond an equal-information deterministic editor and beyond refitting and calibration. This repository stops before that evaluation. It does not report a result on a sealed lineage, and it does not make a clinical or causal claim.

The design is the draft pre-registration in `docs/protocol/LineageGuard_Protocol_v2.md`. Decisions that the protocol leaves open (provider, budget, custodian, registry, margins, leakage option, SNP mask, Tier 2/3) stay in `config/open_decisions.yaml` at the protocol default. This code does not choose them.

## What Stage 1 runs

1. Hash the local public files and, when the network allows, compare CRyPTIC checksums with the Zenodo record `10.5281/zenodo.22128395`.
2. Build RIF and INH labels at ECOFF 0.5 mg/L and 0.1 mg/L, then de-duplicate by accession and by site plus subject.
3. Seal each held-out lineage's labels. Loading them requires a logged unseal. The Stage 1 runner does not unseal.
4. On the source side of the L4-held-out fold only, build the WHO-catalogue feature matrix and score the tier-1 arm scaffold with a stub language-model backend.

Genomic near-clone blocks are implemented and tested on synthetic VCFs. They are not computed for the cohort. Per-isolate VCFs are not in `data/raw`.

## Run

Python 3.11 or newer.

```bash
python3 -m pip install -r requirements.txt
python3 scripts/download_public.py   # CRyPTIC tables only; skips files already present
python3 scripts/write_manifest.py
python3 scripts/run_stage1.py
python3 -m pytest
```

`download_public.py` uses the public Zenodo API. It does not download per-isolate VCFs. WHO Web Annex B, the main catalogue PDF, and PDB 5UHC are not fetched by that script, because their bitstream URLs are not pinned. If those files are already in `data/raw`, `write_manifest.py` hashes them and records the gap.

Raw tables, derived matrices, sealed blobs, and the seal key are gitignored. The manifest, the Stage 1 summary, and the tests are in git.

Outputs:

- `manifests/data_manifest.json`
- `outputs/stage1/stage1_summary.json` (cohort counts, seal hashes, and DEV-ONLY pilot numbers)
- `STAGE1_REPORT.md`

## Layout

| Path | Role |
|---|---|
| `config/` | Study settings, open decisions, prompts, gene classes |
| `data_build/` | Labels, de-duplication, SNP-distance code, fold sealing |
| `features/` | Catalogue grades, consequences, BLOSUM62, 5UHC distances, matrix, pack |
| `models/` | Elastic-net logistic regression and the tier-1 arm scaffold |
| `editors/` | E1, E2, E3, the shared validator, and the stub LLM backend |
| `postprocess/` | Shared intercept refit, Platt, mean-logit correction, threshold |
| `eval/` | Brier, bootstrap, Holm, equivalence labels, custodian outer runner |
| `pilot/` | Source-only oracle headroom |
| `tests/` | Synthetic tests, including the planted-confounder case |

`eval/outer.py` refuses to score a sealed fold in Stage 1 even if a custodian flag and a commit hash are supplied.

## Study E

Study E is an ordinal MIC comparison on development lineages only. The plan is `prereg/StudyE_Plan.md`. The dev result is `prereg/StudyE_DevResult.md`.

```bash
python3 scripts/studye_run.py audit
python3 scripts/studye_run.py run EMB
```

`MXF` and `LEV` use the same command. The runner refuses to start unless the tag `studyE-plan` exists, and it does not read `data/sealed`.

## Study E2

Study E2 is the equal-information follow-up on the same development lineages. The plan is `prereg/StudyE2_Plan.md`. The dev result is `prereg/StudyE2_DevResult.md`.

```bash
python3 scripts/studye2_run.py run EMB
```

`MXF` and `LEV` use the same command. The runner refuses to start unless the tag `studyE2-plan` exists, and it does not read `data/sealed`.

## Custodian seal

`data/custodian/seal.key` was shredded on 2026-11-11 at 18:12:13 IST after the custodian reported that the eight `.age2` files decrypt. The old `.lgseal` ciphertexts remain on disk and are retired. They are not in git. The age files and the re-seal manifest are. See `data/sealed/README.md`.
