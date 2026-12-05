# LineageGuard and related research work

This repository collects the tuberculosis and antimicrobial-resistance research work done for Nipun Gupta, SRM Institute of Science and Technology, Kattankulathur. It holds two projects, the research-review logs, and a placeholder for one cloud repository whose history is imported separately.

The finance work lives in a separate repository: [KESPREME/quantdesk](https://github.com/KESPREME/quantdesk).

All results are development-stage associations. No result is a clinical validation. No sealed test label was opened.

## Authors and attribution

- Repository author: Nipun Gupta, SRM Institute of Science and Technology, Kattankulathur.
- Human authors of the LineageGuard paper, as written in `lineageguard-tb/paper/ieee/LineageGuard_IEEE.tex`: Nipun Gupta, Moksh Maheshwari, A. Robert Singh.
- No AI is an author. Some internal notes carry a "Prepared by Grok Bot (research assistant)" process line. That line records who drafted the note. It is not an authorship claim.
- Locked plan files were left byte-exact, so their recorded hashes still match. See `docs/PROVENANCE.md`.
- Git author and committer on every commit in this repository is `Nipun Gupta <71698290+KESPREME@users.noreply.github.com>`.

## Projects

### LineageGuard TB (`lineageguard-tb/`)

A study of whether language-model-guided editing or machine-learning rescue of a tuberculosis drug-resistance model survives a change of lineage, on CRyPTIC data. The pre-registered headroom veto fired for Studies A and B, so neither was tested. The Study C ceiling gate G0 failed. The ethionamide rescue in Study G failed its specificity gate (pooled specificity change -0.04469213288605123). Study H bridge 2 failed gate G5 (98 of 105 runs passed QC, 98% needed), so no external test was run. An IEEE-style paper reports these results. See `lineageguard-tb/README.md`.

### AMR active learning (`amr-active-learning/`)

A redesign of an active-learning method for antimicrobial-resistance prediction under lineage shift, from plan v1 to v8. The plan v5.1 headroom screen passed 0 of 11 pairs. The plan v6.0 screen passed 1 pair and closed as a null. The locked plan v7 leave-one-cluster-out test found 5 eligible clusters where 6 were required, so stop rule S2 applied and claims A and B were not tested. The v8 prototypes are exploratory, tried after all held-out labels had been seen, and are not novel. There is no positive novel result. See `amr-active-learning/README.md`.

### Research-review logs (`research-review-logs/`)

Prompts and responses from the Gemini (Neon and Argon) critique rounds, and a novelty search script. See `research-review-logs/README.md`.

### Cloud repository (`cloud/`)

`cloud/lineageguard-amr-stage1/` holds the imported history of the LineageGuard-AMR stage 1 cloud agent work (77 commits, filtered: sealed and custodian ciphertexts removed, authors rewritten).

## Repository map

```text
README.md
docs/                    diagrams, results summary, provenance
lineageguard-tb/         TB project: protocol, stage reports, paper, scripts
amr-active-learning/     AMR plans v1 to v8, pilots, LOCO results
  lgal/                  lgal package with its own history (git subtree)
research-review-logs/    Gemini critique logs, novelty search
tools/                   md2docx.py
cloud/                   placeholder for the LineageGuard-AMR stage 1 cloud repository
```

Regenerate the file count with `git ls-files | wc -l`.

## Documentation

- `docs/TIMELINE.md`: project timeline.
- `docs/LINEAGEGUARD_PIPELINE.md`: TB stages 1 to 8, Studies E to H, genotyping bridges.
- `docs/AMR_AL_EVOLUTION.md`: plans v5 to v8 and the v7 leave-one-cluster-out design.
- `docs/RESULTS_SUMMARY.md`: result tables copied from the reports.
- `docs/PROVENANCE.md`: data sources, locked hashes, the lgal hash map, deviations.

GitHub renders the mermaid diagrams in these files.

## Status

| Project | Status | Positive result |
|---|---|---|
| LineageGuard TB | Development only. Freeze 1 not tagged. Study H exploratory. | No gate passed |
| AMR active learning | Plan v7 locked and run. Claims A and B not tested. v8 exploratory. | None |
| Cloud import (stage 1) | Complete | Not applicable |

## How to reproduce

Raw data is not in this repository. Fetch it from the sources in `docs/PROVENANCE.md`.

1. Use Python 3.10 or later. The lgal package needs `numpy`, `pandas`, `scipy`, `scikit-learn`, `lightgbm`, and `matplotlib`.
2. Install lgal and run its tests:

   ```bash
   cd amr-active-learning/lgal
   python -m venv .venv && . .venv/bin/activate
   pip install -e . pytest
   pytest
   ```

3. For the plan v7 run, place the Yu et al. data under `amr-active-learning/data/` and run `v7/loco/prep_loco.py`, then `v7/loco/run_loco.py`. Each script asserts the locked plan hash first.
4. The Study H scorer in `lineageguard-tb/studyH_scorer/` needs `requirements.txt` from that folder. The locked model files (`*.joblib`) are not included, so the scorer cannot run until you restore them.
5. The paper builds from `lineageguard-tb/paper/ieee/LineageGuard_IEEE.tex` with a LaTeX install.

Exact versions of the full environments were not recorded for every script. Treat the commands above as a starting point.

## What is excluded

- Sealed label ciphertexts, keys, and custodian files.
- Raw and large data: genome assemblies, feature matrices, VCFs, parquet tables, virtual environments.
- Third-party papers, PDFs and scraped web pages. Our own notes that cite them stay.
- Per-genome phenotype tables and held-out prediction files.

## License

No LICENSE file is included. Choose a license before you publish. The third-party material the notes cite keeps its own terms.
