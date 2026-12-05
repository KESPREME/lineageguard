# LineageGuard and related research work

This repository collects the research work done for Nipun Gupta, SRM Institute of Science and Technology, Kattankulathur. It holds three projects, the research-review logs, and placeholders for two cloud repositories whose history is imported separately.

All results are development-stage associations. No result is a clinical validation. No sealed test label was opened.

## Authors and attribution

- Repository author: Nipun Gupta, SRM Institute of Science and Technology, Kattankulathur.
- Human authors of the LineageGuard paper, as written in `lineageguard-tb/paper/ieee/LineageGuard_IEEE.tex`: Nipun Gupta, Moksh Maheshwari, A. Robert Singh.
- No AI is an author. Some internal notes carry a "Prepared by Grok Bot (research assistant)" process line. That line records who drafted the note. It is not an authorship claim.
- Locked plan files were left byte-exact, so their recorded hashes still match. See `docs/PROVENANCE.md`.
- Git author email on the commits made for this repository is the placeholder `nipun.gupta@example.invalid`. Rewrite it before you publish if you want a real address.

## Projects

### LineageGuard TB (`lineageguard-tb/`)

A study of whether language-model-guided editing or machine-learning rescue of a tuberculosis drug-resistance model survives a change of lineage, on CRyPTIC data. The pre-registered headroom veto fired for Studies A and B, so neither was tested. The Study C ceiling gate G0 failed. The ethionamide rescue in Study G failed its specificity gate (pooled specificity change -0.04469213288605123). Study H bridge 2 failed gate G5 (98 of 105 runs passed QC, 98% needed), so no external test was run. An IEEE-style paper reports these results. See `lineageguard-tb/README.md`.

### AMR active learning (`amr-active-learning/`)

A redesign of an active-learning method for antimicrobial-resistance prediction under lineage shift, from plan v1 to v8. The plan v5.1 headroom screen passed 0 of 11 pairs. The plan v6.0 screen passed 1 pair and closed as a null. The locked plan v7 leave-one-cluster-out test found 5 eligible clusters where 6 were required, so stop rule S2 applied and claims A and B were not tested. The v8 prototypes are exploratory, tried after all held-out labels had been seen, and are not novel. There is no positive novel result. See `amr-active-learning/README.md`.

### Trading desk (`trading-desk/`)

A paper-only quantitative trading desk for Indian cash equities, with trading disabled. This repository holds only the Phase 0 audit files and the NIFTY 50 TRI validation notes. Phase 0 is recorded as `INCOMPLETE_BLOCKED`. Phase 1A to 1C is UNVERIFIED until the Quant Desk cloud repository is imported. See `trading-desk/README.md`.

### Research-review logs (`research-review-logs/`)

Prompts and responses from the Gemini (Neon and Argon) critique rounds, and a novelty search script. See `research-review-logs/README.md`.

### Cloud repositories (`cloud/`)

`cloud/lineageguard-amr-stage1/` and `cloud/quant-desk/` are placeholders. Their history is imported separately.

## Repository map

```text
README.md
docs/                    diagrams, results summary, provenance
lineageguard-tb/         TB project: protocol, stage reports, paper, scripts
amr-active-learning/     AMR plans v1 to v8, pilots, LOCO results
  lgal/                  lgal package with its own history (git subtree)
trading-desk/            Phase 0 audit files, TRI procurement notes
research-review-logs/    Gemini critique logs, novelty search
tools/                   md2docx.py
cloud/                   placeholders for two cloud repositories
```

Regenerate the file count with `git ls-files | wc -l`.

## Documentation

- `docs/TIMELINE.md`: project timeline.
- `docs/LINEAGEGUARD_PIPELINE.md`: TB stages 1 to 8, Studies E to H, genotyping bridges.
- `docs/AMR_AL_EVOLUTION.md`: plans v5 to v8 and the v7 leave-one-cluster-out design.
- `docs/TRADING_DESK_PHASES.md`: trading desk phases.
- `docs/RESULTS_SUMMARY.md`: result tables copied from the reports.
- `docs/PROVENANCE.md`: data sources, locked hashes, the lgal hash map, deviations.

GitHub renders the mermaid diagrams in these files.

## Status

| Project | Status | Positive result |
|---|---|---|
| LineageGuard TB | Development only. Freeze 1 not tagged. Study H exploratory. | No gate passed |
| AMR active learning | Plan v7 locked and run. Claims A and B not tested. v8 exploratory. | None |
| Trading desk | Phase 0 incomplete. Phase 1A to 1C UNVERIFIED. | Not applicable |
| Cloud imports | Pending | Not applicable |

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
- NSE and exchange data files, because redistribution is restricted.
- Per-genome phenotype tables and held-out prediction files.

## License

No LICENSE file is included. Choose a license before you publish. The third-party material the notes cite keeps its own terms.
