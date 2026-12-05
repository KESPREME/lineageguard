# AMR active learning redesign

A redesign of active learning for antimicrobial-resistance (AMR) phenotype prediction under lineage shift, built on the public Yu et al. 2025 deposit. Status: plan v7 locked and run, claims A and B not tested. No positive novel result.

## Layout

| Path | Contents |
|---|---|
| `PLAN_v1.md` to `PLAN_v5.md`, `PLAN_v5.1.md` | Early plans. v5.1 is locked. |
| `PLAN_v6.0.md`, `PLAN_v6.0.lock` | Plan v6.0 (AMRFinderPlus features), locked |
| `v7/` | Plan v7 drafts, lock file, LOCO run, v8 exploratory work |
| `v7/PLAN_v7.0.lock` | Lock file. The locked plan is `v7/PLAN_v7.0_DRAFT_r6_decisions.md`. |
| `v7/loco/` | Leave-one-cluster-out run, `LOCO_REPORT.md`, `S2_NOTE.md`, close-out in `next_steps/` |
| `v7/v8_dev/` | v8 prototype scripts and result summaries |
| `v7/dev_sanity/` | Dev-only sanity check, passed |
| `v6/`, `v51/`, `pilot_v5/`, `pilot_v51/` | Earlier screen results, deviations and logs |
| `lgal/` | Python package with its original history (git subtree) |
| `NEON*_CROSSCHECK.md` | Cross-checks of Gemini Neon critiques |
| `lit/`, `refs.bib` | Literature search scripts and logs |
| `data/` | Small ID lists and availability tables only |

## Evolution

See `../docs/AMR_AL_EVOLUTION.md` for the plan chain and the v7 design.

## Results

| Plan | Result |
|---|---|
| v5 (E. coli) | No pair passed the headroom screen |
| v5.1 | 0 of 11 screenable pairs passed. No pilot. |
| v6.0 | 1 pair passed. Stop rule needed 3. Closed null. |
| v7.0 | 5 eligible clusters, 6 required. Stop rule S2. Claims A and B not tested. |

Plan v7 descriptive cluster-level means over the primary set: dAUROC (M1 minus a1) +0.0127, dBSS (M1 minus a1) -0.0644, dBSS (M1 minus b) -0.0600. Cluster 12 amikacin drives the negative dBSS values. Full tables: `v7/loco/LOCO_REPORT.md`.

The v8 prototypes were tried after all held-out labels had been seen. They are exploratory and not novel. See `v7/v8_candidate_plan.md` and `v7/v8_route_after_neon30.md`.

## Run

```bash
cd lgal
pip install -e . pytest
pytest
```

The v7 scripts need the Yu et al. data. See `../docs/PROVENANCE.md` for the source. The per-genome tables and held-out predictions are not in this repository. Regenerate them with `v7/loco/prep_loco.py` and `v7/loco/run_loco.py`.

## Locked files

`PLAN_v5.1.md`, `PLAN_v6.0.md` and `v7/PLAN_v7.0_DRAFT_r6_decisions.md` are byte-exact. Their sha256 values are in `../docs/PROVENANCE.md`. The lgal commit hashes in some older files are the pre-rewrite hashes. The map is in `../docs/PROVENANCE.md`.
