# LineageGuard TB

Development work on lineage-robust prediction of tuberculosis drug resistance, using CRyPTIC data. Status: development only. No sealed outer label was opened. Freeze 1 is not tagged.

## Layout

| Path | Contents |
|---|---|
| `LineageGuard_Protocol_v2.md` | Protocol v2 (draft) |
| `AMENDMENTS.md` | Amendment log, A1 onward |
| `STAGE1_REPORT.md`, `STAGE2_REPORT.md`, `results_src/STAGE3_REPORT.md` to `STAGE5_REPORT.md`, `paper/evidence/STAGE6_REPORT.md` | Stage reports |
| `STAGE2_BRIEF.md` to `STAGE5_BRIEF.md` | Briefs for the coding agent |
| `Stage1_Gap_Panel.md`, `Stage3_Gap_Panel.md`, `Stage4_Gap_Panel.md`, `Decisions_and_Stage2_Gap_Panel.md` | Gap panel reviews |
| `StudyG_Plan_v2.md`, `StudyH_Plan_v1.md`, `StudyH_TargetedGenotyping_Pilot.md` | Study plans |
| `Results_Chapter.md` (and `.docx`) | Results chapter for Studies A to C |
| `FailureAnalysis_AtoF.md`, `PostG_GapResearch.md` | Failure analysis and post-Study G research |
| `paper/` | IEEE paper (`ieee/`), facts list (`FACTS.md`), figures, evidence copies |
| `studyH_targeted/` | Targeted genotyping pipeline and bridge reports |
| `studyH_scorer/` | Locked Study H scorer code, without model files |
| `studyH_tg_runs/` | Run scripts and logs for the genotyping bridges |
| `custodian_bundle_docs/` | Custodian instructions and requirements only |
| `stage2_repo_copies/`, `stage3_repo_copies/`, `stage4_repo_copies/` | Copies of files from the cloud repository |
| `results_src/`, `results_build/`, `md2docx.py` | Inputs and scripts for building the results chapter |
| `role*.md`, `LitReview_*.md`, `Novelty_LitCheck.md`, `NewDirections_Research.md` | Research notes by review role |

## Pipeline

See `../docs/LINEAGEGUARD_PIPELINE.md`. Stages 1 to 8 run from the pipeline build to an exploratory arm comparison. Studies E to H and two genotyping bridges follow.

## Results

All numbers are in `../docs/RESULTS_SUMMARY.md` and `paper/FACTS.md`. In short:

- Study A: not tested. Median oracle gain RIF 0.001134, INH 0.002474, against delta 0.005.
- Study B: not tested. RIF 0.000896, INH 0.002646.
- Study C: gate G0 failed. Ceiling RIF 0.000682, INH 0.003584.
- Study D (EMB, k = 50): practical equivalence. Mean difference 0.000057392070197206936.
- Study G: G1 failed. Pooled sensitivity change +0.07029634734665746, specificity change -0.04469213288605123. Lineage 2 held 366 of the 413 false rescues.
- Study H bridge 2: failed gate G5 only. 98 of 105 runs passed QC.

Study E and E2 figures come from secondary summaries. Re-check them before citing.

## Data

Data is not in this repository. The sources are CRyPTIC v3.4.1, the WHO mutation catalogue, and ENA read runs. See `../docs/PROVENANCE.md`.

## Not included

Sealed label ciphertexts, keys, fold commitments, parquet tables, third-party papers, and scraped source folders. The unsent custodian request draft and the guide update letter are also left out.
