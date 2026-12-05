# Neon 15 cross-check (pilot review)

Source: `/workspace/gemini_ask/gemini_response15_neon.md`
Chat: https://gemini.google.com/app/878a97bbc8f6e033 (Neon, thinking High)
Prompt: `prompt15.txt` (written while clade_3 was still running)
Checked against: `pilot_v5/PILOT_REPORT.md`, `pilot_v5/pilot_results.json`, `pilot_v5/screen_results.json`, and `lgal/` source.

Overall: accept Neon's opening verdict. This run is a valid engineering shakedown and not a valid scientific test of LICA. Every clade_2 and "training" number Neon quoted matches the JSON exactly. Neon did not have clade_3 or the final peak RSS; those are filled in below and do not change the verdict.

## Accept

- `"training"` and `val` are values in the Yu `split` column (`clade_1` 1554, `clade_2` 837, `training` 811, `clade_3` 732, `val` 642). `data.py` treats every unique `split` value as a clade. That is a data-parsing bug. Median pool Hamming σ is 0.259–0.302 on clade_2 and 0.0032–0.0584 on `"training"`. Random on `"training"` goes from B0 0.611 ± 0.118 to B50 0.954. Do not swap in `val` blindly. Keep `"training"` only in a disclosed audit table. It must not enter a go/no-go.
- All 7 E. coli pairs fail the pre-registered within-clade oracle-gap ≥ 0.10 gate. Six are truly saturated (median augmented gap ≤ 0.039). The within-clade-only oracle is worse than zero-shot on 6 of 7 pairs (median gaps −0.039 to −0.215). The augmented oracle is the right AL ceiling. Freeze `augmented gap ≥ 0.10` as v5.1 for unseen species only. Do not retroactively qualify E. coli–cipro (aug gap 0.172).
- Catalogue proxy is inert on cipro: 0 determinant columns, 30 AMR columns. QRDR point mutations in `gyrA`/`parC` are invisible to a pangenome-annotation proxy. A qualified pilot needs real AMRFinderPlus 4.2.7 with `--organism`, plus at least one gene-mediated drug that passes the prospective screen. `U?` stays unknown, not neutral.
- clade_2 seed-level fragility is real:
  - B0 = 0.430 ± 0.163 even though no target labels have been acquired.
  - Random B50−B0 = +0.069 ± 0.220, with two negative seeds (−0.211, −0.073).
  - Margin hits −0.100 at B=10 (seed 11). TypiClust goes 0.695 → 0.239 on that same seed.
  - LICA B50 = 0.668 ± 0.115, gain +0.237 ± 0.063. Random B50 = 0.499 ± 0.111.
  - LICA−random AULC vector: −0.006, +0.445, +0.090, +0.034, −0.122 (mean +0.088, median +0.034). One seed carries the mean; the other four average −0.001; LICA loses on 2 of 5 seeds.
  - LICA−TypiClust AULC mean +0.045, inside noise.
- `"training"`: LICA AULC 0.860 vs random 0.893 (mean −0.033), LICA loses on 4 of 5 seeds. Every arm's mean B50 is 0.921–0.966.
- n_S = 1,535 on clade_2, m0 = 100, so W = 15.35. That leverage is real.
- n_test on clade_2 varies 251–309 and n_pool 521–579. n_pool + n_test is fixed at 830; the 70/30 grouped split is redrawn each seed.
- A qualified go still needs non-E. coli pairs (user OK required to fetch). Annotation wall for 2,000–4,000 genomes at the measured rates, 8-way parallel, is about 1.5–4.4 h. Agreed as a projection.
- Spend the one logged design iteration once, as a locked v5.1 bundle, before screening new species and before touching confirmatory T.

## clade_3 (Neon did not have this)

- Random gain B50−B0 = +0.117. K2 still GO on both verified clades (clade_2 +0.069, clade_3 +0.117).
- LICA−random AULC: +0.051, +0.061, −0.035, −0.041, +0.071 (mean +0.021, wins 3/5).
- LICA−TypiClust AULC mean −0.009 (slightly behind).
- B0 SD = 0.232 (values 0.649, 0.681, 0.669, 0.267, 0.222). The variance problem replicates, and is worse than clade_2.
- Peak RSS = 1.71 GiB (process-lifetime, includes clade_3). Engineering gate GO.
- Pooled AULC on the two verified clades only (dropping `"training"`): LICA 0.575, TypiClust 0.557, random 0.521, margin 0.473. Small LICA lead, still too noisy to call.

## Reject or qualify

- Unstratified LightGBM early stopping: not present. `n_estimators` is fixed at 200; no `early_stopping` argument.
- Arms not sharing test/pool indices: false. `grouped_split` runs once per (clade, seed); all five arms share that split. Round-0 committee is also shared.
- "Replace a single LightGBM with a 5–10 model bag": the committee is already 5 stratified-bootstrap LightGBMs plus one L2-logit. The new part of this advice is a per-sample weight cap, not bagging itself.
- "Variable n_test means an unstratified random test draw": only half right. The planned `grouped_split` assigns whole single-linkage clusters until ~30% of the clade is in test, with no label-prevalence constraint. A large cluster overshoots (training seed 37: n_test 470 vs n_pool 338). B0 volatility is a consequence of that design, not a hidden random-split bug. A v5.1 fix can keep cluster-blocked splits but should constrain test size and prevalence.
- L0-only feature filter: a logged pilot deviation, not a newly found bug. PLAN_v5 already says confirmatory runs refit on L0 ∪ A_r. Restore that in v5.1.
- "Peak RSS only at process exit": true of the logger, but the finished run already reports 1.71 GiB. Telemetry matters for later runs, not this verdict.
- Mechanistic claim that the frozen filter plus W=15.35 forces splits onto spurious source SNPs: plausible, not measured.
- Supervisor-strategy wording is advice, not a result.

## Decision still waiting on the user

1. Lock PLAN_v5.1 (augmented-gap gate, real AMRFinderPlus, verified genetic-cluster splits, variance/filter/weight fixes) before any new-species screen.
2. Fetch public Yu et al. 2025 K. pneumoniae and S. aureus Mendeley data (`doi:10.17632/zs2mbjv7dn.3`) and assemblies. Do not fetch without approval.
