# Milestone 2 — pipeline code + unit tests pass

Date: 25 Nov 2026 (IST). Package: `/workspace/lineageguard/al_redesign/lgal/` (git-tracked).
Commit `9baa00c`. Env: box, 8 cores, 15.6 GiB RAM, no GPU, no sudo; `.venv` with
lightgbm 4.7.0, scikit-learn 1.9.1, scipy, numpy 2.5, pandas, matplotlib.

## What was built (PLAN_v5 §2–§4)
- `config.py` — 10 confirmatory seeds / 5 pilot seeds; small-leaf LightGBM defaults
  (min_child_samples 5, num_leaves 15, max_depth 5, 200 trees, lr 0.05, reg_lambda 5,
  colsample 0.5); W = n_S/m0 grid {25,50,100}; γ grid {0.25,0.50,0.75}, ε0=0.05;
  budget {0,10,20,30,40,50}, batch 10; screen/gate thresholds.
- `data.py` — Yu et al. (2025) E. coli loader; binarise SIR (drop I); keep only genomes
  with pangenome+SNP features and a label.
- `features.py` — three sparse uint8 blocks; filters fit on L0∪A_r only (never T).
- `catalogue.py` — three-state R+/N/U? (U? never neutral); pilot pangenome-annotation proxy.
- `distances.py` — pool-only core-SNP Hamming; s_ij = exp(−d/σ), σ = median pool distance.
- `committee.py` — 5 stratified-bootstrap LightGBM + L2-logit; locked W=n_S/m0 weighting;
  members fit in parallel threads (LightGBM releases the GIL).
- `epig.py` — EPIG (Bickford Smith 2023) on the 5 LightGBM members + rank normalisation.
- `acquire.py` — arms (random, margin, TypiClust-Phylo) + LICA facility-location **CELF
  lazy greedy** with the per-round (1−1/e) guarantee.
- `split.py` — grouped 70/30 single-linkage pool/test split at the 5th-percentile cutoff.
- `alloop.py` — source-LOCO mini-AL loop (B0, B1, B3, B6, LICA v5), shared round-0 model.
- `screen.py` — zero-shot vs within-clade (+augmented) oracle headroom screen.
- `gates.py` — engineering / learning-curve (K2) / AL-signal (K4) go rules.
- `metrics.py` — nAUPRC, AUROC, Brier, FSR, normalised AULC.

## Tests (6/6 pass; `lgal/tests/run_tests.py`, pytest also works)
- `test_disjointness.py` (MANDATORY leakage test): split disjoint; feature selector
  excludes T; pool-distance set excludes T; **positive control** — an injected test-id leak
  is detected. All pass.
- `test_submodularity.py`: facility-location monotone + submodular (diminishing returns) on
  toy sets; lazy greedy returns b distinct items.
- A bug was caught and fixed here: the first lazy-greedy had an inverted staleness test and
  looped forever; rewritten as CELF with version tracking. Without the test this would have
  hung the whole pilot.

## Notes / substitutions (all logged in README + PILOT_REPORT)
- Catalogue/AMR block is a pangenome-annotation proxy (assemblies not local for the full
  pair; real AMRFinderPlus run only for the 15-genome timing benchmark).
- Mash not installed → pool-only core-SNP Hamming (plan §2.1 permits this).
- Feature selector fit on L0 once per pseudo-target (acquired ≤50 excluded from refit).
