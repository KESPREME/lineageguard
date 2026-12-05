# lgal — LineageGuard-AL v5 pilot

Implementation of the week-1–2 source-LOCO go/no-go pilot from
`../PLAN_v5.md` section 5.1. **Pilot only**: no confirmatory target/test-clade
labels are used for anything (enforced by `tests/test_disjointness.py`).

## Method (PLAN_v5 §2.3)
LICA v5 is a single monotone-submodular facility-location objective
`F(S) = Σ_j a_j max_{i∈S∪A_r} s_ij` with node weights
`a_j = (1−γ)·ũ_j + γ·d̃_j + ε0`, where ũ is rank-normalised EPIG on 5 LightGBM
members, d̃ is rank-normalised three-state catalogue disagreement (U? → d̃=ũ,
never neutral), ε0=0.05, γ=0.50. Lazy greedy gives the per-round (1−1/e)
guarantee (Nemhauser–Wolsey–Fisher 1978).

## Modules
- `config.py`     seeds (10 confirmatory / 5 pilot), hyperparameters, gate thresholds
- `data.py`       Yu et al. (2025) E. coli loader (local pangenome+SNP cache)
- `features.py`   three sparse uint8 blocks; filters fit on L0∪A_r only
- `catalogue.py`  three-state prior R+/N/U? (pilot proxy; see note below)
- `distances.py`  pool-only core-SNP Hamming (Mash not installed; plan permits SNP)
- `committee.py`  5 bootstrap LightGBM + L2-logit; locked update W=n_S/m0
- `epig.py`       EPIG (Bickford Smith 2023) + rank normalisation
- `acquire.py`    arms + LICA facility-location lazy greedy
- `split.py`      grouped 70/30 single-linkage pool/test split
- `alloop.py`     source-LOCO mini-AL loop (B0,B1,B3,B6,LICA v5)
- `screen.py`     source-LOCO zero-shot vs within-clade oracle headroom screen
- `gates.py`      engineering / learning-curve / AL-signal go rules
- `metrics.py`    nAUPRC, AUROC, Brier, FSR, normalised AULC

## Pilot substitutions (logged, honest)
- **Catalogue / AMRFinderPlus block:** the confirmatory plan runs AMRFinderPlus
  4.2.7 on each assembly. Annotating the full pair (~26 s/genome, measured here)
  exceeds the Days-1-2 window and assemblies are not local, so the pilot derives
  the catalogue + protected AMR block from the Yu pangenome gene annotations as a
  PROXY. Chromosomal point-mutation determinants (gyrA/parC, pbp) are not in the
  accessory pangenome and are not captured by this proxy. Real AMRFinderPlus was
  run on a 15-genome benchmark (timing) and detects such mutations correctly.
- **Distances:** Mash not installed; pool-only core-SNP Hamming is used (plan §2.1
  explicitly permits this alternative).
- **Feature refit:** selector fit once per pseudo-target on L0 (source); the ≤50
  acquired labels are excluded from refit (pilot simplification; confirmatory
  refits on L0∪A_r). Test clade never enters the fit.
- **Cross-species:** only E. coli has a local pangenome+SNP cache. K. pneumoniae
  and S. aureus feature matrices live in separate Mendeley datasets not present
  locally; building them (Roary/snp-sites on thousands of assemblies) exceeds the
  pilot window. The pilot headroom screen therefore ranks E. coli drug pairs.

## Run
    ../.venv/bin/python -m pytest tests/ -q          # unit tests
    ../.venv/bin/python run_pilot.py                 # full pilot (writes ../pilot_v5/)
