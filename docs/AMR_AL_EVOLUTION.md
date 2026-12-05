# AMR active-learning redesign, plans v5 to v8

```mermaid
flowchart TD
    V5["Plan v5: LICA active learning, E. coli pilot"]
    R5{"E. coli headroom screen"}
    V51["Plan v5.1 locked 26 Nov: K. pneumoniae and S. aureus, genetic clades"]
    R51{"Screen, 11 screenable pairs"}
    V6["Plan v6.0 locked 2 Dec: AMRFinderPlus features"]
    R6{"Screen, 11 pairs, 3 needed"}
    V7["Plan v7.0 locked 3 Dec: censored MIC model, leave-one-cluster-out"]
    R7{"Eligible clusters G' = 5, floor 6"}
    V8["v8 exploratory prototypes on the same 2,259 genomes"]
    N["No positive novel result"]
    V5 --> R5
    R5 -->|"no pair passes"| V51
    V51 --> R51
    R51 -->|"0 of 11 pass, no pilot"| V6
    V6 --> R6
    R6 -->|"1 of 11 pass, closed null"| V7
    V7 --> R7
    R7 -->|"rule S2, claims A and B not tested"| V8
    V8 --> N
```

Counts come from `amr-active-learning/pilot_v51/REPORT_v51.md` (0 of 11), `amr-active-learning/v6/screen_v60.json` (1 pair passed, below 3) and `amr-active-learning/v7/loco/LOCO_REPORT.md` (G' = 5).

## Plan v7 leave-one-cluster-out design

```mermaid
flowchart LR
    D["2,259 K. pneumoniae genomes, 9 fastbaps clusters"]
    L["Leave one cluster out, train on the other 8"]
    I["Inner CV: 4 folds of 2 clusters"]
    M["Arms: M1, a1, b, committee a, reference c"]
    E{"Eligibility: 10 positive and 10 negative decidable rows"}
    P["Primary set: clusters eligible on all 5 vectors"]
    S2{"S2: fewer than 6 primary clusters"}
    T["Claims A and B tested with Holm"]
    DS["Descriptive tables only"]
    D --> L --> I --> M --> E --> P --> S2
    S2 -->|"no"| T
    S2 -->|"yes, observed G' = 5"| DS
```

- Claim A: M1 is not worse than binary models retrained per breakpoint, on ranking (AUROC, margin -0.02) and on Brier skill (margin -0.03).
- Claim B: M1 has a higher Brier-skill difference than point regression with bound substitution.
- M1 is a LightGBM interval-censored AFT model. a1 is a matched binary model. b is point regression on log2 MIC.
- Primary vectors: gentamicin 4 and 8, tobramycin 4 and 8, amikacin 16 mg/L.
- Source: `amr-active-learning/v7/PLAN_v7.0_DRAFT_r6_decisions.md`, the locked file.
