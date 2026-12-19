# LineageGuard-V

Evidence-gated residual scoring of *Mycobacterium tuberculosis* missense variants. The frozen primary model is `Gated_Modular_ge2`. Training uses the WHO v2 graded missense set (`N = 440`). The plan was SHA-256 locked before any WHO v3 R/S label or Eval 1B test phenotype was read. Unblinding was a single shot.

Locked plan: [`PLAN_LineageGuard_V.md`](PLAN_LineageGuard_V.md). Hash: `5b9671748c33b6bc97421d8a05dbcc132fc886050761296aac794d07eb2e64bc`. Full tables: [`UNBLINDED_RESULTS_SUMMARY.md`](UNBLINDED_RESULTS_SUMMARY.md). Every number on this page is copied from that summary, the locked plan, or the result JSONs.

These results are observational associations on public catalogues and CRyPTIC isolate tables. They are not a clinical validation and they do not support a causal claim.

## Locked result in one table

Endpoint 1A target (plan §3): AUROC `>= 0.85` and ΔAUROC `>= +0.03` vs Baseline B, on primary `code=4` strictly unseen unique pairs.

| Check | Value | Target | Result |
|---|---|---|---|
| `Gated_Modular_ge2` AUROC | 0.9590 | >= 0.85 | PASS |
| ΔAUROC vs `BB_FARM_dG1` | +0.0453 [0.0014, 0.0894], p_one=0.0215 | >= +0.03 | PASS |
| ΔAUROC vs `BB_FARM_no_dG1` | +0.1051 [0.0452, 0.1718], p_one=0.0000 | >= +0.03 | PASS |

**Endpoint 1A overall: PASS.**

Endpoint 1B target (plan §4): ETH ΔSens `>= +0.02` and ΔSpec `>= -0.015`, plus the `ethA S266R` false-rescue count in held-out L2 against Study G's `163/366`. The unblinding script applies the numeric target to **pooled** ETH.

| Model | Pooled ETH ΔSens | Pooled ETH ΔSpec | Pooled result | Held-out L2 ΔSpec | L2 `ethA S266R` FP |
|---|---|---|---|---|---|
| `Gated_Modular_ge2` | +0.0266 | -0.0124 | PASS | -0.0178 | 5/366 |
| `Gated_Modular_ge2_CG` | +0.0266 | -0.0124 | PASS | -0.0169 | 5/366 |

Held-out L2 ΔSpec for both primary modes is below the `-0.015` budget. See [Limitations](#limitations-and-scope).

## Model architecture

Stage 1 is a zero-shot structural prior (`BB_FARM_no_dG1`). Stage 2 is label-free population surveillance (`BC_Phi`). The primary model adds a gated logit residual. When `N_v` is 0 or 1, `w(N_v) = 0` and the score equals Stage 1.

```mermaid
flowchart TD
    subgraph S1["Stage 1: BB_FARM_no_dG1"]
        ESM["ESM-2 150M masked-marginal LLR<br/>esm_llr, esm_z, esm_H, esm_logp_wt, esm_H_local5"]
        AF["AlphaFold2 3D structure<br/>pLDDT, RSA, contact_8A"]
        DJ["DeJesus 2017 gene essentiality<br/>is_essential plus ess_x_esm_z, ess_x_esm_H, ess_x_RSA"]
        BIO["Biophysics<br/>blosum62, d_hydro, d_vol, d_charge"]
        ENS1["50/50 LogReg C=0.5 + LightGBM<br/>class_weight balanced, random_state 42"]
        ESM --> ENS1
        AF --> ENS1
        DJ --> ENS1
        BIO --> ENS1
    end

    subgraph S2["Stage 2: BC_Phi, label-free"]
        PHY["Phylogenetic homoplasy<br/>Cmax, rar_K5, H_norm, D_KL"]
        HET["Minor-allele heteroresistance<br/>f_minor_unmixed on N_LINEAGES == 1"]
        ENS2["Independent 50/50 LogReg + LightGBM<br/>on 5 shrunk Group Phi features"]
        PHY --> ENS2
        HET --> ENS2
    end

    CLIP["Clip p_struct and p_Phi to<br/>[epsilon, 1-epsilon], epsilon = 1e-6"]
    GATE["w of N_v = 1[N_v >= 2] * N_v / (N_v + 5)"]
    RES["ell_LGV(v) = ell_struct(v) + w(N_v) * Delta_Phi(v)"]
    CG["CladeGuard, Eval 1B only<br/>drop variant if Cmax_obs > 0.85 and N_v >= 5 and f_minor_unmixed < 0.02"]
    OUT["p_LGV(v) = sigmoid of ell_LGV(v)"]

    ENS1 --> CLIP
    ENS2 --> CLIP
    CLIP --> GATE
    GATE --> RES
    RES --> OUT
    OUT --> CG
```

Frozen combination, from plan §1.1:

\[
\ell_{\mathrm{LGV}}(v) = \ell_{\mathrm{struct}}(v) + w(N_v)\,\Delta_{\Phi}(v),
\quad
w(N_v) = \mathbf{1}[N_v \ge 2]\frac{N_v}{N_v+5},
\quad
\hat{p}_{\mathrm{LGV}}(v) = \sigma(\ell_{\mathrm{LGV}}(v))
\]

\(\Delta_{\Phi}(v)\) is the Stage 2 log-odds \(\ell_{\Phi}(v)\). Probabilities are clipped with \(\varepsilon = 10^{-6}\) before the logit. Stage 1 uses 13 anchor-free features plus 3 essentiality interactions. Stage 2 uses `Cmax`, `rar_K5`, `H_norm`, `D_KL`, and `f_minor_unmixed`. Group \(\Phi\) features are shrunk toward the class-balanced WHO v2 training midpoint with \(m_0 = 5.0\).

The secondary sensitivity ablation is `Gated_ResEns_ge2`. It is not the primary model.

## Pre-registration and data firewall

```mermaid
flowchart TD
    V2["WHO v2 training<br/>N = 440 unique missense pairs<br/>390 R, 50 S, 19 genes"]
    PA["Blind Phase A audit<br/>Blocker 1 PASS, Lock 4 PASS"]
    B2["Blocker 2 FAIL on joint Full_LGV<br/>masked N_v = 0 AUROC drop -0.0649"]
    FIX["Evidence-gated residual<br/>Gated_Modular_ge2"]
    LOCK["SHA-256 lock<br/>5b9671748c33b6bc97421d8a05dbcc132fc886050761296aac794d07eb2e64bc"]
    E1A["Eval 1A single-shot unblind<br/>WHO v3 Oct 2026 unseen code=4 / code=5"]
    E1B["Eval 1B single-shot unblind<br/>CRyPTIC LOLO L2/L3/L4<br/>ETH EMB DLM CFZ BDQ<br/>secondary LEV MXF<br/>Mann-Whitney log2 MIC"]
    SEAL["Firewall: no reads of sealed INH / RIF / L1<br/>no clade_k, no T-prime"]

    V2 --> PA --> B2 --> FIX --> LOCK
    LOCK --> E1A
    LOCK --> E1B
    SEAL -.-> E1A
    SEAL -.-> E1B
```

Phase A was fully blind to WHO v3 R/S grades and to Eval 1B phenotypes. Blocker 1 passed: `|O_4| = 18` overlapping pairs, leaving `167` strictly unseen unique `code=4` pairs; `|O_5| = 2`, leaving `37` strictly unseen unique `code=5` pairs. Blocker 2 cleared the WHO v2 STOP gate for the joint model, then failed the masked-`N_v` floor: at `N_v = 0`, joint `Full_LGV` ensemble AUROC fell to `0.7764` against `BB_FARM_no_dG1` `0.8413` (`-0.0649`). The gated residual was the locked fix. After the lock, no feature, prior, hyperparameter, model family, or threshold was changed.

Eval 1B queries restrict `LINEAGE` to `lineage2`, `lineage3`, `lineage4` and `DRUG` to `ETH`, `EMB`, `DLM`, `CFZ`, `BDQ`, `LEV`, `MXF`. `INH`, `RIF`, and `L1` were not queried.

## Eval 1A — WHO v3 prospective unblinding

Training set: WHO v2 graded missense, `N = 440` unique non-`mmpL5`, non-synonymous, non-silent-start-codon `(GENE, MUTATION)` pairs across 19 genes (390 R, 50 S). Discordant R-vs-S multi-drug pairs logged: code4=0, code5=0, code45=0.

The plan states combined `code=4+5` = `204` pairs (`167 + 37`). The JSON slice `PRIMARY_code45_unseen_unique` has `n = 187`. The gap is 17 unseen `(GENE, MUTATION)` pairs that occur under both `code=4` and `code=5`; after deduplication the union is `187`.

### Primary unseen unique pairs

`Gated_Modular_ge2` on the locked primary slices:

| Slice | n | R | S | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier |
|---|---|---|---|---|---|---|---|
| `PRIMARY_code4_unseen_unique` | 167 | 121 | 46 | 0.9590 [0.9156, 0.9888] | 0.9808 | 0.9348 | 0.0608 |
| `PRIMARY_code5_unseen_unique` | 37 | 32 | 5 | 0.9000 [0.7097, 1.0000] | 0.9829 | 0.8000 | 0.1230 |
| `PRIMARY_code45_unseen_unique` | 187 | 136 | 51 | 0.9490 [0.9066, 0.9808] | 0.9773 | 0.9216 | 0.0703 |

Primary `code=4` comparison against frozen baselines:

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6522 [0.5897, 0.7222] | 0.7908 | 0.3043 | 0.1872 | 0.2256 |
| `BA_PLM` | 0.8009 [0.7244, 0.8686] | 0.9159 | 0.6957 | 0.1614 | 0.1927 |
| `BB_FARM_dG1` | 0.9138 [0.8610, 0.9603] | 0.9599 | 0.8478 | 0.1419 | 0.1009 |
| `BB_FARM_no_dG1` | 0.8539 [0.7815, 0.9139] | 0.9339 | 0.7609 | 0.1325 | 0.1643 |
| `BC_Phi` | 0.9484 [0.8969, 0.9880] | 0.9706 | 0.9130 | 0.0609 | 0.0744 |
| `Gated_Modular_ge2` | 0.9590 [0.9156, 0.9888] | 0.9808 | 0.9348 | 0.0608 | 0.0718 |
| `Gated_ResEns_ge2` | 0.9562 [0.9024, 0.9922] | 0.9739 | 0.9565 | 0.0660 | 0.0674 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.0453 | [0.0014, 0.0894] | 0.0215 | 0.0430 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.1051 | [0.0452, 0.1718] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BA_PLM | +0.1581 | [0.0891, 0.2332] | 0.0000 | 0.0000 |

On `code=4+5` (`n=187`): ΔAUROC vs `BB_FARM_dG1` `+0.0497` [0.0058, 0.0920], p_one=0.0125; vs `BB_FARM_no_dG1` `+0.0924` [0.0379, 0.1521], p_one=0.0005.

On `code=5` (`n=37`, 5 susceptible pairs): `Gated_Modular_ge2` AUROC `0.9000`; ΔAUROC vs `BB_FARM_dG1` `+0.0375` [-0.0759, 0.1894], p_one=0.3589; vs `BB_FARM_no_dG1` `-0.0125` [-0.1277, 0.1000], p_one=0.6260.

### Clustered audits

Secondary `code=4` drug-variant tables, 2,000 paired bootstrap resamples clustered by `(gene, mut)`:

| Slice | n | R | S | `Gated_Modular_ge2` AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier |
|---|---|---|---|---|---|---|---|
| `SECONDARY_code4_unseen_189rows_clustered` | 189 | 140 | 49 | 0.9548 [0.9112, 0.9859] | 0.9803 | 0.9184 | 0.0657 |
| `SECONDARY_code4_full_207rows_clustered` | 207 | 156 | 51 | 0.9568 [0.9162, 0.9878] | 0.9823 | 0.9216 | 0.0632 |

Unseen 189-row ΔAUROC vs `BB_FARM_dG1`: `+0.0503` [0.0030, 0.1035], p_one=0.0195. Full 207-row ΔAUROC vs `BB_FARM_dG1`: `+0.0449` [0.0006, 0.0943], p_one=0.0235.

### Leakage-sensitivity and gene-scope slices

`code=4` unseen unique pairs:

| Slice | n | R | S | `Gated_Modular_ge2` AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier |
|---|---|---|---|---|---|---|---|
| `SLICE_c4_WHO_only` (`SUPPORTING DATASET == 'WHO'`, non-CRyPTIC) | 52 | 6 | 46 | 0.9420 [0.8468, 1.0000] | 0.7287 | 0.9130 | 0.1159 |
| `SLICE_c4_Core23` | 129 | 121 | 8 | 0.9008 [0.7227, 1.0000] | 0.9910 | 0.8750 | 0.0512 |
| `SLICE_c4_Nv_le_3` | 49 | 46 | 3 | 1.0000 [1.0000, 1.0000] | 1.0000 | 1.0000 | 0.0701 |
| `SLICE_c4_Nv_gt_3` | 118 | 75 | 43 | 0.9709 [0.9358, 0.9967] | 0.9799 | 0.9535 | 0.0569 |

WHO-only `n=52` ΔAUROC vs `BB_FARM_dG1`: `+0.1087` [0.0000, 0.2553], p_one=0.0426; vs `BB_FARM_no_dG1`: `+0.1920` [0.0085, 0.3841], p_one=0.0210. Core-23 `n=129` ΔAUROC vs `BB_FARM_dG1`: `+0.1581` [0.0741, 0.2531], p_one=0.0000; vs `BB_FARM_no_dG1`: `+0.0496` [-0.0016, 0.1093], p_one=0.0350. On `N_v <= 3`, ΔAUROC vs `BB_FARM_no_dG1` is `+0.0000`, matching the gate identity at low `N_v`. `SLICE_c4_Nv_eq_0` has `n=2`, both resistant, so AUROC was skipped. `SLICE_c4_Emerging` has `n=38`, all susceptible, so AUROC was skipped.

## Eval 1B — CRyPTIC LOLO isolate rescue

Leave-one-lineage-out on L2/L3/L4. ΔSens and ΔSpec are changes relative to WHO v2 catalogue calls. Thresholds are the deterministic smallest \(\tau\) with training ΔSpec `>= -0.015` inside each fold. CladeGuard flagged `317 / 3,323` Eval 1B U missense variants.

### ETH co-primary, pooled

| Model | Mode | Pooled ΔSens | Pooled ΔSpec | TP resc | FP resc | PPV resc | Sens base→new | Spec base→new |
|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | +0.0340 | -0.0168 | 64 | 203 | 0.2397 | 0.8198→0.8538 | 0.9048→0.8880 |
| `BB_FARM_no_dG1` | Inductive | +0.0319 | -0.0118 | 60 | 142 | 0.2970 | 0.8198→0.8517 | 0.9048→0.8930 |
| `BC_Phi` | Unlabeled-Surveillance | +0.0229 | -0.0136 | 43 | 164 | 0.2077 | 0.8198→0.8426 | 0.9048→0.8912 |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0266 | -0.0124 | 50 | 150 | 0.2500 | 0.8198→0.8464 | 0.9048→0.8924 |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0266 | -0.0124 | 50 | 150 | 0.2500 | 0.8198→0.8464 | 0.9048→0.8924 |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0367 | -0.0159 | 69 | 192 | 0.2644 | 0.8198→0.8565 | 0.9048→0.8889 |

Pooled ETH pass/fail on the script criterion: `Gated_Modular_ge2` PASS; `Gated_Modular_ge2_CG` PASS; `BB_FARM_no_dG1` PASS; `BB_FARM_dG1` FAIL (ΔSpec `-0.0168`); `Gated_ResEns_ge2_CG` FAIL (ΔSpec `-0.0159`).

### ETH co-primary, per lineage

Primary model, held-out folds:

| Model | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `Gated_Modular_ge2` | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.949697 | +0.0334 | -0.0178 | 27 | 80 | 5/366 |
| `Gated_Modular_ge2` | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.949697 | +0.0845 | -0.0071 | 6 | 8 | 0/1 |
| `Gated_Modular_ge2` | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.956915 | +0.0170 | -0.0096 | 17 | 62 | 0/0 |
| `Gated_Modular_ge2_CG` | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.949697 | +0.0334 | -0.0169 | 27 | 76 | 5/366 |
| `Gated_Modular_ge2_CG` | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.946776 | +0.0845 | -0.0071 | 6 | 8 | 0/1 |
| `Gated_Modular_ge2_CG` | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.950464 | +0.0170 | -0.0103 | 17 | 66 | 0/0 |

`ethA S266R` L2 false rescues: `Gated_Modular_ge2` `5/366`, `Gated_Modular_ge2_CG` `5/366`, Study G `163/366`. The count is phenotypically S ETH U isolates in the fold that carry `ethA S266R` as a U missense variant and were rescued. A rescue can come from another co-carried variant. A read-only audit after the run found that 30 of the 366 L2 ETH U phenotypically S `ethA S266R` carriers also carry at least one other U missense variant. Which variant drove each of the 5 rescues was not checked.

`ethA S266R` variant features: `N_v=1132`, `Cmax_obs=0.981449`, `f_minor_obs=0.008194`, `cladeguard_flag=True`; `p_Gated_Modular_ge2=0.053677`.

### Five-drug panel, with and without CladeGuard

Pooled LOLO, primary model:

| Drug | Model | Pooled ΔSens | Pooled ΔSpec | TP resc | FP resc | PPV resc |
|---|---|---|---|---|---|---|
| ETH | `Gated_Modular_ge2` | +0.0266 | -0.0124 | 50 | 150 | 0.2500 |
| ETH | `Gated_Modular_ge2_CG` | +0.0266 | -0.0124 | 50 | 150 | 0.2500 |
| EMB | `Gated_Modular_ge2` | +0.0128 | -0.0118 | 33 | 134 | 0.1976 |
| EMB | `Gated_Modular_ge2_CG` | +0.0128 | -0.0147 | 33 | 167 | 0.1650 |
| DLM | `Gated_Modular_ge2` | +0.0644 | -0.0145 | 13 | 199 | 0.0613 |
| DLM | `Gated_Modular_ge2_CG` | +0.0644 | -0.0146 | 13 | 200 | 0.0610 |
| CFZ | `Gated_Modular_ge2` | +0.0556 | -0.0183 | 36 | 244 | 0.1286 |
| CFZ | `Gated_Modular_ge2_CG` | +0.0401 | -0.0098 | 26 | 131 | 0.1656 |
| BDQ | `Gated_Modular_ge2` | +0.1049 | -0.0193 | 17 | 265 | 0.0603 |
| BDQ | `Gated_Modular_ge2_CG` | +0.1049 | -0.0106 | 17 | 146 | 0.1043 |

Without CladeGuard, pooled ΔSpec is below `-0.015` on CFZ (`-0.0183`) and BDQ (`-0.0193`). With CladeGuard those two drugs are `-0.0098` and `-0.0106`. Secondary `{LEV, MXF}` pooled ΔSpec for `Gated_Modular_ge2` is `-0.0150` on both drugs. These drugs have no locked pass/fail target.

### Mann-Whitney log2 MIC

Group-3 U missense isolates with a MIC, split by LOLO out-of-fold predicted rescue. Source: `UKMYC_PHENOTYPES.parquet` `LOG2MIC`.

| Drug | Model | n U w/ MIC | n pred R | n pred S | median log2MIC R | median log2MIC S | MW p (two-sided) | Spearman ρ |
|---|---|---|---|---|---|---|---|---|
| ETH | `Gated_Modular_ge2` | 1417 | 200 | 1217 | +1.00 | +0.00 | 5.114e-23 | +0.5569 |
| ETH | `Gated_Modular_ge2_CG` | 1417 | 200 | 1217 | +1.00 | +0.00 | 6.347e-22 | +0.4415 |
| EMB | `Gated_Modular_ge2` | 767 | 167 | 600 | +2.00 | +0.00 | 1.126e-13 | +0.2407 |
| EMB | `Gated_Modular_ge2_CG` | 767 | 200 | 567 | +1.50 | +0.00 | 4.289e-09 | +0.2492 |
| DLM | `Gated_Modular_ge2` | 2916 | 212 | 2704 | -6.06 | -6.06 | 2.160e-07 | +0.0618 |
| DLM | `Gated_Modular_ge2_CG` | 2916 | 213 | 2703 | -6.06 | -6.06 | 7.149e-06 | +0.0656 |
| CFZ | `Gated_Modular_ge2` | 354 | 280 | 74 | -3.06 | -3.06 | 1.438e-01 | +0.2330 |
| CFZ | `Gated_Modular_ge2_CG` | 354 | 157 | 197 | -3.06 | -3.06 | 8.484e-02 | +0.1467 |
| BDQ | `Gated_Modular_ge2` | 361 | 282 | 79 | -4.06 | -4.06 | 1.146e-04 | +0.3778 |
| BDQ | `Gated_Modular_ge2_CG` | 361 | 163 | 198 | -4.06 | -4.06 | 1.213e-05 | +0.3223 |
| LEV | `Gated_Modular_ge2` | 852 | 205 | 647 | -1.00 | -1.00 | 3.750e-03 | +0.1556 |
| LEV | `Gated_Modular_ge2_CG` | 852 | 206 | 646 | -1.00 | -1.00 | 4.640e-04 | +0.1487 |
| MXF | `Gated_Modular_ge2` | 894 | 207 | 687 | -2.00 | -2.00 | 3.045e-02 | +0.1408 |
| MXF | `Gated_Modular_ge2_CG` | 894 | 208 | 686 | -2.00 | -2.00 | 5.144e-03 | +0.0732 |

CFZ Mann-Whitney on `Gated_Modular_ge2` is non-significant (`p=0.1438` as `1.438e-01`). For DLM, CFZ, BDQ, LEV and MXF the median log2MIC is identical in the predicted-R and predicted-S groups because MIC values are discrete dilutions; the rank test can still separate the distributions, and the means differ toward higher MIC for predicted R.

## Limitations and scope

- Held-out L2 ETH ΔSpec is `-0.0178` for `Gated_Modular_ge2` and `-0.0169` with CladeGuard. Both sit below the `-0.015` budget. The plan names ETH "pooled + held-out L2" as the co-primary endpoint and states the numeric target without saying pooled vs L2. The unblinding script applies the target to pooled values, where the primary model PASSes.
- CFZ Mann-Whitney log2MIC for `Gated_Modular_ge2` is non-significant (`p=0.1438`).
- Without CladeGuard, pooled CFZ ΔSpec is `-0.0183` and pooled BDQ ΔSpec is `-0.0193`.
- The plan's combined `code=4+5` count is `204`. The deduplicated unseen unique union is `187`.
- `code=5` (`n=37`, 5 S) does not show a reliable ΔAUROC gain. Emerging `code=4` (`n=38`) is single-class, so AUROC was skipped.
- `N_v <= 3` (`n=49`, 3 S) AUROC `1.0000` is a small-slice result and matches Stage 1 on that slice.
- Eval 1B uses unlabeled CRyPTIC genotypes for Group \(\Phi\). That is unlabeled-surveillance mode, not a genotype-free inductive test.
- Scope is observational catalogue and isolate-table association. No clinical decision claim. No causal claim. Sealed `INH` / `RIF` / `L1` labels were not opened.

## Reproducibility and integrity

Verify the locked plan before any re-run:

```bash
sha256sum lineageguard-v/PLAN_LineageGuard_V.md
```

Expected digest:

```text
5b9671748c33b6bc97421d8a05dbcc132fc886050761296aac794d07eb2e64bc
```

`PLAN_LineageGuard_V.lock` stores the same digest. The unblinding scripts assert this hash and abort on mismatch. Do not edit `PLAN_LineageGuard_V.md` or `PLAN_LineageGuard_V.lock`.

The original run recorded git tag `lineageguard-v-plan-lock` at commit `9e137e92559e4c1cb71578bc175e9e2e0057fa1a`. `eval1b_unblind.py` SHA-256 `811818bb27d92a3959b99dcaa6545f7e5d6182b7686da5e1007da9098f8967bd` ran once, exit code 0.

### Layout

| Path | Role |
|---|---|
| `PLAN_LineageGuard_V.md` | Frozen pre-unblinding protocol. Byte-exact. |
| `PLAN_LineageGuard_V.lock` | SHA-256 of the plan. |
| `PHASE_A_BLIND_AUDIT_REPORT.md` | Blind Phase A report. Halted at Blocker 2 before the gated-residual lock. |
| `UNBLINDED_RESULTS_SUMMARY.md` | Single-shot Eval 1A and Eval 1B tables. |
| `cc1_audit.py` | Early label-free phylogeny audit. |
| `cc2_who_v2_cv.py` | WHO v2 cross-validation of earlier joint models. |
| `download_pdbs.py` | AlphaFold2 PDB download for the Core-23 genes. |
| `build_phylo_and_pdb.py` | Early phylogeny and PDB feature build. |
| `compute_esm2_who_v2.py` | WHO v2 missense table and ESM-2 features. |
| `phaseA_blocker1_blind.py` | Blind WHO v3 overlap and hygiene audit. Writes `blocker1_audit.json`. |
| `phaseA_blocker2_blind.py` | Blind WHO v2 CV and masked-`N_v` stress test. Writes `blocker2_results.json`. |
| `phaseA_lock4_prep.py` | 48-gene PDB, alignment, DeJesus 2017 mapping. Writes `dejesus_48_genes.json`, `gene_offsets.json`. |
| `phaseA_gated_residual.py` | Blind WHO v2 evaluation of the gated residual. Writes `phaseA_gated_residual.json`. |
| `compute_esm2_all.py` | ESM-2 150M scoring for WHO v3 and Eval 1B U variants. |
| `eval1a_unblind.py` | Eval 1A unblinding. Writes `eval1a_unblinded_results.json`. |
| `eval1b_unblind.py` | Eval 1B unblinding. Writes `eval1b_unblinded_results.json`. |
| `eval1a_unblinded_results.json` | Eval 1A metrics. |
| `eval1b_unblinded_results.json` | Eval 1B metrics and MIC tests. |
| `blocker1_audit.json` | Blocker 1 counts and overlap pairs. |
| `blocker2_results.json` | Blocker 2 CV and masked stress-test numbers. |
| `phaseA_gated_residual.json` | Blind gated-residual WHO v2 numbers. |
| `dejesus_48_genes.json` | Frozen DeJesus 2017 calls for 48 genes. |
| `gene_offsets.json` | PDB coordinate offsets. `{"rpoB": 6}`. |
| `uniprot_pdb_map.json` | UniProt accessions, sequences, and original PDB paths. |
| `requirements.txt` | Python packages imported by the scripts. |

### Script paths and data that are not in this repository

The released scripts keep the absolute paths of the original run, under `/workspace/lineageguard/lineageguard_v/` for working files and under `/workspace/lineageguard/data_g/`, `/workspace/lineageguard/.firecrawl/`, and `/workspace/lineageguard/panel_sources/` for source tables. Point those paths at local copies before re-running. Raw catalogues, parquet tables, ESM-2 caches, and PDB files are excluded from git.

Install:

```bash
python -m venv venv
. venv/bin/activate
pip install -r lineageguard-v/requirements.txt
```

Python 3.10 or later. ESM-2 scoring loads `facebook/esm2_t30_150M_UR50D`.

Suggested rebuild order, after placing source tables and rewriting the hardcoded paths:

1. `compute_esm2_who_v2.py`
2. `phaseA_blocker1_blind.py`
3. `download_pdbs.py` or the 48-gene path in `phaseA_lock4_prep.py`
4. `phaseA_blocker2_blind.py`
5. `phaseA_gated_residual.py`
6. Lock check, then `compute_esm2_all.py`
7. `eval1a_unblind.py`, then `eval1b_unblind.py`

Do not re-tune after reading the unblinded JSONs.

### Public data sources

| Source | Used for | Fetch from |
|---|---|---|
| WHO mutation catalogue, 2nd edition | Training grades, `N = 440` missense pairs | WHO publications, https://www.who.int/publications |
| WHO mutation catalogue, 3rd edition, Web Annex (`B09961-eng.xlsx`, Oct 2026) | Eval 1A `code=4` / `code=5` unblinding | WHO publications, https://www.who.int/publications |
| CRyPTIC v3.4.1 (`MUTATIONS`, `PREDICTIONS`, `EFFECTS`, `GENOMES`, `UKMYC_PHENOTYPES`) | Label-free Group \(\Phi\), Eval 1B LOLO, log2 MIC | https://crypticproject.info/datasets/ |
| AlphaFold2 DB | Per-residue pLDDT, RSA, contacts, Cα coordinates | https://alphafold.ebi.ac.uk |
| UniProt | Canonical sequences for ESM-2 windows | https://www.uniprot.org |
| DeJesus et al. 2017, *mBio*, Table S2, as curated on Mycobrowser | `is_essential` for 48 genes | https://mycobrowser.epfl.ch |

`gene_offsets.json` records the only non-zero UniProt/AlphaFold2 offset: `rpoB` `+6`.

## Citation

Cite this repository with [`CITATION.cff`](../CITATION.cff). Author: Nipun Gupta, SRM Institute of Science and Technology, Kattankulathur.
