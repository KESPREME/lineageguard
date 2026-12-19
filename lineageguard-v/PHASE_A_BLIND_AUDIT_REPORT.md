# LineageGuard-V — Phase A Blind Pre-Lock Audit Report (HALTED AT BLOCKER 2)

**Status:** **HALTED BEFORE LOCK & UNBLINDING** (per hard blinding & stop rules).
- **Zero WHO v3 R/S labels were read.**
- **Zero Eval 1B phenotypes (ETH/L2/L3/L4) and zero sealed outer labels (INH/RIF/L1/clade_k/T') were touched.**
- **PLAN_LineageGuard_V.md was NOT frozen and NO unblinding was run.**
- **All locked v7/v6/v5.1 files remain untouched.**

---

## Summary of the 4 Blind Checks

| Check | Status | Key Verified Result |
|---|---|---|
| **Blocker 1** (WHO v3 Overlap & Hygiene, Blind) | **PASS** | `|O_4| = 18` overlapping pairs (167 strictly unseen unique pairs / 189 rows in `code=4`; 129 Core-23 + 38 emerging across 20 genes). `|O_5| = 2` overlapping pairs (37 unseen unique pairs / 38 rows in `code=5`; 29 Core-23 + 8 emerging across 5 genes). **0** synonymous, **0** `mmpL5`, **0** start-codon artifacts. |
| **Blocker 2** (Low-$N_v$ Fix & Masked-$N_v$ Stress Test) | **FAIL (HALT TRIGGERED)** | Normal WHO v2 LPO & LOGO CV **cleared STOP gate** (`Full_LGV` Ens LPO AUROC `0.9384`, `+0.0454` vs `BB_FARM_dG1`, `+0.0971` vs `BB_FARM_no_dG1`, Spec@80 `0.9400`; LOGO AUROC `0.8785`). **HOWEVER**, synthetic masked validation **FAILED** the `±0.01` AUROC floor: at `N_v=0`, `Full_LGV` Ens dropped to `0.7764` vs `BB_FARM_no_dG1` `0.8413` (**`-0.0649`**); at `N_v=1`, `Full_LGV` Ens dropped to `0.7779` (**`-0.0634`**). |
| **Lock 3** (Eval 1B Protocol) | **READY (Not Frozen)** | Schemas of `PREDICTIONS.parquet`, `EFFECTS.parquet`, `GENOMES.parquet`, `UKMYC_PHENOTYPES.parquet` confirmed without reading phenotypes. Exact U-only max-aggregation, CladeGuard pre-max filtering, F exclusion, and deterministic smallest-$	au$ LOLO rules ready to commit once Blocker 2 passes. |
| **Lock 4** (48-Gene PDBs, Alignment, DeJesus 2017) | **PASS** | **48/48** AlphaFold2 PDBs downloaded (`pdb_features_all48.parquet`, 21,715 residues). **207/207 (100.0%)** WHO v3 unique missense variants WT-aligned with **0 mismatches** (only `rpoB` has offset `+6`). **25/25** emerging genes present in CRyPTIC `MUTATIONS.parquet` (0 absent). **48/48** DeJesus et al. 2017 essentiality calls verified from Mycobrowser with **0 discrepancies** against Core-23. |

---

## Detailed Blocker 2 Failure Diagnosis (100% Blind, WHO v2 Only)

### 1. Recomputed Label-Free Group $Phi$ (`phylo_features_all48.parquet`)
- Computed across **17,556** missense variants in all 48 genes with `N_LINEAGES == 1` in **both** numerator and denominator of `f_minor_unmixed` and a single global unlabeled prior `f_bar_global = 0.035422` (`M = 5`).
- `ethA S266R` verified: `N_v = 1132`, `N_v_unmixed = 1115`, `n_hetero_unmixed = 9`, `Cmax = 0.9814`, `f_minor_unmixed = 0.008194`.

### 2. WHO v2 CV Results with Balanced-Midpoint Shrinkage (`m_0 = 5`, Anchor-Free `Full_LGV`)

| Split / Stress Test | Model Family | `BB_FARM_dG1` | `BB_FARM_no_dG1` | `BC_Phi` | `Full_LGV` | `Full_LGV - BB_FARM_no_dG1` |
|---|---|---:|---:|---:|---:|---:|
| **5-Fold LPO (normal)** | 50/50 Ens | 0.8929 | 0.8413 | 0.9291 | **0.9384** | **+0.0971** (Spec@80: 0.9400) |
| **5-Fold LPO (normal)** | LogReg | 0.8610 | 0.7777 | 0.9022 | **0.8953** | **+0.1176** |
| **5-Fold LPO (normal)** | LightGBM | 0.8976 | 0.8578 | 0.9306 | **0.9539** | **+0.0961** |
| **19-Gene LOGO (normal)** | 50/50 Ens | 0.7175 | 0.6461 | 0.9070 | **0.8785** | **+0.2324** (Brier: 0.1082) |
| **LPO Masked `N_v = 0`** | 50/50 Ens | 0.8929 | **0.8413** | 0.5018 | **0.7764** | **-0.0649 (FAIL)** |
| **LPO Masked `N_v = 0`** | LogReg | 0.8610 | **0.7777** | 0.5013 | **0.7615** | **-0.0162 (FAIL)** |
| **LPO Masked `N_v = 0`** | LightGBM | 0.8976 | **0.8578** | 0.5005 | **0.7804** | **-0.0774 (FAIL)** |
| **LPO Masked `N_v = 1`** | 50/50 Ens | 0.8929 | **0.8413** | 0.5033 | **0.7779** | **-0.0634 (FAIL)** |
| **LPO Masked `N_v = 1`** | LogReg | 0.8610 | **0.7777** | 0.5038 | **0.7621** | **-0.0156 (FAIL)** |
| **LPO Masked `N_v = 1`** | LightGBM | 0.8976 | **0.8578** | 0.4995 | **0.7818** | **-0.0759 (FAIL)** |

### 3. Root Cause (Verified Empirically on WHO v2)
- In joint `Full_LGV` LightGBM, **Group $Phi$ captures 66.8% of total split gain (51.3% of splits)** while biophysics (P+S) gets only 33.2% of gain, and **0/440** WHO v2 training variants have `N_v = 0`.
- Consequently, when a test variant has `N_v = 0` or `N_v = 1` and Group $Phi$ shrinks to the constant midpoint `mu_phi^bal`, over half the trees return constant leaf outputs, leaving an under-allocated biophysics sub-forest (`-0.0774` AUROC vs standalone `BB_FARM_no_dG1` LightGBM).
- Similarly, in joint L2 LogReg, fitting P+S and $Phi$ together shrinks P+S coefficients via collinearity/L2 penalty (`-0.0162` AUROC at `N_v = 0`).

### 4. Recommended Next Step (For Neon High Consultation Before Locking)
- Because feature-level shrinkage inside a single joint model cannot prevent P+S tree starvation, the clean structural fix is **modular evidence-gated fusion**: train the biophysics model (`BB_FARM_no_dG1`) and the phylogeny model (`BC_Phi`) **separately**, and combine their log-odds (or probabilities) with evidence weight `w(N_v) = N_v / (N_v + m_0)` (e.g., `logit(p_LGV) = logit(p_PS) + w(N_v) * (alpha * logit(p_Phi))`, with `alpha` fixed or CV-tuned inside each fold).
- By construction, at `N_v = 0`, `w(0) = 0` guarantees `Full_LGV == BB_FARM_no_dG1` identically (`dAUROC = 0.0000`), eliminating tree starvation completely while preserving full Group $Phi$ power at high `N_v`.

---

## Artifacts Saved (All 100% Blind)
- `/workspace/lineageguard/lineageguard_v/phaseA_blocker1_blind.py` & `blocker1_audit.json` & `who_v3_blind_meta.parquet`
- `/workspace/lineageguard/lineageguard_v/phaseA_lock4_prep.py` & `dejesus_48_genes.json` & `gene_offsets.json` & `pdb_features_all48.parquet` & 48 PDBs in `pdbs/`
- `/workspace/lineageguard/lineageguard_v/phaseA_blocker2_blind.py` & `phylo_features_all48.parquet` & `blocker2_results.json`
- `/workspace/lineageguard/lineageguard_v/PHASE_A_BLIND_AUDIT_REPORT.md`
