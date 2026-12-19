# LineageGuard-V — Single-Shot Locked Unblinding Results (Eval 1A + Eval 1B)

**Compiled:** 2026-12-20 (IST, UTC+5:30)  
**Plan:** `PLAN_LineageGuard_V.md`, SHA-256 `5b9671748c33b6bc97421d8a05dbcc132fc886050761296aac794d07eb2e64bc`  
**Lock file:** `PLAN_LineageGuard_V.lock` = `5b9671748c33b6bc97421d8a05dbcc132fc886050761296aac794d07eb2e64bc` (match: **YES**)  
**Git tag:** `lineageguard-v-plan-lock` -> commit `9e137e92559e4c1cb71578bc175e9e2e0057fa1a` ("Freeze PLAN_LineageGuard_V.md (SHA-256 locked before unblinding)", 2026-12-20 00:30:40 IST). `git diff lineageguard-v-plan-lock -- PLAN_LineageGuard_V.md PLAN_LineageGuard_V.lock` is empty.  
**Frozen primary model:** `Gated_Modular_ge2`. **Secondary sensitivity ablation:** `Gated_ResEns_ge2`.  
**Sources:** `eval1a_unblinded_results.json`, `eval1b_unblinded_results.json`, `eval1b_unblind_run.log`. Every number below is copied from these files; nothing was re-tuned or re-run after unblinding.

---

## 0. Execution & Integrity Record

- Eval 1B ESM-2 150M scoring (`compute_esm2_all.py eval1b 3`, PID 317715) was **not restarted**. It finished on its own at about 01:26 IST: 15/15 genes, `[eval1b] Saved 3323 rows to .../eval1b_u_vars_esm2_feats.parquet`, sanity check vs WHO v2 overlap (2 pairs) `max_abs_diff = 1.44e-07`, 100% WT alignment.
- Output file name is `eval1b_u_vars_esm2_feats.parquet` (the name `compute_esm2_all.py` writes and `eval1b_unblind.py` reads). Checked: 3,323 rows x 8 columns, 15 genes, 0 duplicate `(GENE, MUTATION)`, 0 NaN.
- Plan hash re-verified before and after the Eval 1B run: `5b9671748c33b6bc97421d8a05dbcc132fc886050761296aac794d07eb2e64bc`.
- `eval1b_unblind.py` (SHA-256 `811818bb27d92a3959b99dcaa6545f7e5d6182b7686da5e1007da9098f8967bd`) ran **once**, exit code 0, log in `eval1b_unblind_run.log`. No edits to the plan, the script, or the results.
- **Firewall:** both Eval 1B queries restrict `g.LINEAGE IN ('lineage2','lineage3','lineage4')` and `p.DRUG IN ('ETH','EMB','DLM','CFZ','BDQ','LEV','MXF')`. The results JSON contains only drugs `ETH, EMB, DLM, CFZ, BDQ, LEV, MXF` and only lineages lineage2/3/4. `INH`, `RIF` and `L1` were not queried. (The gene `inhA` appears among the 3,323 scored U missense variants. In `EFFECTS.parquet` it is catalogued under both INH and ETH. It entered the scoring set only through the query restricted to U isolates of the 7 allowed drugs in L2/L3/L4, and no INH phenotype was read.)

---

## 1. Eval 1A — WHO v3 (Oct 2026) Prospective Unblinding

Endpoint 1A target (plan §3): AUROC >= 0.85 AND ΔAUROC >= +0.03 vs Baseline B, on the primary `code=4` strictly unseen unique pairs.

| Check | Value | Target | Result |
|---|---|---|---|
| `Gated_Modular_ge2` AUROC | 0.9590 | >= 0.85 | PASS |
| ΔAUROC vs `BB_FARM_dG1` | +0.0453 [0.0014, 0.0894], p_one=0.0215 | >= +0.03 | PASS |
| ΔAUROC vs `BB_FARM_no_dG1` | +0.1051 [0.0452, 0.1718], p_one=0.0000 | >= +0.03 | PASS |

**Endpoint 1A overall: PASS.**

Discordant R-vs-S multi-drug pairs logged: code4=0, code5=0, code45=0.

**Count note:** the plan states combined `code=4+5` = 204 pairs (167 + 37). The JSON slice `PRIMARY_code45_unseen_unique` has n = 187. The gap is 17 unseen `(GENE, MUTATION)` pairs that occur under both code=4 and code=5; after deduplication on `(GENE, MUTATION)` the union is 187. Verified directly on `eval1a_predictions.parquet`.

### PRIMARY_code4_unseen_unique (n=167, R=121, S=46, clustered=False)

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
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0424 | [-0.0072, 0.0908] | 0.0450 | 0.0900 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.1022 | [0.0364, 0.1728] | 0.0020 | 0.0040 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1552 | [0.0776, 0.2356] | 0.0000 | 0.0000 |

### PRIMARY_code5_unseen_unique (n=37, R=32, S=5, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.4594 [0.3000, 0.7212] | 0.8555 | 0.0000 | 0.2283 | 0.1223 |
| `BA_PLM` | 0.8875 [0.7177, 1.0000] | 0.9817 | 0.6000 | 0.1328 | 0.0855 |
| `BB_FARM_dG1` | 0.8625 [0.6389, 1.0000] | 0.9758 | 0.6000 | 0.2150 | 0.1100 |
| `BB_FARM_no_dG1` | 0.9125 [0.7744, 1.0000] | 0.9862 | 0.8000 | 0.1327 | 0.0834 |
| `BC_Phi` | 0.7938 [0.4090, 1.0000] | 0.9522 | 0.8000 | 0.1046 | 0.0945 |
| `Gated_Modular_ge2` | 0.9000 [0.7097, 1.0000] | 0.9829 | 0.8000 | 0.1230 | 0.0752 |
| `Gated_ResEns_ge2` | 0.8875 [0.7352, 1.0000] | 0.9822 | 0.6000 | 0.1442 | 0.1008 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.0375 | [-0.0759, 0.1894] | 0.3589 | 0.7179 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | -0.0125 | [-0.1277, 0.1000] | 0.6260 | 0.8614 |
| Gated_Modular_ge2_vs_BA_PLM | +0.0125 | [-0.1024, 0.1446] | 0.4598 | 0.9197 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0250 | [-0.0645, 0.1389] | 0.3384 | 0.6767 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | -0.0250 | [-0.0833, 0.0252] | 0.8770 | 0.4016 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.0000 | [-0.0714, 0.0806] | 0.5432 | 1.0000 |

### PRIMARY_code45_unseen_unique (n=187, R=136, S=51, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6140 [0.5479, 0.6781] | 0.7757 | 0.2941 | 0.1998 | 0.2252 |
| `BA_PLM` | 0.8098 [0.7424, 0.8723] | 0.9194 | 0.6863 | 0.1587 | 0.1877 |
| `BB_FARM_dG1` | 0.8992 [0.8476, 0.9427] | 0.9563 | 0.8235 | 0.1535 | 0.1082 |
| `BB_FARM_no_dG1` | 0.8565 [0.7902, 0.9128] | 0.9351 | 0.7843 | 0.1329 | 0.1616 |
| `BC_Phi` | 0.9342 [0.8816, 0.9771] | 0.9657 | 0.9020 | 0.0692 | 0.0843 |
| `Gated_Modular_ge2` | 0.9490 [0.9066, 0.9808] | 0.9773 | 0.9216 | 0.0703 | 0.0775 |
| `Gated_ResEns_ge2` | 0.9484 [0.8980, 0.9851] | 0.9720 | 0.9412 | 0.0754 | 0.0787 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.0497 | [0.0058, 0.0920] | 0.0125 | 0.0250 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.0924 | [0.0379, 0.1521] | 0.0005 | 0.0010 |
| Gated_Modular_ge2_vs_BA_PLM | +0.1391 | [0.0728, 0.2040] | 0.0005 | 0.0010 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0492 | [0.0045, 0.0942] | 0.0185 | 0.0370 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.0918 | [0.0346, 0.1556] | 0.0010 | 0.0020 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1386 | [0.0705, 0.2092] | 0.0010 | 0.0020 |

### SECONDARY_code4_unseen_189rows_clustered (n=189, R=140, S=49, clustered=True)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6531 [0.5877, 0.7250] | 0.8046 | 0.3061 | 0.1842 | 0.2125 |
| `BA_PLM` | 0.7816 [0.6995, 0.8571] | 0.9149 | 0.6327 | 0.1683 | 0.1846 |
| `BB_FARM_dG1` | 0.9045 [0.8415, 0.9538] | 0.9592 | 0.8163 | 0.1531 | 0.1003 |
| `BB_FARM_no_dG1` | 0.8369 [0.7575, 0.9027] | 0.9325 | 0.7347 | 0.1417 | 0.1588 |
| `BC_Phi` | 0.9517 [0.9010, 0.9878] | 0.9737 | 0.9184 | 0.0564 | 0.0686 |
| `Gated_Modular_ge2` | 0.9548 [0.9112, 0.9859] | 0.9803 | 0.9184 | 0.0657 | 0.0691 |
| `Gated_ResEns_ge2` | 0.9551 [0.9054, 0.9903] | 0.9756 | 0.9388 | 0.0731 | 0.0635 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.0503 | [0.0030, 0.1035] | 0.0195 | 0.0390 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.1179 | [0.0588, 0.1880] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BA_PLM | +0.1732 | [0.1002, 0.2505] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0506 | [-0.0019, 0.1055] | 0.0280 | 0.0560 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.1182 | [0.0504, 0.1920] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1735 | [0.0942, 0.2564] | 0.0000 | 0.0000 |

### SECONDARY_code4_full_207rows_clustered (n=207, R=156, S=51, clustered=True)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6667 [0.6000, 0.7411] | 0.8211 | 0.3333 | 0.1802 | 0.2010 |
| `BA_PLM` | 0.7799 [0.7005, 0.8534] | 0.9187 | 0.5686 | 0.1693 | 0.1754 |
| `BB_FARM_dG1` | 0.9119 [0.8543, 0.9597] | 0.9645 | 0.8235 | 0.1483 | 0.0930 |
| `BB_FARM_no_dG1` | 0.8418 [0.7717, 0.9043] | 0.9373 | 0.7451 | 0.1395 | 0.1507 |
| `BC_Phi` | 0.9514 [0.9055, 0.9878] | 0.9756 | 0.9216 | 0.0565 | 0.0638 |
| `Gated_Modular_ge2` | 0.9568 [0.9162, 0.9878] | 0.9823 | 0.9216 | 0.0632 | 0.0639 |
| `Gated_ResEns_ge2` | 0.9556 [0.9084, 0.9911] | 0.9775 | 0.9412 | 0.0725 | 0.0603 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.0449 | [0.0006, 0.0943] | 0.0235 | 0.0470 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.1150 | [0.0568, 0.1776] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BA_PLM | +0.1768 | [0.1025, 0.2519] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0437 | [-0.0025, 0.0958] | 0.0315 | 0.0630 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.1139 | [0.0492, 0.1825] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1757 | [0.0966, 0.2549] | 0.0000 | 0.0000 |

### SLICE_c4_Nv_le_3 (n=49, R=46, S=3, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.5000 [0.5000, 0.5000] | 0.9388 | 0.0000 | 0.1537 | 0.0576 |
| `BA_PLM` | 0.9130 [0.8085, 0.9894] | 0.9943 | 1.0000 | 0.1262 | 0.0496 |
| `BB_FARM_dG1` | 0.8696 [0.7610, 0.9574] | 0.9915 | 1.0000 | 0.1617 | 0.0599 |
| `BB_FARM_no_dG1` | 1.0000 [1.0000, 1.0000] | 1.0000 | 1.0000 | 0.0973 | 0.0349 |
| `BC_Phi` | 0.7826 [0.4855, 0.9787] | 0.9833 | 0.6667 | 0.0627 | 0.0577 |
| `Gated_Modular_ge2` | 1.0000 [1.0000, 1.0000] | 1.0000 | 1.0000 | 0.0701 | 0.0297 |
| `Gated_ResEns_ge2` | 1.0000 [1.0000, 1.0000] | 1.0000 | 1.0000 | 0.0922 | 0.0286 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.1304 | [0.0426, 0.2390] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.0000 | [0.0000, 0.0000] | 0.9995 | 1.0000 |
| Gated_Modular_ge2_vs_BA_PLM | +0.0870 | [0.0106, 0.1915] | 0.0194 | 0.0388 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.1304 | [0.0426, 0.2390] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.0000 | [0.0000, 0.0000] | 0.9958 | 1.0000 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.0870 | [0.0106, 0.1915] | 0.0194 | 0.0388 |

### SLICE_c4_Nv_eq_0 (n=2, R=2, S=0, clustered=False)

Single class only: AUROC skipped by the script.

### SLICE_c4_Nv_gt_3 (n=118, R=75, S=43, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6628 [0.5952, 0.7375] | 0.7212 | 0.3256 | 0.2012 | 0.2953 |
| `BA_PLM` | 0.7888 [0.7053, 0.8667] | 0.8724 | 0.6744 | 0.1760 | 0.2522 |
| `BB_FARM_dG1` | 0.9166 [0.8535, 0.9653] | 0.9409 | 0.8372 | 0.1337 | 0.1179 |
| `BB_FARM_no_dG1` | 0.8481 [0.7722, 0.9166] | 0.9005 | 0.7442 | 0.1472 | 0.2180 |
| `BC_Phi` | 0.9603 [0.9119, 0.9959] | 0.9659 | 0.9302 | 0.0602 | 0.0814 |
| `Gated_Modular_ge2` | 0.9709 [0.9358, 0.9967] | 0.9799 | 0.9535 | 0.0569 | 0.0893 |
| `Gated_ResEns_ge2` | 0.9625 [0.9116, 0.9985] | 0.9641 | 0.9535 | 0.0551 | 0.0835 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.0543 | [0.0080, 0.1048] | 0.0115 | 0.0230 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.1228 | [0.0581, 0.1966] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BA_PLM | +0.1820 | [0.1015, 0.2688] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0459 | [-0.0071, 0.1022] | 0.0395 | 0.0790 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.1144 | [0.0414, 0.1962] | 0.0020 | 0.0040 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1736 | [0.0890, 0.2654] | 0.0000 | 0.0000 |

### SLICE_c4_WHO_only (n=52, R=6, S=46, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6522 [0.5918, 0.7211] | 0.1579 | 0.3043 | 0.2962 | 0.7130 |
| `BA_PLM` | 0.7428 [0.4706, 1.0000] | 0.5889 | 0.5217 | 0.2401 | 0.5893 |
| `BB_FARM_dG1` | 0.8333 [0.6462, 1.0000] | 0.5833 | 0.6739 | 0.1151 | 0.2656 |
| `BB_FARM_no_dG1` | 0.7500 [0.5046, 0.9865] | 0.5088 | 0.5217 | 0.2285 | 0.5053 |
| `BC_Phi` | 0.9130 [0.8000, 0.9864] | 0.6043 | 0.8478 | 0.1242 | 0.2309 |
| `Gated_Modular_ge2` | 0.9420 [0.8468, 1.0000] | 0.7287 | 0.9130 | 0.1159 | 0.2195 |
| `Gated_ResEns_ge2` | 0.9239 [0.8094, 0.9939] | 0.6125 | 0.9130 | 0.0931 | 0.2079 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.1087 | [0.0000, 0.2553] | 0.0426 | 0.0851 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.1920 | [0.0085, 0.3841] | 0.0210 | 0.0421 |
| Gated_Modular_ge2_vs_BA_PLM | +0.1993 | [-0.0000, 0.4354] | 0.0461 | 0.0921 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0906 | [-0.0340, 0.2448] | 0.0921 | 0.1843 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.1739 | [-0.0158, 0.3673] | 0.0356 | 0.0711 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1812 | [-0.0301, 0.4271] | 0.0621 | 0.1242 |

### SLICE_c4_Core23 (n=129, R=121, S=8, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.5000 [0.5000, 0.5000] | 0.9380 | 0.0000 | 0.1539 | 0.0583 |
| `BA_PLM` | 0.8130 [0.6806, 0.9122] | 0.9858 | 0.7500 | 0.1353 | 0.0560 |
| `BB_FARM_dG1` | 0.7428 [0.5310, 0.9153] | 0.9761 | 0.6250 | 0.1674 | 0.0641 |
| `BB_FARM_no_dG1` | 0.8512 [0.6903, 0.9735] | 0.9878 | 0.7500 | 0.1036 | 0.0474 |
| `BC_Phi` | 0.8802 [0.7881, 0.9640] | 0.9914 | 0.7500 | 0.0590 | 0.0487 |
| `Gated_Modular_ge2` | 0.9008 [0.7227, 1.0000] | 0.9910 | 0.8750 | 0.0512 | 0.0343 |
| `Gated_ResEns_ge2` | 0.8729 [0.6311, 1.0000] | 0.9844 | 0.8750 | 0.0671 | 0.0336 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.1581 | [0.0741, 0.2531] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.0496 | [-0.0016, 0.1093] | 0.0350 | 0.0700 |
| Gated_Modular_ge2_vs_BA_PLM | +0.0878 | [-0.0054, 0.1792] | 0.0330 | 0.0660 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.1302 | [0.0222, 0.2445] | 0.0120 | 0.0240 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.0217 | [-0.0914, 0.1121] | 0.3040 | 0.6080 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.0599 | [-0.0808, 0.1725] | 0.1715 | 0.3430 |

### SLICE_c4_Emerging (n=38, R=0, S=38, clustered=False)

Single class only: AUROC skipped by the script.

### SLICE_c45_WHO_only (n=56, R=6, S=50, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6500 [0.5851, 0.7130] | 0.1463 | 0.3000 | 0.2987 | 0.7203 |
| `BA_PLM` | 0.7400 [0.4711, 1.0000] | 0.5821 | 0.5200 | 0.2368 | 0.5904 |
| `BB_FARM_dG1` | 0.8267 [0.6383, 0.9934] | 0.5717 | 0.6600 | 0.1174 | 0.2734 |
| `BB_FARM_no_dG1` | 0.7500 [0.5097, 0.9750] | 0.5024 | 0.5200 | 0.2224 | 0.5082 |
| `BC_Phi` | 0.9100 [0.8046, 0.9882] | 0.5891 | 0.8400 | 0.1331 | 0.2502 |
| `Gated_Modular_ge2` | 0.9433 [0.8487, 1.0000] | 0.7245 | 0.9200 | 0.1186 | 0.2272 |
| `Gated_ResEns_ge2` | 0.9200 [0.8050, 0.9957] | 0.5971 | 0.9000 | 0.0981 | 0.2295 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.1167 | [0.0000, 0.2600] | 0.0305 | 0.0611 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.1933 | [0.0185, 0.3836] | 0.0145 | 0.0290 |
| Gated_Modular_ge2_vs_BA_PLM | +0.2033 | [0.0000, 0.4457] | 0.0381 | 0.0761 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0933 | [-0.0233, 0.2390] | 0.0721 | 0.1442 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.1700 | [-0.0003, 0.3588] | 0.0295 | 0.0591 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1800 | [-0.0252, 0.4231] | 0.0516 | 0.1032 |

### SLICE_c45_Nv_le_3 (n=61, R=58, S=3, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.4224 [0.3750, 0.4659] | 0.9436 | 0.0000 | 0.1885 | 0.0511 |
| `BA_PLM` | 0.9310 [0.8475, 0.9875] | 0.9964 | 1.0000 | 0.1231 | 0.0414 |
| `BB_FARM_dG1` | 0.8391 [0.7414, 0.9298] | 0.9914 | 1.0000 | 0.1843 | 0.0694 |
| `BB_FARM_no_dG1` | 1.0000 [1.0000, 1.0000] | 1.0000 | 1.0000 | 0.1009 | 0.0304 |
| `BC_Phi` | 0.7586 [0.3833, 0.9833] | 0.9843 | 0.6667 | 0.0598 | 0.0466 |
| `Gated_Modular_ge2` | 1.0000 [1.0000, 1.0000] | 1.0000 | 1.0000 | 0.0791 | 0.0270 |
| `Gated_ResEns_ge2` | 1.0000 [1.0000, 1.0000] | 1.0000 | 1.0000 | 0.0969 | 0.0244 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.1609 | [0.0702, 0.2586] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.0000 | [0.0000, 0.0000] | 0.9995 | 1.0000 |
| Gated_Modular_ge2_vs_BA_PLM | +0.0690 | [0.0125, 0.1525] | 0.0180 | 0.0359 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.1609 | [0.0702, 0.2586] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.0000 | [0.0000, 0.0000] | 0.9968 | 1.0000 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.0690 | [0.0125, 0.1525] | 0.0180 | 0.0359 |

### SLICE_c45_Nv_gt_3 (n=126, R=78, S=48, clustered=False)

| Model | AUROC [95% CI] | AUPRC | Spec@80%Sens | Brier | Brier (Platt) |
|---|---|---|---|---|---|
| `B0_Prior` | 0.6562 [0.5926, 0.7209] | 0.7027 | 0.3125 | 0.2053 | 0.3094 |
| `BA_PLM` | 0.7951 [0.7154, 0.8667] | 0.8700 | 0.6667 | 0.1760 | 0.2586 |
| `BB_FARM_dG1` | 0.9073 [0.8466, 0.9566] | 0.9337 | 0.8125 | 0.1386 | 0.1271 |
| `BB_FARM_no_dG1` | 0.8531 [0.7809, 0.9183] | 0.8990 | 0.7708 | 0.1483 | 0.2251 |
| `BC_Phi` | 0.9443 [0.8914, 0.9856] | 0.9577 | 0.9167 | 0.0738 | 0.1025 |
| `Gated_Modular_ge2` | 0.9615 [0.9213, 0.9930] | 0.9756 | 0.9583 | 0.0660 | 0.1019 |
| `Gated_ResEns_ge2` | 0.9538 [0.9012, 0.9948] | 0.9606 | 0.9583 | 0.0650 | 0.1050 |

| ΔAUROC comparison | Observed | 95% CI | p (one-sided) | p (two-sided) |
|---|---|---|---|---|
| Gated_Modular_ge2_vs_BB_FARM_dG1 | +0.0542 | [0.0118, 0.1032] | 0.0050 | 0.0100 |
| Gated_Modular_ge2_vs_BB_FARM_no_dG1 | +0.1084 | [0.0491, 0.1753] | 0.0000 | 0.0000 |
| Gated_Modular_ge2_vs_BA_PLM | +0.1664 | [0.0934, 0.2449] | 0.0000 | 0.0000 |
| Gated_ResEns_ge2_vs_BB_FARM_dG1 | +0.0465 | [-0.0008, 0.0997] | 0.0285 | 0.0570 |
| Gated_ResEns_ge2_vs_BB_FARM_no_dG1 | +0.1007 | [0.0353, 0.1709] | 0.0005 | 0.0010 |
| Gated_ResEns_ge2_vs_BA_PLM | +0.1587 | [0.0804, 0.2425] | 0.0000 | 0.0000 |

Platt parameters (fit on WHO v2 out-of-fold logits):

| Model | slope | intercept |
|---|---|---|
| `B0_Prior` | 0.969954 | 2.046780 |
| `BA_PLM` | 0.906068 | 1.746078 |
| `BB_FARM_dG1` | 0.925821 | 1.538607 |
| `BB_FARM_no_dG1` | 0.919936 | 1.638734 |
| `BC_Phi` | 1.234803 | 1.639757 |
| `Gated_Modular_ge2` | 1.216735 | 1.474495 |
| `Gated_ResEns_ge2` | 1.287966 | 2.003720 |

---

## 2. Eval 1B — CRyPTIC LOLO Isolate Rescue (L2/L3/L4)

Modes as labeled by `eval1b_unblind.py`: **Inductive** = `BB_FARM_dG1`, `BB_FARM_no_dG1`; **Unlabeled-Surveillance** = `BC_Phi`, `Gated_Modular_ge2`; **Unlabeled-Surveillance+CladeGuard** = `Gated_Modular_ge2_CG`, `Gated_ResEns_ge2_CG`. Thresholds are the deterministic smallest τ with training ΔSpec >= -0.015 inside each LOLO fold. ΔSens / ΔSpec are changes relative to the WHO v2 catalogue calls. `TP resc` = true-R U isolates rescued; `FP resc` = true-S U isolates rescued.

CladeGuard flagged 317 / 3,323 Eval 1B U missense variants. `ethA S266R`: N_v=1132, Cmax_obs=0.981449, f_minor_obs=0.008194, cladeguard_flag=True; variant scores p_BB_FARM_dG1=0.223218, p_BB_FARM_no_dG1=0.394312, p_BC_Phi=0.079354, p_Gated_Modular_ge2=0.053677, p_Gated_ResEns_ge2=0.035324.

### 2.1 Pooled LOLO summary, all drugs and models

| Drug | Panel | Model | Mode | Pooled ΔSens | Pooled ΔSpec | TP resc | FP resc | PPV resc | Sens base→new | Spec base→new |
|---|---|---|---|---|---|---|---|---|---|---|
| ETH | CO-PRIMARY | `BB_FARM_dG1` | Inductive | +0.0340 | -0.0168 | 64 | 203 | 0.2397 | 0.8198→0.8538 | 0.9048→0.8880 |
| ETH | CO-PRIMARY | `BB_FARM_no_dG1` | Inductive | +0.0319 | -0.0118 | 60 | 142 | 0.2970 | 0.8198→0.8517 | 0.9048→0.8930 |
| ETH | CO-PRIMARY | `BC_Phi` | Unlabeled-Surveillance | +0.0229 | -0.0136 | 43 | 164 | 0.2077 | 0.8198→0.8426 | 0.9048→0.8912 |
| ETH | CO-PRIMARY | `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0266 | -0.0124 | 50 | 150 | 0.2500 | 0.8198→0.8464 | 0.9048→0.8924 |
| ETH | CO-PRIMARY | `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0266 | -0.0124 | 50 | 150 | 0.2500 | 0.8198→0.8464 | 0.9048→0.8924 |
| ETH | CO-PRIMARY | `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0367 | -0.0159 | 69 | 192 | 0.2644 | 0.8198→0.8565 | 0.9048→0.8889 |
| EMB | PRIMARY-5 | `BB_FARM_dG1` | Inductive | +0.0387 | -0.0177 | 100 | 201 | 0.3322 | 0.8935→0.9322 | 0.8368→0.8191 |
| EMB | PRIMARY-5 | `BB_FARM_no_dG1` | Inductive | +0.0093 | -0.0103 | 24 | 117 | 0.1702 | 0.8935→0.9028 | 0.8368→0.8265 |
| EMB | PRIMARY-5 | `BC_Phi` | Unlabeled-Surveillance | +0.0112 | -0.0108 | 29 | 122 | 0.1921 | 0.8935→0.9048 | 0.8368→0.8260 |
| EMB | PRIMARY-5 | `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0128 | -0.0118 | 33 | 134 | 0.1976 | 0.8935→0.9063 | 0.8368→0.8250 |
| EMB | PRIMARY-5 | `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0128 | -0.0147 | 33 | 167 | 0.1650 | 0.8935→0.9063 | 0.8368→0.8221 |
| EMB | PRIMARY-5 | `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0116 | -0.0141 | 30 | 160 | 0.1579 | 0.8935→0.9051 | 0.8368→0.8227 |
| DLM | PRIMARY-5 | `BB_FARM_dG1` | Inductive | +0.0644 | -0.0273 | 13 | 374 | 0.0336 | 0.1089→0.1733 | 0.9988→0.9715 |
| DLM | PRIMARY-5 | `BB_FARM_no_dG1` | Inductive | +0.0644 | -0.0149 | 13 | 204 | 0.0599 | 0.1089→0.1733 | 0.9988→0.9839 |
| DLM | PRIMARY-5 | `BC_Phi` | Unlabeled-Surveillance | +0.0594 | -0.0154 | 12 | 211 | 0.0538 | 0.1089→0.1683 | 0.9988→0.9834 |
| DLM | PRIMARY-5 | `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0644 | -0.0145 | 13 | 199 | 0.0613 | 0.1089→0.1733 | 0.9988→0.9842 |
| DLM | PRIMARY-5 | `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0644 | -0.0146 | 13 | 200 | 0.0610 | 0.1089→0.1733 | 0.9988→0.9842 |
| DLM | PRIMARY-5 | `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0644 | -0.0146 | 13 | 200 | 0.0610 | 0.1089→0.1733 | 0.9988→0.9842 |
| CFZ | PRIMARY-5 | `BB_FARM_dG1` | Inductive | +0.0478 | -0.0177 | 31 | 236 | 0.1161 | 0.0880→0.1358 | 0.9923→0.9746 |
| CFZ | PRIMARY-5 | `BB_FARM_no_dG1` | Inductive | +0.0463 | -0.0194 | 30 | 258 | 0.1042 | 0.0880→0.1343 | 0.9923→0.9730 |
| CFZ | PRIMARY-5 | `BC_Phi` | Unlabeled-Surveillance | +0.0417 | -0.0166 | 27 | 221 | 0.1089 | 0.0880→0.1296 | 0.9923→0.9758 |
| CFZ | PRIMARY-5 | `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0556 | -0.0183 | 36 | 244 | 0.1286 | 0.0880→0.1435 | 0.9923→0.9740 |
| CFZ | PRIMARY-5 | `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0401 | -0.0098 | 26 | 131 | 0.1656 | 0.0880→0.1281 | 0.9923→0.9825 |
| CFZ | PRIMARY-5 | `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0401 | -0.0098 | 26 | 130 | 0.1667 | 0.0880→0.1281 | 0.9923→0.9826 |
| BDQ | PRIMARY-5 | `BB_FARM_dG1` | Inductive | +0.1111 | -0.0151 | 18 | 208 | 0.0796 | 0.2284→0.3395 | 0.9906→0.9754 |
| BDQ | PRIMARY-5 | `BB_FARM_no_dG1` | Inductive | +0.0926 | -0.0199 | 15 | 274 | 0.0519 | 0.2284→0.3210 | 0.9906→0.9707 |
| BDQ | PRIMARY-5 | `BC_Phi` | Unlabeled-Surveillance | +0.0988 | -0.0173 | 16 | 238 | 0.0630 | 0.2284→0.3272 | 0.9906→0.9733 |
| BDQ | PRIMARY-5 | `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.1049 | -0.0193 | 17 | 265 | 0.0603 | 0.2284→0.3333 | 0.9906→0.9713 |
| BDQ | PRIMARY-5 | `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.1049 | -0.0106 | 17 | 146 | 0.1043 | 0.2284→0.3333 | 0.9906→0.9799 |
| BDQ | PRIMARY-5 | `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.1049 | -0.0106 | 17 | 146 | 0.1043 | 0.2284→0.3333 | 0.9906→0.9799 |
| LEV | SECONDARY | `BB_FARM_dG1` | Inductive | +0.0133 | -0.0154 | 30 | 181 | 0.1422 | 0.8896→0.9029 | 0.9670→0.9515 |
| LEV | SECONDARY | `BB_FARM_no_dG1` | Inductive | +0.0062 | -0.0289 | 14 | 339 | 0.0397 | 0.8896→0.8958 | 0.9670→0.9380 |
| LEV | SECONDARY | `BC_Phi` | Unlabeled-Surveillance | +0.0124 | -0.0181 | 28 | 212 | 0.1167 | 0.8896→0.9020 | 0.9670→0.9489 |
| LEV | SECONDARY | `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0129 | -0.0150 | 29 | 176 | 0.1415 | 0.8896→0.9025 | 0.9670→0.9520 |
| LEV | SECONDARY | `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0129 | -0.0151 | 29 | 177 | 0.1408 | 0.8896→0.9025 | 0.9670→0.9519 |
| LEV | SECONDARY | `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0137 | -0.0156 | 31 | 183 | 0.1449 | 0.8896→0.9034 | 0.9670→0.9514 |
| MXF | SECONDARY | `BB_FARM_dG1` | Inductive | +0.0119 | -0.0155 | 22 | 188 | 0.1048 | 0.9235→0.9354 | 0.9430→0.9275 |
| MXF | SECONDARY | `BB_FARM_no_dG1` | Inductive | +0.0076 | -0.0298 | 14 | 361 | 0.0373 | 0.9235→0.9311 | 0.9430→0.9133 |
| MXF | SECONDARY | `BC_Phi` | Unlabeled-Surveillance | +0.0119 | -0.0181 | 22 | 219 | 0.0913 | 0.9235→0.9354 | 0.9430→0.9250 |
| MXF | SECONDARY | `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0136 | -0.0150 | 25 | 182 | 0.1208 | 0.9235→0.9371 | 0.9430→0.9280 |
| MXF | SECONDARY | `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0136 | -0.0151 | 25 | 183 | 0.1202 | 0.9235→0.9371 | 0.9430→0.9279 |
| MXF | SECONDARY | `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0136 | -0.0166 | 25 | 201 | 0.1106 | 0.9235→0.9371 | 0.9430→0.9265 |

### 2.2 Per-lineage (held-out fold) results

#### ETH [CO-PRIMARY]

| Model | Mode | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.920956 | +0.0594 | -0.0227 | 48 | 102 | 5/366 |
| `BB_FARM_dG1` | Inductive | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.939653 | +0.0704 | -0.0062 | 5 | 7 | 0/1 |
| `BB_FARM_dG1` | Inductive | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.939514 | +0.0110 | -0.0146 | 11 | 94 | 0/0 |
| `BB_FARM_no_dG1` | Inductive | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.919209 | +0.0594 | -0.0247 | 48 | 111 | 5/366 |
| `BB_FARM_no_dG1` | Inductive | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.922088 | +0.0704 | -0.0071 | 5 | 8 | 0/1 |
| `BB_FARM_no_dG1` | Inductive | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.946186 | +0.0070 | -0.0036 | 7 | 23 | 0/0 |
| `BC_Phi` | Unlabeled-Surveillance | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.836078 | +0.0223 | -0.0173 | 18 | 78 | 6/366 |
| `BC_Phi` | Unlabeled-Surveillance | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.840439 | +0.0704 | -0.0194 | 5 | 22 | 0/1 |
| `BC_Phi` | Unlabeled-Surveillance | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.846566 | +0.0200 | -0.0099 | 20 | 64 | 0/0 |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.949697 | +0.0334 | -0.0178 | 27 | 80 | 5/366 |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.949697 | +0.0845 | -0.0071 | 6 | 8 | 0/1 |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.956915 | +0.0170 | -0.0096 | 17 | 62 | 0/0 |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.949697 | +0.0334 | -0.0169 | 27 | 76 | 5/366 |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.946776 | +0.0845 | -0.0071 | 6 | 8 | 0/1 |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.950464 | +0.0170 | -0.0103 | 17 | 66 | 0/0 |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5305 | 808 | 4497 | 977 | 853 | 0.850216 | +0.0644 | -0.0280 | 52 | 126 | 6/366 |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1203 | 71 | 1132 | 92 | 71 | 0.889406 | +0.0986 | -0.0080 | 7 | 9 | 0/1 |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7440 | 1002 | 6438 | 613 | 493 | 0.916645 | +0.0100 | -0.0089 | 10 | 57 | 0/0 |

#### EMB [PRIMARY-5]

| Model | Mode | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | lineage2 | 5313 | 1319 | 3994 | 315 | 305 | 0.490355 | +0.0591 | -0.0381 | 78 | 152 | — |
| `BB_FARM_dG1` | Inductive | lineage3 | 1208 | 219 | 989 | 73 | 69 | 0.571481 | +0.0365 | -0.0152 | 8 | 15 | — |
| `BB_FARM_dG1` | Inductive | lineage4 | 7392 | 1045 | 6347 | 401 | 393 | 0.666628 | +0.0134 | -0.0054 | 14 | 34 | — |
| `BB_FARM_no_dG1` | Inductive | lineage2 | 5313 | 1319 | 3994 | 315 | 305 | 0.651059 | +0.0083 | -0.0220 | 11 | 88 | — |
| `BB_FARM_no_dG1` | Inductive | lineage3 | 1208 | 219 | 989 | 73 | 69 | 0.657312 | +0.0320 | -0.0162 | 7 | 16 | — |
| `BB_FARM_no_dG1` | Inductive | lineage4 | 7392 | 1045 | 6347 | 401 | 393 | 0.760920 | +0.0057 | -0.0020 | 6 | 13 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage2 | 5313 | 1319 | 3994 | 315 | 305 | 0.868961 | +0.0053 | -0.0143 | 7 | 57 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage3 | 1208 | 219 | 989 | 73 | 69 | 0.868961 | +0.0365 | -0.0121 | 8 | 12 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage4 | 7392 | 1045 | 6347 | 401 | 393 | 0.871655 | +0.0134 | -0.0084 | 14 | 53 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage2 | 5313 | 1319 | 3994 | 315 | 305 | 0.799465 | +0.0091 | -0.0063 | 12 | 25 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage3 | 1208 | 219 | 989 | 73 | 69 | 0.772105 | +0.0320 | -0.0233 | 7 | 23 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage4 | 7392 | 1045 | 6347 | 401 | 393 | 0.799552 | +0.0134 | -0.0135 | 14 | 86 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5313 | 1319 | 3994 | 315 | 305 | 0.788178 | +0.0091 | -0.0145 | 12 | 58 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1208 | 219 | 989 | 73 | 69 | 0.772105 | +0.0320 | -0.0233 | 7 | 23 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7392 | 1045 | 6347 | 401 | 393 | 0.799552 | +0.0134 | -0.0135 | 14 | 86 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5313 | 1319 | 3994 | 315 | 305 | 0.681720 | +0.0091 | -0.0148 | 12 | 59 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1208 | 219 | 989 | 73 | 69 | 0.619017 | +0.0320 | -0.0233 | 7 | 23 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7392 | 1045 | 6347 | 401 | 393 | 0.788361 | +0.0105 | -0.0123 | 11 | 78 | — |

#### DLM [PRIMARY-5]

| Model | Mode | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | lineage2 | 5299 | 99 | 5200 | 571 | 542 | 0.251418 | +0.0202 | -0.0106 | 2 | 55 | — |
| `BB_FARM_dG1` | Inductive | lineage3 | 1199 | 26 | 1173 | 246 | 228 | 0.236707 | +0.0769 | -0.0162 | 2 | 19 | — |
| `BB_FARM_dG1` | Inductive | lineage4 | 7408 | 77 | 7331 | 2201 | 2146 | 0.183560 | +0.1169 | -0.0409 | 9 | 300 | — |
| `BB_FARM_no_dG1` | Inductive | lineage2 | 5299 | 99 | 5200 | 571 | 542 | 0.604900 | +0.0202 | -0.0092 | 2 | 48 | — |
| `BB_FARM_no_dG1` | Inductive | lineage3 | 1199 | 26 | 1173 | 246 | 228 | 0.577805 | +0.1538 | -0.0119 | 4 | 14 | — |
| `BB_FARM_no_dG1` | Inductive | lineage4 | 7408 | 77 | 7331 | 2201 | 2146 | 0.549572 | +0.0909 | -0.0194 | 7 | 142 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage2 | 5299 | 99 | 5200 | 571 | 542 | 0.838887 | +0.0404 | -0.0110 | 4 | 57 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage3 | 1199 | 26 | 1173 | 246 | 228 | 0.779509 | +0.2308 | -0.0375 | 6 | 44 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage4 | 7408 | 77 | 7331 | 2201 | 2146 | 0.817161 | +0.0260 | -0.0150 | 2 | 110 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage2 | 5299 | 99 | 5200 | 571 | 542 | 0.585746 | +0.0202 | -0.0129 | 2 | 67 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage3 | 1199 | 26 | 1173 | 246 | 228 | 0.553233 | +0.1538 | -0.0222 | 4 | 26 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage4 | 7408 | 77 | 7331 | 2201 | 2146 | 0.576631 | +0.0909 | -0.0145 | 7 | 106 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5299 | 99 | 5200 | 571 | 542 | 0.485065 | +0.0303 | -0.0160 | 3 | 83 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1199 | 26 | 1173 | 246 | 228 | 0.491921 | +0.1538 | -0.0171 | 4 | 20 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7408 | 77 | 7331 | 2201 | 2146 | 0.511319 | +0.0779 | -0.0132 | 6 | 97 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5299 | 99 | 5200 | 571 | 542 | 0.419319 | +0.0202 | -0.0137 | 2 | 71 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1199 | 26 | 1173 | 246 | 228 | 0.392297 | +0.1923 | -0.0213 | 5 | 25 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7408 | 77 | 7331 | 2201 | 2146 | 0.410369 | +0.0779 | -0.0142 | 6 | 104 | — |

#### CFZ [PRIMARY-5]

| Model | Mode | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | lineage2 | 5325 | 343 | 4982 | 168 | 74 | 0.224444 | +0.0466 | -0.0044 | 16 | 22 | — |
| `BB_FARM_dG1` | Inductive | lineage3 | 1206 | 68 | 1138 | 55 | 51 | 0.106191 | +0.0441 | -0.0351 | 3 | 40 | — |
| `BB_FARM_dG1` | Inductive | lineage4 | 7446 | 237 | 7209 | 243 | 229 | 0.099116 | +0.0506 | -0.0241 | 12 | 174 | — |
| `BB_FARM_no_dG1` | Inductive | lineage2 | 5325 | 343 | 4982 | 168 | 74 | 0.445761 | +0.0379 | -0.0030 | 13 | 15 | — |
| `BB_FARM_no_dG1` | Inductive | lineage3 | 1206 | 68 | 1138 | 55 | 51 | 0.363240 | +0.0294 | -0.0281 | 2 | 32 | — |
| `BB_FARM_no_dG1` | Inductive | lineage4 | 7446 | 237 | 7209 | 243 | 229 | 0.151600 | +0.0633 | -0.0293 | 15 | 211 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage2 | 5325 | 343 | 4982 | 168 | 74 | 0.465584 | +0.0466 | -0.0062 | 16 | 31 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage3 | 1206 | 68 | 1138 | 55 | 51 | 0.268639 | +0.0441 | -0.0343 | 3 | 39 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage4 | 7446 | 237 | 7209 | 243 | 229 | 0.161264 | +0.0338 | -0.0209 | 8 | 151 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage2 | 5325 | 343 | 4982 | 168 | 74 | 0.455198 | +0.0554 | -0.0034 | 19 | 17 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage3 | 1206 | 68 | 1138 | 55 | 51 | 0.289970 | +0.0294 | -0.0281 | 2 | 32 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage4 | 7446 | 237 | 7209 | 243 | 229 | 0.056121 | +0.0633 | -0.0270 | 15 | 195 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5325 | 343 | 4982 | 168 | 74 | 0.125464 | +0.0554 | -0.0062 | 19 | 31 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1206 | 68 | 1138 | 55 | 51 | 0.125464 | +0.0441 | -0.0132 | 3 | 15 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7446 | 237 | 7209 | 243 | 229 | 0.132749 | +0.0169 | -0.0118 | 4 | 85 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5325 | 343 | 4982 | 168 | 74 | 0.113029 | +0.0554 | -0.0062 | 19 | 31 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1206 | 68 | 1138 | 55 | 51 | 0.125464 | +0.0441 | -0.0114 | 3 | 13 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7446 | 237 | 7209 | 243 | 229 | 0.113029 | +0.0169 | -0.0119 | 4 | 86 | — |

#### BDQ [PRIMARY-5]

| Model | Mode | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | lineage2 | 5302 | 77 | 5225 | 79 | 76 | 0.224444 | +0.1169 | -0.0057 | 9 | 30 | — |
| `BB_FARM_dG1` | Inductive | lineage3 | 1201 | 27 | 1174 | 56 | 52 | 0.127247 | +0.1481 | -0.0341 | 4 | 40 | — |
| `BB_FARM_dG1` | Inductive | lineage4 | 7424 | 58 | 7366 | 248 | 233 | 0.117073 | +0.0862 | -0.0187 | 5 | 138 | — |
| `BB_FARM_no_dG1` | Inductive | lineage2 | 5302 | 77 | 5225 | 79 | 76 | 0.445761 | +0.0779 | -0.0042 | 6 | 22 | — |
| `BB_FARM_no_dG1` | Inductive | lineage3 | 1201 | 27 | 1174 | 56 | 52 | 0.363240 | +0.1481 | -0.0256 | 4 | 30 | — |
| `BB_FARM_no_dG1` | Inductive | lineage4 | 7424 | 58 | 7366 | 248 | 233 | 0.151600 | +0.0862 | -0.0301 | 5 | 222 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage2 | 5302 | 77 | 5225 | 79 | 76 | 0.493743 | +0.1039 | -0.0078 | 8 | 41 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage3 | 1201 | 27 | 1174 | 56 | 52 | 0.421614 | +0.1481 | -0.0332 | 4 | 39 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage4 | 7424 | 58 | 7366 | 248 | 233 | 0.161264 | +0.0690 | -0.0214 | 4 | 158 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage2 | 5302 | 77 | 5225 | 79 | 76 | 0.455198 | +0.1039 | -0.0054 | 8 | 28 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage3 | 1201 | 27 | 1174 | 56 | 52 | 0.302248 | +0.1481 | -0.0247 | 4 | 29 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage4 | 7424 | 58 | 7366 | 248 | 233 | 0.083289 | +0.0862 | -0.0282 | 5 | 208 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5302 | 77 | 5225 | 79 | 76 | 0.075464 | +0.1169 | -0.0080 | 9 | 42 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1201 | 27 | 1174 | 56 | 52 | 0.061757 | +0.1481 | -0.0128 | 4 | 15 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7424 | 58 | 7366 | 248 | 233 | 0.061757 | +0.0690 | -0.0121 | 4 | 89 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5302 | 77 | 5225 | 79 | 76 | 0.050897 | +0.1169 | -0.0082 | 9 | 43 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1201 | 27 | 1174 | 56 | 52 | 0.050897 | +0.1481 | -0.0128 | 4 | 15 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7424 | 58 | 7366 | 248 | 233 | 0.061757 | +0.0690 | -0.0119 | 4 | 88 | — |

#### LEV [SECONDARY]

| Model | Mode | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | lineage2 | 5328 | 1259 | 4069 | 129 | 116 | 0.111499 | +0.0071 | -0.0084 | 9 | 34 | — |
| `BB_FARM_dG1` | Inductive | lineage3 | 1207 | 279 | 928 | 117 | 115 | 0.066034 | +0.0108 | -0.0463 | 3 | 43 | — |
| `BB_FARM_dG1` | Inductive | lineage4 | 7440 | 718 | 6722 | 644 | 621 | 0.090047 | +0.0251 | -0.0155 | 18 | 104 | — |
| `BB_FARM_no_dG1` | Inductive | lineage2 | 5328 | 1259 | 4069 | 129 | 116 | 0.633571 | +0.0016 | -0.0015 | 2 | 6 | — |
| `BB_FARM_no_dG1` | Inductive | lineage3 | 1207 | 279 | 928 | 117 | 115 | 0.633571 | +0.0000 | -0.0097 | 0 | 9 | — |
| `BB_FARM_no_dG1` | Inductive | lineage4 | 7440 | 718 | 6722 | 644 | 621 | 0.316176 | +0.0167 | -0.0482 | 12 | 324 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage2 | 5328 | 1259 | 4069 | 129 | 116 | 0.842936 | +0.0056 | -0.0098 | 7 | 40 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage3 | 1207 | 279 | 928 | 117 | 115 | 0.841216 | +0.0108 | -0.0248 | 3 | 23 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage4 | 7440 | 718 | 6722 | 644 | 621 | 0.782991 | +0.0251 | -0.0222 | 18 | 149 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage2 | 5328 | 1259 | 4069 | 129 | 116 | 0.413929 | +0.0064 | -0.0081 | 8 | 33 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage3 | 1207 | 279 | 928 | 117 | 115 | 0.316678 | +0.0108 | -0.0506 | 3 | 47 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage4 | 7440 | 718 | 6722 | 644 | 621 | 0.400789 | +0.0251 | -0.0143 | 18 | 96 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5328 | 1259 | 4069 | 129 | 116 | 0.392959 | +0.0064 | -0.0076 | 8 | 31 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1207 | 279 | 928 | 117 | 115 | 0.285689 | +0.0108 | -0.0431 | 3 | 40 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7440 | 718 | 6722 | 644 | 621 | 0.316678 | +0.0251 | -0.0158 | 18 | 106 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5328 | 1259 | 4069 | 129 | 116 | 0.296177 | +0.0064 | -0.0079 | 8 | 32 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1207 | 279 | 928 | 117 | 115 | 0.216919 | +0.0143 | -0.0442 | 4 | 41 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7440 | 718 | 6722 | 644 | 621 | 0.250580 | +0.0265 | -0.0164 | 19 | 110 | — |

#### MXF [SECONDARY]

| Model | Mode | Held-out | n | R | S | U | U missense | τ | ΔSens | ΔSpec | TP resc | FP resc | ethA S266R FP / S carriers |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | lineage2 | 5326 | 1096 | 4230 | 128 | 115 | 0.115714 | +0.0073 | -0.0080 | 8 | 34 | — |
| `BB_FARM_dG1` | Inductive | lineage3 | 1206 | 151 | 1055 | 155 | 153 | 0.065766 | +0.0000 | -0.0436 | 0 | 46 | — |
| `BB_FARM_dG1` | Inductive | lineage4 | 7441 | 596 | 6845 | 649 | 626 | 0.090047 | +0.0235 | -0.0158 | 14 | 108 | — |
| `BB_FARM_no_dG1` | Inductive | lineage2 | 5326 | 1096 | 4230 | 128 | 115 | 0.633571 | +0.0018 | -0.0012 | 2 | 5 | — |
| `BB_FARM_no_dG1` | Inductive | lineage3 | 1206 | 151 | 1055 | 155 | 153 | 0.633571 | +0.0000 | -0.0085 | 0 | 9 | — |
| `BB_FARM_no_dG1` | Inductive | lineage4 | 7441 | 596 | 6845 | 649 | 626 | 0.270507 | +0.0201 | -0.0507 | 12 | 347 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage2 | 5326 | 1096 | 4230 | 128 | 115 | 0.842936 | +0.0055 | -0.0095 | 6 | 40 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage3 | 1206 | 151 | 1055 | 155 | 153 | 0.840778 | +0.0000 | -0.0246 | 0 | 26 | — |
| `BC_Phi` | Unlabeled-Surveillance | lineage4 | 7441 | 596 | 6845 | 649 | 626 | 0.780148 | +0.0268 | -0.0224 | 16 | 153 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage2 | 5326 | 1096 | 4230 | 128 | 115 | 0.405756 | +0.0073 | -0.0076 | 8 | 32 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage3 | 1206 | 151 | 1055 | 155 | 153 | 0.306912 | +0.0000 | -0.0483 | 0 | 51 | — |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | lineage4 | 7441 | 596 | 6845 | 649 | 626 | 0.392275 | +0.0285 | -0.0145 | 17 | 99 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5326 | 1096 | 4230 | 128 | 115 | 0.393909 | +0.0073 | -0.0071 | 8 | 30 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1206 | 151 | 1055 | 155 | 153 | 0.283667 | +0.0000 | -0.0408 | 0 | 43 | — |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7441 | 596 | 6845 | 649 | 626 | 0.307584 | +0.0285 | -0.0161 | 17 | 110 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage2 | 5326 | 1096 | 4230 | 128 | 115 | 0.296177 | +0.0073 | -0.0073 | 8 | 31 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage3 | 1206 | 151 | 1055 | 155 | 153 | 0.200845 | +0.0000 | -0.0455 | 0 | 48 | — |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | lineage4 | 7441 | 596 | 6845 | 649 | 626 | 0.219145 | +0.0285 | -0.0178 | 17 | 122 | — |

### 2.3 Endpoint 1B check (ETH co-primary LOLO)

Target (plan §4): ETH ΔSens >= +0.02 AND ΔSpec >= -0.015, plus the `ethA S266R` false-rescue count in held-out L2 against Study G's 163/366. The script's check uses the **pooled** ETH values.

| Model | Mode | Pooled ΔSens | Pooled ΔSpec | Pooled result | L2 ΔSens | L2 ΔSpec | L2 ΔSpec within -0.015? | L2 ethA S266R FP | Study G |
|---|---|---|---|---|---|---|---|---|---|
| `BB_FARM_dG1` | Inductive | +0.0340 | -0.0168 | FAIL | +0.0594 | -0.0227 | no | 5/366 | 163/366 |
| `BB_FARM_no_dG1` | Inductive | +0.0319 | -0.0118 | PASS | +0.0594 | -0.0247 | no | 5/366 | 163/366 |
| `BC_Phi` | Unlabeled-Surveillance | +0.0229 | -0.0136 | PASS | +0.0223 | -0.0173 | no | 6/366 | 163/366 |
| `Gated_Modular_ge2` | Unlabeled-Surveillance | +0.0266 | -0.0124 | PASS | +0.0334 | -0.0178 | no | 5/366 | 163/366 |
| `Gated_Modular_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0266 | -0.0124 | PASS | +0.0334 | -0.0169 | no | 5/366 | 163/366 |
| `Gated_ResEns_ge2_CG` | Unlabeled-Surveillance+CladeGuard | +0.0367 | -0.0159 | FAIL | +0.0644 | -0.0280 | no | 6/366 | 163/366 |

**Primary `Gated_Modular_ge2`: pooled ETH ΔSens +0.0266, ΔSpec -0.0124 -> PASS on the script's pooled criterion.** Caveat reported verbatim: in held-out L2 the same model has ΔSpec -0.0178 (with CladeGuard -0.0169), which is below the -0.015 budget. The plan names ETH "pooled + held-out L2" as the co-primary endpoint but states the numeric target without saying pooled vs L2; the script applies it to pooled.

`ethA S266R` L2 false rescues: `Gated_Modular_ge2` 5/366, `Gated_Modular_ge2_CG` 5/366, vs Study G 163/366. Count definition in the script: phenotypically S ETH U isolates in the fold that carry `ethA S266R` as a U missense variant and were rescued. A rescue can come from another co-carried variant, so this count is not necessarily rescue caused by S266R itself. A read-only audit after the run found that 30 of the 366 L2 ETH U phenotypically S `ethA S266R` carriers also carry at least one other U missense variant (mostly other `ethA` variants). Which variant drove each of the 5 rescues was not checked.

### 2.4 Secondary Mann-Whitney log2MIC check (Group-3 U missense isolates, LOLO out-of-fold predictions)

Source: `UKMYC_PHENOTYPES.parquet` `LOG2MIC`. Groups: U missense isolates with a MIC, split by LOLO OOF predicted rescue (R) vs not (S).

| Drug | Model | n U w/ MIC | n pred R | n pred S | median log2MIC R | median log2MIC S | mean log2MIC R | mean log2MIC S | MW U | MW p (two-sided) | MW p (greater) | Spearman ρ (score vs log2MIC) | Spearman p |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ETH | `Gated_Modular_ge2` | 1417 | 200 | 1217 | +1.00 | +0.00 | +1.6150 | +0.5325 | 173465.0 | 5.114e-23 | 2.557e-23 | +0.5569 | 3.076e-116 |
| ETH | `Gated_Modular_ge2_CG` | 1417 | 200 | 1217 | +1.00 | +0.00 | +1.5950 | +0.5357 | 172125.5 | 6.347e-22 | 3.174e-22 | +0.4415 | 1.145e-68 |
| EMB | `Gated_Modular_ge2` | 767 | 167 | 600 | +2.00 | +0.00 | +1.6467 | +0.8682 | 68485.5 | 1.126e-13 | 5.631e-14 | +0.2407 | 1.423e-11 |
| EMB | `Gated_Modular_ge2_CG` | 767 | 200 | 567 | +1.50 | +0.00 | +1.4350 | +0.8976 | 72169.5 | 4.289e-09 | 2.145e-09 | +0.2492 | 2.531e-12 |
| DLM | `Gated_Modular_ge2` | 2916 | 212 | 2704 | -6.06 | -6.06 | -5.3927 | -5.9546 | 343151.5 | 2.160e-07 | 1.080e-07 | +0.0618 | 8.477e-04 |
| DLM | `Gated_Modular_ge2_CG` | 2916 | 213 | 2703 | -6.06 | -6.06 | -5.4615 | -5.9494 | 336917.5 | 7.149e-06 | 3.574e-06 | +0.0656 | 3.892e-04 |
| CFZ | `Gated_Modular_ge2` | 354 | 280 | 74 | -3.06 | -3.06 | -2.8932 | -3.2068 | 11461.0 | 1.438e-01 | 7.189e-02 | +0.2330 | 9.443e-06 |
| CFZ | `Gated_Modular_ge2_CG` | 354 | 157 | 197 | -3.06 | -3.06 | -2.7583 | -3.1185 | 17050.0 | 8.484e-02 | 4.242e-02 | +0.1467 | 5.693e-03 |
| BDQ | `Gated_Modular_ge2` | 361 | 282 | 79 | -4.06 | -4.06 | -3.7669 | -4.4586 | 14204.5 | 1.146e-04 | 5.732e-05 | +0.3778 | 1.076e-13 |
| BDQ | `Gated_Modular_ge2_CG` | 361 | 163 | 198 | -4.06 | -4.06 | -3.5053 | -4.2582 | 20322.0 | 1.213e-05 | 6.063e-06 | +0.3223 | 3.620e-10 |
| LEV | `Gated_Modular_ge2` | 852 | 205 | 647 | -1.00 | -1.00 | -0.9482 | -1.2691 | 74512.5 | 3.750e-03 | 1.875e-03 | +0.1556 | 5.030e-06 |
| LEV | `Gated_Modular_ge2_CG` | 852 | 206 | 646 | -1.00 | -1.00 | -0.9082 | -1.2824 | 76452.0 | 4.640e-04 | 2.320e-04 | +0.1487 | 1.311e-05 |
| MXF | `Gated_Modular_ge2` | 894 | 207 | 687 | -2.00 | -2.00 | -1.6688 | -2.0276 | 77889.5 | 3.045e-02 | 1.523e-02 | +0.1408 | 2.383e-05 |
| MXF | `Gated_Modular_ge2_CG` | 894 | 208 | 686 | -2.00 | -2.00 | -1.6217 | -2.0424 | 80130.5 | 5.144e-03 | 2.572e-03 | +0.0732 | 2.853e-02 |

Note: for DLM, CFZ, BDQ, LEV and MXF the median log2MIC is identical in the predicted-R and predicted-S groups (MIC values are discrete dilutions); the Mann-Whitney test still separates the distributions through ranks, and the means differ in the direction of higher MIC for predicted R.

---

## 3. Honest Summary

- **Eval 1A:** PASS — primary code=4 unseen unique (n=167): `Gated_Modular_ge2` AUROC 0.9590; ΔAUROC vs `BB_FARM_dG1` +0.0453; vs `BB_FARM_no_dG1` +0.1051.
- **Eval 1B ETH (pooled):** primary `Gated_Modular_ge2` ΔSens +0.0266, ΔSpec -0.0124 -> PASS; `Gated_Modular_ge2_CG` ΔSens +0.0266, ΔSpec -0.0124 -> PASS; `BB_FARM_no_dG1` (inductive) ΔSens +0.0319, ΔSpec -0.0118 -> PASS; `BB_FARM_dG1` ΔSens +0.0340, ΔSpec -0.0168 -> FAIL; `Gated_ResEns_ge2_CG` ΔSens +0.0367, ΔSpec -0.0159 -> FAIL.
- **Held-out L2 ETH:** `Gated_Modular_ge2` ΔSpec -0.0178; `Gated_Modular_ge2_CG` ΔSpec -0.0169. Both are below -0.015 (see §2.3 caveat).
- **ethA S266R false rescues in L2:** 5/366 for the primary, against 163/366 for Study G.
- **Other drugs:** pooled ΔSpec is below -0.015 for the primary `Gated_Modular_ge2` on CFZ (-0.0183), BDQ (-0.0193), LEV (-0.0150), MXF (-0.0150). These drugs have no locked pass/fail target; they are reported as sensitivity results.
- **Mann-Whitney log2MIC (`Gated_Modular_ge2`):** ETH p=5.114e-23; EMB p=1.126e-13; DLM p=2.160e-07; CFZ p=1.438e-01; BDQ p=1.146e-04; LEV p=3.750e-03; MXF p=3.045e-02.
