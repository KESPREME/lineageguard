# PLAN_LineageGuard_V — Frozen Pre-Unblinding Evaluation Protocol

**Status:** FROZEN (SHA-256 hash-locked before reading any WHO v3 R/S labels or Eval 1B test phenotypes)
**Date:** 2026-12-20 (IST, UTC+5:30)
**Approval Basis:** Gemini Neon High Round 3 `VERDICT: OK` (`neon_round3_gated_lock_response.md`), all 4 blind pre-lock checks PASSED.
**Firewall & Governance:**
- Locked parent plans (PLAN v7 / v6 / v5.1) are **untouched**.
- **HARD FIREWALL:** Zero reads of `clade_k`, `T'`, sealed `INH`/`RIF` isolate phenotypes, or `L1` isolate phenotypes. Eval 1B operates strictly on `L2, L3, L4` for `{ETH, EMB, DLM, CFZ, BDQ}` and secondary `{LEV, MXF}`.
- **ZERO POST-HOC EDITS:** After hash-locking and unblinding, no feature, prior, hyperparameter, model family, or threshold may be altered. Every primary and secondary result is reported verbatim.

---

## 1. Frozen Model Architecture

### 1.1 Sole Primary Model: `Gated_Modular_ge2`
For any missense variant $v$ with unlabeled CRyPTIC carrier count $N_v ge 0$:
$$
ell_{	ext{LGV}}(v) = ell_{	ext{struct}}(v) + w(N_v)cdot ell_{Phi}(v), qquad w(N_v) = mathbf{1}[N_v ge 2] cdot rac{N_v}{N_v + 5}, qquad hat{p}_{	ext{LGV}}(v) = sigma!left(ell_{	ext{LGV}}(v)ight)
$$
where:
- **Stage 1 (`BB_FARM_no_dG1`, Zero-Shot Structural Prior):** 50/50 probability ensemble of `StandardScaler + LogisticRegression(C=0.5, max_iter=1000, class_weight='balanced', random_state=42)` and `LGBMClassifier(max_depth=3, num_leaves=7, min_child_samples=15, colsample_bytree=0.8, subsample=0.8, subsample_freq=1, learning_rate=0.05, n_estimators=80, class_weight='balanced', random_state=42)` trained on the 13 anchor-free biophysics/structure features (`esm_llr`, `esm_z`, `esm_H`, `esm_logp_wt`, `esm_H_local5`, `pLDDT`, `RSA`, `contact_8A`, `blosum62`, `d_hydro`, `d_vol`, `d_charge`, `is_essential`) plus 3 essentiality interactions (`ess_x_esm_z`, `ess_x_esm_H`, `ess_x_RSA`).
- **Stage 2 (`BC_Phi`, Label-Free Population Surveillance):** Identical 50/50 probability ensemble (`class_weight='balanced'`) trained independently on the 5 shrunk Group $Phi$ features (`Cmax`, `rar_K5`, `H_norm`, `D_KL`, `f_minor_unmixed`).
- **Mandatory Lock Clause 1 — Logit Clipping Constant:** Clip $hat{p}_{	ext{struct}}(v)$ and $hat{p}_{Phi}(v)$ to $[epsilon, 1 - epsilon]$ with **$epsilon = 10^{-6}$** before computing $operatorname{logit}(cdot)$ in `Gated_Modular_ge2` (and in `Gated_ResEns_ge2`), so extreme predictions on unseen variants never emit $pminfty$.
- **Exact Small-$N_v$ Neutrality:** When $N_v in {0, 1}$, $w(N_v) = 0$ identically, so $hat{p}_{	ext{LGV}}(v) = hat{p}_{	ext{struct}}(v)$ to machine precision ($Delta	ext{AUROC} = 0.0000$).

### 1.2 Pre-Registered Secondary Sensitivity Ablation: `Gated_ResEns_ge2`
Retained strictly as a single secondary sensitivity ablation:
- Inner 5-fold `StratifiedGroupKFold` (grouped by `GENE:POS_H37RV`) on WHO v2 training data produces OOF Stage-1 log-odds $ell_{	ext{struct}}^{	ext{oof}}$ (clipped with $epsilon = 10^{-6}$).
- 50/50 blend of Offset L2 Logistic Regression (`l2_reg = 2.0`, balanced sample weights, $eta = ell_{	ext{struct}}^{	ext{oof}} + w(N_v)(Z	heta + b)$) and Offset Shallow LightGBM (`max_depth=2, num_leaves=4, min_child_samples=15, colsample_bytree=0.8, subsample=0.8, subsample_freq=1, learning_rate=0.05, reg_lambda=2.0, num_boost_round=60, seed=42`, trained on $N_v ge 2$ with `init_score` $= ell_{	ext{struct}}^{	ext{oof}}$).

### 1.3 Frozen Baselines & Probability Calibration
- **`B0_Prior`:** `['is_essential']` (50/50 LogReg + LGBM, `class_weight='balanced'`).
- **`BA_PLM`:** `['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5', 'is_essential']` + `ess_x_esm_z`, `ess_x_esm_H`.
- **`BB_FARM_dG1`:** Upper-bound anchored FARM baseline (`PS_NO_DG1_COLS` + `d_G1_fold` + `ess_x_dG1`).
- **`BB_FARM_no_dG1`:** Anchor-free FARM baseline (Stage 1 standalone).
- **`BC_Phi`:** Label-free phylogeny/homoplasy + unmixed heteroresistance baseline (Stage 2 standalone).
- **Primary vs Secondary Calibration:** Raw `class_weight='balanced'` ensemble probabilities are primary. LPO-OOF Platt-calibrated Brier score and calibration slope/intercept are reported strictly as secondary diagnostics.

---

## 2. Feature Engineering, Shrinkage & Frozen Constants

### 2.1 ESM-2 150M Masked-Marginal Features
- Model: `facebook/esm2_t30_150M_UR50D` (exact masked-marginal log-probabilities over 20 canonical amino acids, window max length 1000 centered on target residue).
- Within-protein z-score `esm_z`: normalized against 40 evenly-spaced saturation positions per gene ($19 	imes min(L, 40)$ non-WT substitutions).
- Features: `esm_llr`, `esm_z`, `esm_H`, `esm_logp_wt`, `esm_H_local5` (mean entropy over $p in [pos-2, pos+2]$).
- UniProt/AlphaFold2 coordinate offsets (`gene_offsets.json`): **`{"rpoB": 6}`**; all other 47 genes have offset `0`.

### 2.2 Label-Free Group $Phi$ Features & Balanced-Midpoint Shrinkage
- Computed strictly from unlabeled CRyPTIC `MUTATIONS.parquet` + `GENOMES.parquet` across all 48 genes (zero phenotype labels read).
- `f_minor_unmixed`: enforces `N_LINEAGES == 1` in **both** numerator and denominator, smoothed toward the single global unlabeled prior `f_bar_global = 0.035422` with `M = 5.0`.
- Evidence-weighted shrinkage toward the class-balanced WHO v2 training midpoint $mu_phi^{	ext{bal}} = rac{1}{2}(ar{x}_{phi,	ext{train},R} + ar{x}_{phi,	ext{train},S})$ (computed over WHO v2 training variants with $N_v > 0$):
$$
x_phi^{	ext{shrunk}}(v) = rac{N_v}{N_v + 5} x_phi^{	ext{obs}}(v) + rac{5}{N_v + 5} mu_phi^{	ext{bal}}, qquad m_0 = 5.0
$$

### 2.3 Mandatory Lock Clause 4 — `BB_FARM_dG1` Unanchored Fallback & 48-Gene DeJesus 2017 Mapping
- **`d_G1_fold` Unanchored Fallback:** For any emerging or unanchored gene lacking out-of-position WHO v2 Group-1 R anchors in the training set, `d_G1_fold` defaults to **`50.0` Å** (exact match to the LOGO pipeline). All computed minimum $C_alpha$ distances to out-of-position Group-1 R anchors in the same gene are capped at `min(d, 50.0)` Å.
- **Frozen DeJesus et al. (2017, *mBio* Table S2) Essentiality Mapping (`ES`/`ESD` $	o 1$; `NE`/`GD`/`GA` $	o 0$):**

| Gene | DeJesus 2017 Call | `is_essential` |
|---|---|---|
| `aftB` | `ES` | `1` |
| `alr` | `ES` | `1` |
| `atpE` | `ES` | `1` |
| `bacA` | `NE` | `0` |
| `ccsA` | `ES` | `1` |
| `cycA` | `NE` | `0` |
| `ddlA` | `ES` | `1` |
| `ddn` | `NE` | `0` |
| `dnaA` | `ES` | `1` |
| `eis` | `NE` | `0` |
| `embB` | `ES` | `1` |
| `embR` | `NE` | `0` |
| `ethA` | `NE` | `0` |
| `fabG1` | `ES` | `1` |
| `fbiA` | `NE` | `0` |
| `fbiB` | `NE` | `0` |
| `fbiC` | `NE` | `0` |
| `fgd1` | `NE` | `0` |
| `gid` | `NE` | `0` |
| `glpK` | `NE` | `0` |
| `gyrA` | `ES` | `1` |
| `gyrB` | `ES` | `1` |
| `inhA` | `ES` | `1` |
| `katG` | `NE` | `0` |
| `lpqB` | `ES` | `1` |
| `mshA` | `NE` | `0` |
| `mshC` | `GD` | `0` |
| `mtrB` | `GD` | `0` |
| `pepQ` | `NE` | `0` |
| `pncA` | `NE` | `0` |
| `PPE35` | `NE` | `0` |
| `rplC` | `ES` | `1` |
| `rpoB` | `ES` | `1` |
| `rpsA` | `ES` | `1` |
| `rpsL` | `ES` | `1` |
| `Rv0010c` | `NE` | `0` |
| `Rv0678` | `NE` | `0` |
| `Rv1129c` | `NE` | `0` |
| `Rv1258c` | `NE` | `0` |
| `Rv1453` | `GA` | `0` |
| `Rv2477c` | `ES` | `1` |
| `Rv2680` | `NE` | `0` |
| `Rv2752c` | `NE` | `0` |
| `Rv2983` | `NE` | `0` |
| `Rv3083` | `NE` | `0` |
| `Rv3236c` | `NE` | `0` |
| `tlyA` | `NE` | `0` |
| `ubiA` | `ES` | `1` |

---

## 3. Eval 1A — Prospective WHO v2 $	o$ WHO v3 (Oct 2026) Unblinding Protocol

- **Training Set (Fixed):** WHO v2 graded missense set `who_v2_with_esm2.parquet` ($N = 440$ unique non-`mmpL5`, non-synonymous, non-silent-start-codon `(GENE, MUTATION)` pairs across 19 genes: 390 R, 50 S).
- **Mandatory Lock Clause 2 — Eval 1A Primary Unit & Secondary Audits:**
  - **Primary Eval 1A:** **`167` strictly unseen unique `(gene, mut)` `code=4` pairs** and **`37` strictly unseen unique `(gene, mut)` `code=5` pairs** (plus combined `code=4+5` = `204` pairs), obtained by removing the blind-verified WHO v2 overlap ($|O_4| = 18$, $|O_5| = 2$). If any multi-drug unseen pair carries discordant R vs. S WHO v3 grades across drugs, log it explicitly and exclude only that discordant pair from binary unique-pair AUROC while retaining it in the drug-level table.
  - **Secondary Clustered-Bootstrap Audits:** **`189`-row unseen** and **`207`-row full** `code=4` drug-variant tables, evaluated with **2,000 paired bootstrap resamples clustered by `(gene, mut)`**.
  - **Mandatory Leakage-Sensitivity & Gene-Scope Slices:**
    1. `N_v <= 3` (rare in CRyPTIC)
    2. `N_v == 0` (completely absent from CRyPTIC)
    3. `SUPPORTING DATASET == 'WHO'` (strictly non-CRyPTIC WHO v3 variants)
    4. `N_v > 3`
    5. `Core-23 Unseen` vs. `All Unseen` (43+5 genes)
- **Metrics & Endpoint 1A:** AUROC, AUPRC, Spec@80%Sens, Brier, Platt-calibrated Brier (secondary), $Delta	ext{AUROC}$ vs. `BB_FARM_dG1` and `BB_FARM_no_dG1` with 95% CIs and paired bootstrap $p$-values. **Endpoint 1A target:** AUROC $ge 0.85$ and $Delta	ext{AUROC} ge +0.03$ vs. Baseline B.

---

## 4. Eval 1B — CRyPTIC LOLO Isolate Rescue & Secondary MIC Protocol

- **Mandatory Lock Clause 3 — Eval 1B Panel Scope & Deterministic Rules:**
  - **Hard Firewall:** Strictly lineages **`L2, L3, L4`** only. Zero reads of `L1`, `INH`, `RIF`, `clade_k`, or `T'` phenotypes.
  - **Panel Scope:** **`ETH` LOLO** (pooled + held-out L2) is the co-primary Study-G head-to-head endpoint; retain the full 5-drug non-sealed CRyPTIC L2–L4 panel **`{ETH, EMB, DLM, CFZ, BDQ}`** plus secondary **`{LEV, MXF}`**.
  - **Isolate Scope:** Exclude WHO v2 `F` (failed) calls identically across all baselines. Keep WHO v2 `R -> R` and `S -> S`. Rescue operates exclusively on WHO v2 `U` isolates carrying $ge 1$ WHO-v2-mapped Group-3 non-synonymous missense variant for drug $d$ (`U` isolates carrying only non-missense `U` variants receive $hat{p}_{	ext{isolate}} = 0$ and default to `S` identically across all models).
  - **Multi-Variant Aggregation & CladeGuard:**
    $$
    hat{p}_{	ext{isolate}}(i, d) = max_{v in U_{	ext{missense}}(i, d)} hat{p}_v
    $$
    Under `Gated_Modular_ge2 + CladeGuard`, remove any variant triggering `(Cmax_obs > 0.85) & (N_v >= 5) & (f_minor_unmixed < 0.02)` from $U_{	ext{missense}}(i, d)$ before taking the max (if empty, $hat{p}_{	ext{isolate}} = 0$).
  - **Deterministic $	au_{	ext{spec}}$ LOLO Calibration:** Inside each LOLO fold $ell in {L2, L3, L4}$, sweep candidate thresholds over the sorted unique `U`-isolate scores in the two training lineages and pick the **smallest $	au$** satisfying $Delta	ext{Spec}_{	ext{train}}(	au) ge -0.015$ (maximizing training $Delta	ext{Sens}$ within the specificity budget); if none satisfies it, lock $	au = 1.01$ (abstain).
  - **Evaluation Modes:** Explicitly report both **Inductive Mode** (`BB_FARM_no_dG1` / `BB_FARM_dG1`, zero target-lineage genotypes) and **Unlabeled-Surveillance Mode** (`Gated_Modular_ge2` + CladeGuard, label-free Group $Phi$ from unlabeled WGS, zero target phenotypes).
  - **Endpoint 1B Target (ETH):** $Delta	ext{Sens} ge +0.02$ and $Delta	ext{Spec} ge -0.015$, plus explicit count of `ethA S266R` false rescues in held-out L2 vs. Study G's `163/366`.
  - **Secondary Quantitative Check:** Mann-Whitney U test on $log_2	ext{MIC}$ from `UKMYC_PHENOTYPES.parquet` comparing Group-3 `U` isolates predicted R vs. S by `Gated_Modular_ge2`.
