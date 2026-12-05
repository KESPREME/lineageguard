Role: senior AMR genomics + ML methods reviewer (Nat Commun/Bioinformatics). Be blunt; cite only checkable work, mark others UNVERIFIED.

Data: Yu et al. 2025 PLoS Biol BV-BRC Kp (2,259) and Sa (1,617), AMRFinderPlus features, clade hold-out, LightGBM+logit committee.

Nulls (pre-registered): v5.1 AL headroom screen 0/11 pairs; v6.0 1/11 (needed 3). Gate: zero-shot AUROC 0.58-0.88, nAUPRC 0.15-0.85, label gain>=0.10. AUROC/nAUPRC/gain: Kp cefoxitin .761/.551/.157 PASS; pip-tazo .548/.068/.138; cefepime .863/.737/.089; tetracycline .780/.715/.061; meropenem .899/.782/.049; imipenem .934/.832/.035; amikacin .847/.649/.017; tobramycin .917/.863/.027; gentamicin .972/.954/.001; Sa cipro .966/.951/-.001; erythro .995/.969/.019.

Done already: TB clade/lineage hold-out paper; AL isolate-selection designs v1-v6.

Dev-only facts (856 Kp genomes never in test clades): recorded labels match OLD CLSI in 96.7-99.3% of rows; under current CLSI 18.6-28% change category (gent, tobra, amikacin, pip-tazo); 34% of amikacin MICs can't be categorised (censored).

Candidates:
D1 interval-censored MIC model, trained once, scored at CURRENT breakpoints under clade hold-out vs old-label and relabelled binary models.
D2 genome + one measured companion phenotype (fixed on dev) for cefoxitin/pip-tazo; per-isolate test choice.
D4 AST-noise ceiling: errors within ±1 dilution vs far.
D3 dosage/IS26/replicon features for pip-tazo (needs new DBs).
D5 Kp->E. coli transfer (needs new data).

Tasks:
1 Critique each: novelty vs Shuaibu 2026 censored-MIC Zenodo, Aselstyne 2026 bioRxiv relabelling, Inda-Diaz 2026 mBio; null risk; flaws.
2 Propose what's truly novel that a null paper and the clade-holdout paper can't do.
3 Pick one: pre-registered plan, primary metric, success bar, dev-only headroom check.
Rules: no test-set tuning, no causal or clinical claims, unlisted variants not neutral.
End: VERDICT: <pick> + top 3 fixes.
