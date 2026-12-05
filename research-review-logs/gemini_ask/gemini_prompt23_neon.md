Role: senior biostatistician + AMR genomics reviewer (pre-registration, non-inferiority designs). Be blunt; cite only checkable work.
Round 3 on PLAN_v7.0 r2 (draft, unlocked; "pre-registered internal development study"; no model run yet).
ACCEPTED: G=4 clades, not N=16 (power .27 at G=4, SD .03); one-sided alpha .025; fixed-0.5 BA dropped; M1-vs-stale-labels demoted to audit; point>=-0.01 rule dropped; dev SD gate removed (pan vs AMRFinderPlus features).
DISPUTED (dev-856 numbers):
1. S vs not-S decidable at CLSI-current: gentamicin 99.6%, tobramycin 100%, pip-tazo 100%, amikacin 67.4%. For those 3 drugs CLSI-current not-S = EUCAST R (344/420/512 rows, identical), so no rows are lost. Row-loss novelty = amikacin S<=4 only.
2. EUCAST R = CLSI-current R holds for amikacin (263=263) and nearly tobramycin (418 vs 420); not gentamicin (344 vs 271) or pip-tazo (512 vs 442). r2 dedupes by label vector (6 R vectors).
3. Dev-856 overlap: none (856 train/val ids; 0 of 2259 AMRFinderPlus genomes among them). v5.1/v6 saw all clade labels; stated.
4. Controls: cefoxitin dropped (FDA STIC <=4/8/>=16 vs CLSI <=8/16/>=32); tetracycline unverified. Now meropenem, imipenem, cefepime.
R2 CHANGES:
- Unit: leave-one-clonal-group-out; 12 SLV-linked MLST groups with >=20 genomes (1839 of 2259). t-interval on group-level differences, df=eligible-1 (>=10 per class, run-time); jackknife/bootstrap sensitivity. Yu 4-clade = descriptive.
- Metric: AUROC difference; Brier, nAUPRC, BA at training prevalence secondary.
- C1 superiority: amikacin not-S>=8, M1 (all rows) vs matched single boosted binary (a1, decidable rows); run only if straddle share in training pool >=15%.
- C2 NI: M1 vs (a1), margin 0.03 AUROC, 6 R vectors; drug enters if AUROC(a1)>=0.70. Committee = secondary. M1 vs (b): fixed-sequence superiority after.
- Dev-856 = software check only; fail => audit paper.
- Power G=12, margin .03: .88 (SD .03), .47 (SD .05). A null is possible.
BLOCKING FLAWS ONLY. Check AUROC primary, C1 rule, group definition, margin.
End with VERDICT: OK or VERDICT: REVISE + numbered fixes.
