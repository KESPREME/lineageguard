Role: senior biostatistician + AMR genomics reviewer (pre-registration, non-inferiority designs). Be blunt; cite only checkable work.

Round 4 on LineageGuard-BP r3 (K. pneumoniae, 3 aminoglycoside drugs, one censored AFT model M1 vs per-breakpoint binary a1 vs bound-substitution regression b). Pre-registered internal development study, not confirmatory.

ACCEPTED: (1) AUROC of M1 and b equals AUROC of location T (strictly monotone p; grid offset is a constant), so AUROC tests ranking portability only; Brier added, raw p, no recalibration. M1-E is not single-score; seeds averaged on T. (2) C1 on decidable rows is biased vs M1 (on <=8 panels only resistant rows are decidable): C1 demoted to audit with sharp Brier bounds, width 2*sum|p1-p2|. (3) Dedup by threshold identity. (4) Pip-tazo frozen out a priori (v6 AUROC .548, outcome-informed, disclosed); gate on test AUROC dropped.

DISPUTED: (a) Multiplicity was already one pooled number per cluster (drug-vector mean, then drug mean). (b) Worst-case-bound pass rule is near impossible. (c) Balanced/Mash clusters: Kp is clonal, balance cuts lineages; no Mash on box.

R3 CHANGES: Unit = 9 deposit fastbaps clusters (610,576,425,217,112,96,77,77,69), all 2259 genomes scored once, min 69; SLV-12 only sensitivity (420 training-only, 359 in one cluster). Claim A = IUT: AUROC NI margin 0.02 and Brier-skill NI margin 0.03 (fixed per-vector reference). Claim B = M1 vs b Brier superiority. Holm over A,B at one-sided 0.025. Equal weights primary; genome-weighted, jackknife, cluster bootstrap reported. t-interval df=clusters-1. Power G=9, margin .02, true diff 0: .75/.42/.18 at SD .02/.03/.05.

ASK (blocking flaws only): Is the Holm/IUT scheme valid? Is equal weighting with 9 clusters defensible? Does any selection or leakage flaw remain? Is Brier NI at 0.03 sensible? Is anything else fatal?

End with VERDICT: OK or VERDICT: REVISE + numbered fixes.
