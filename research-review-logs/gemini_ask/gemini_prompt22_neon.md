Role: senior biostatistician + AMR genomics reviewer (pre-registration, non-inferiority designs). Be blunt; cite only checkable work.

Round 2 on your D1+ pick. Checked:
- Shuaibu 2026 Zenodo code read: censored AFT on Kp BV-BRC, LOSO, log-lik vs null; no breakpoints, no clade hold-out. Under LOSO our 4 drugs score ~0 nats vs null.
- Aselstyne 2026 amr-pred: relabel to CLSI, bound substitution, drops I; no censored model. Its CSV lists Kp aminoglycosides at OLD CLSI values.
- Breakpoints verified (CLSI Ed33/Ed32, FDA pages, EUCAST v16.1). Control CLSI values unverified.
- Dev-856 (never in test clades): R vs not-R decidable in 98.8-100% of rows at every R threshold, so the relabelled classifier loses ~no rows. Only amikacin S<=4 has 32.6% straddling rows. Amikacin straddle vs ST: Cramer's V 0.60; vs platform 0.56.

Changed: log-lik/Brier secondary (log-lik undefined for classifiers; likely null). Superiority over relabelled classifier demoted to secondary; primary is non-inferiority. PI bounds kept as approximate sweep bounds.

PLAN_v7.0 draft:
- Leave-one-clade-out, 4 Kp clades, shifted drugs gent/tobra/amik/pip-tazo, controls meropenem/cefoxitin. Status: development.
- M1 boosted interval AFT (XGBoost survival:aft or LightGBM custom loss); (a) committee retrained per breakpoint; (b) bound-substitution regression; (c) committee on recorded labels.
- Metric: balanced accuracy, R vs not-R, p>=0.5, drug-weighted cells (<=16).
- H1: M1-c >= +0.05, p<0.05 at CLSI current (partly by construction).
- H2: per set (CLSI current, EUCAST) lower 95% CL of M1-a > -0.02, point >= -0.01; IUT.
- Dev check (pan features, ST GroupKFold): M1-c>=0.03, M1-a>=-0.01, SD<=0.04 else stop.
- NI power at 16 cells: 0.82 at SD 0.03, 0.45 at SD 0.05.

Ask: blocking flaws only (stats validity, leakage, margin choice, cell dependence, novelty). End with VERDICT: OK or VERDICT: REVISE + numbered fixes.
