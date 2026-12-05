ROLE. One panel covering AMR bioinformatics, active-learning methodology, and pre-registration statistics. Give one joint recommendation; if the roles disagree, say so.

HONESTY. No test-set tuning, no post-hoc cherry-picking of pairs, seeds, metrics, or budgets, and no invented numbers or citations.

FACTS (1 Dec 2026, IST). LICA is lineage-informed committee active learning for AMR resistance prediction. PLAN_v5.1 is locked, with an augmented-headroom gate of 0.10 and a zero-shot AUROC cap of 0.88. The screen uses locked seed 11 only; if no pair passes, no pilot is run. The screen passed 0 of 11 K. pneumoniae / S. aureus drug pairs on that seed. The gap estimate swings about +/-0.15 across seeds, so two pairs, amikacin and cefoxitin, would pass on 4 of 4 other seeds (23, 37, 53, 71); those seeds are descriptive only and must not re-qualify a pair. Meropenem had the largest locked gap, 0.191, but zero-shot AUROC 0.892, just over the cap. S. aureus ciprofloxacin and erythromycin are already near-ceiling at zero-shot AUROC 0.973 and 0.980. Real AMRFinderPlus 4.2.7 annotation of 3,876 genomes (2,259 K. pneumoniae + 1,617 S. aureus) is now running; the locked screen used a name-regex proxy and is UNQUALIFIED for catalogue-dependent claims.

QUESTION. Which single next plan maximises the chance of a genuine, defensible positive result and novelty? Choose among:
(1) PLAN_v5.2 with a 5-seed median headroom screen, disclosed as post-hoc;
(2) an exploratory amikacin+cefoxitin run under locked v5.1;
(3) switching the primary endpoint to label efficiency (labels needed to reach a target AUPRC);
(4) catalogue-informed priors from the real AMRFinderPlus output;
(5) something better.

Reply with the choice, the parameter values to lock before any new number, the main failure mode, and rough odds of an honest positive (a range is fine; flag uncertainty; do not invent precision).
