# Cross-check of Gemini Argon post-mortem (14 Nov 2026, chat eaceb6d2990a7172)
Checked against our own Study F report (cloud agent run #14) and Crossref.

ACCEPTED
- +0.183 uncatalogued-stratum dAUROC is degenerate: stratum is defined by B0/B1 features = 0, so B1 scores are constant (AUROC 0.5 by construction). Report absolute stratum AUROC (~0.683) and compare vs B2 / synonymous control instead. Our earlier summary over-read this number; corrected.
- G1 (catalogue-anchored rescue) as primary + partial AUC co-primary; switching metric alone after F = metric shopping.
- Parser check blinded to LOLO scores: reproduce in-sample WHO v2 performance first (caveat: WHO 74.8/85.9 is on WHO's ALL dataset, not CRyPTIC only, so expect approximate match).
- Rung choice by leave-one-source-lineage-out + 1-SE parsimony.
- Falsification checks for B2: synonymous-burden negative control, RIF-R-only restriction, singleton/homoplasy check, kinship-adjusted pyseer LMM.
- Report Study F in full.
- Crossref verified: Gröschel 2021 GenTB (10.1186/s13073-021-00953-4), Rosenthal 2017 TB Portals (10.1128/JCM.01013-17), Olson BV-BRC (10.1093/nar/gkac1003, issued 2022 not 2023), CRyPTIC 2024 Nat Commun (10.1038/s41467-023-44325-5), McClish 1989.

REJECTED / CORRECTED
- "Untouched L1 holdout": false. L1 was descriptive in Study F and its ETH AUROC was reported (B0 0.835, full 0.826). L1 is seen. Also ETH L1 is n=570, R=122 (Gemini wrote 538/127).
- "Biologically impossible B1 = B0": overstated. B0 rule already includes the ethA expert LoF rule, so B1 adding ~0 can be redundancy; but 495 truncating rows lacked a codon, so a parser issue is plausible. Left to the Stage 11b audit.
- Mechanisms for ROC crossing (shrinkage dilution), B4 selection (ESM score acting as lineage hash), ordinal loss (>70% gradient on sub-ECOFF noise): hypotheses, not shown. Unverified.
- Dataset sizes (GenTB 20,408; TB Portals >3,300) not checked against the papers: UNVERIFIED. GenTB pools public data and likely overlaps CRyPTIC heavily; accession de-duplication is required. TB Portals access may need registration/data-use agreement: needs user approval before any sign-up.
- Suggested margins (+5 pp sens, LB +2.5; pAUC +0.025) are Gemini proposals, not evidence.
