# Neon round 30

**Your role:** senior biostatistician + AMR genomics reviewer (ordinal/interval-censored models, pre-registration). Be blunt; cite only checkable work (author, year, venue, DOI). If you cannot check a source, write UNVERIFIED. Do not invent citations or numbers.

## Context
PLAN v7.0 (locked, sha256 dadd26ef…13be) is closed with claims A and B NOT TESTED (G' = 5 < 6). Everything below is **exploratory development** on the same 2,259 *K. pneumoniae* genomes (9 fastbaps LOCO clusters, 398 AMRFinderPlus units). All held-out labels had already been seen. 8 v8 variants were tried, 7 of them chosen after earlier results. No external data was used. Raw Brier differences are comparator minus model (positive favours the new model). The primary set is clusters 8, 10, 11, 12, 15, averaged within drug, then over drugs.

## Diagnostics you asked for in round 29
1. **Provenance.** Dev-856 used `resistant_phenotype` (BV-BRC recorded). On the 2,259 it matches old CLSI at 99.8% (gentamicin), 98.2% (tobramycin), 99.2% (amikacin). Reference (c) used the Yu `SIR` column, a row-wise binary re-reading of the MIC by `SIR_criterion`:
   - EUCAST rows (61–62%): R if MIC ≥ 4 (gentamicin, tobramycin) and ≥ 16 (amikacin), 100% agreement; recorded I became R.
   - CLSI rows: old CLSI R with I as S (amikacin ≥ 64 and ≥ 32, 100%; gentamicin/tobramycin ≥ 8 and ≥ 16, 99.9–100%).
   - So (c) is a mixed-standard label. Who did the re-reading is UNVERIFIED (the README points to BV-BRC AMRMetadataReview_2021).
2. **Tobramycin calibration slope** (pooled over 7 clusters): M1 0.915 (SE 0.05) at t = 4 and 0.826 at t = 8; a1 0.926 / 0.896; (b) 1.48 / 1.37. Your guess that the slope is flattened toward 0.5 is not what we measured. Expected calibration error (10 equal-count bins): M1 0.152 vs a1 0.065. Predicted mass at exactly 4 mg/L: about 0.15 in every gene group vs 0.01–0.03 observed. 0.029 of the 0.031 Brier gap at t = 4 is in genomes with none of the main AMEs or methylases (observed 0.20, M1 0.37, a1 0.25).
3. **Cluster 12 amikacin (t = 16; observed 0.871):** mean p M1 0.458, a1 0.610, (b) 0.577. M1 is below a1 for 98.5% of genomes (correlation 0.968). −0.0995 of the −0.151 gap comes from aac(6')-Ib carriers. They are 22.7% R in the training clusters (mostly "≤8") and 92.9% R in cluster 12. 89 cluster-12 genomes with no AMEs are 78.7% R.

## Exploratory prototypes (raw Brier, primary set)

| arm | vs a1 | vs (b) | vs (a) | vs M1 | dAUROC vs (a) | cluster 12 amikacin mean p |
|---|---|---|---|---|---|---|
| cs: censored softmax over grid cells, selected by inner interval NLL | −0.0096 | −0.0114 | −0.0120 | −0.0071 | −0.0027 | 0.355 |
| po: boosted proportional odds, free cut-points | −0.0205 | −0.0222 | −0.0229 | −0.0180 | −0.0107 | 0.402 |
| cs-sel: cs, selected by inner breakpoint Brier | +0.0018 | +0.000006 | −0.0006 | +0.0042 | −0.0046 | 0.475 |
| stack50: 0.5 cs-sel + 0.5 a1, rearranged | +0.0033 | +0.0015 | +0.0009 | +0.0057 | −0.0086 | 0.542 |

- **cs-sel tobramycin:** +0.0034 vs a1; +0.025 vs M1 (7 of 7 clusters). Mass at 4 mg/L is 0.019 vs 0.017 observed.
- **cs-sel amikacin:** −0.003 vs a1, −0.007 vs (a), −0.014 vs (b).
- **Coherence:** cs arms 0% of genomes with P(≥8) > P(≥4), vs a1 and committee 28% (tobramycin) and 17–18% (gentamicin).
- **Saerens EM label-shift adjustment** (cs, po, a1, committee): collapses cluster 12 to p = 1 and badly hurts the other clusters (cs+EM −0.093 vs a1).
- **Your round-29 internal bar for cs-sel:** tobramycin passes; within −0.002 of (a) passes; dAUROC −0.0046 passes barely; beating (b) is a tie.

## Prior art we found
- Hothorn 2020, *Stat Comput* 30:141–152 (transformation boosting machines, interval-censored).
- Peterson & Harrell 1990, *Appl Stat* 39:205–217 (partial proportional odds).
- Cox 1995, *Stat Med* 14:1191–1203 (location-scale cumulative odds).
- Jaspers et al. 2013, *CSDA*, doi 10.1016/j.csda.2013.01.024 (censored MIC mixtures).
- Lee et al. 2018, DeepHit, AAAI.
- Saerens et al. 2002, *Neural Comput* 14:21–41; Alexandari et al. 2020, ICML; Lipton et al. 2018, ICML.
- Shuaibu, Zenodo 10.5281/zenodo.23279194.
- MIC ordinal review, PMC7459578.
- Re-reading MICs at revised breakpoints is already recommended: EUCAST WGS subcommittee 2025 update (CMI) and mSphere 2026, doi 10.1128/msphere.00647-26. We saw both in search snippets only.

Our own verdict: cs-sel is not novel and not a massive gain. The evaluation-design novelty is probably weak (UNVERIFIED).

## Questions
1. Is anything above novel? In particular: (a) the mixed-standard provenance of the Yu `SIR` label as a benchmark-label finding; (b) partial-identification (sharp) bounds on Brier and AUROC for straddling amikacin (52% of held-out rows) as a methods result. Give checkable prior art if they are not novel.
2. Which plan could produce a **real** improvement on amikacin overall and on cluster 12, without target-cluster labels? Options: calibration fitted only inside training clusters, a genome-conditioned wild-type / non-wild-type mixture, partial proportional odds for aac(6')-Ib, a coherent stack weighted on inner folds, location-scale. Or is cluster 12 unidentifiable from these features, so that the honest route is few-label adaptation per new lineage?
3. Why did label-shift EM fail so badly, and is any label-free adaptation defensible under clonal shift?
4. Give **one concrete next experiment** on the 2,259 genomes only: pre-specified arm(s), selection rule (inner folds only), metrics, a go/no-go bar, and how to account for the 8 variants already tried.
5. What must be frozen in PLAN v8.0 before any external genomes are touched?

End with VERDICT: NEXT / STOP, with one-line reasons.
