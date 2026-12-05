# Stage 6 screen plan

Status: plan, not a registration. Tag `stage6-screen-plan` is the commit of this file. No Stage 6 model is fit before that tag.

Rifampicin and isoniazid are not screened. Studies A, B, and C stay nulls.

## Inventory this plan uses

`outputs/stage6/inventory.json`

- File SHA-256: `0675148fa64289d26bd9711040db235be3b5e0d8a0158ab567705cb4a39c8bdf`
- Body SHA-256, the document with the `sha256` field removed: `c14f04ffc668d0d486ae82507adfe35118e4a217cb995b884137f78ded5ec713`

The minimum was fixed in `config/stage6_eligibility_rule.yaml` before any resistant-isolate count: at least 30 resistant isolates in a source fold among {L2, L3, L4}, and at least 10 resistant isolates in a pseudo-target lineage. The fold_L1 source is never label-used.

## Eligible drugs

These ten drugs meet the count rule, have a UKMYC ECOFF that reproduces the frozen rifampicin and isoniazid values under the same plate rule, have a WHO name, have at least one Group 1 or Group 2 row, and have coordinates for every Group 1 or Group 2 gene.

| Drug | WHO name | ECOFF mg/L | Catalogue rows | Group 1 | Group 2 |
| --- | --- | ---: | ---: | ---: | ---: |
| AMI | Amikacin | 1.0 | 3221 | 2 | 2 |
| BDQ | Bedaquiline | 0.25 | 1836 | 18 | 128 |
| CFZ | Clofazimine | 0.25 | 2672 | 3 | 104 |
| DLM | Delamanid | 0.12 | 1491 | 0 | 42 |
| EMB | Ethambutol | 4.0 | 9509 | 10 | 3 |
| ETH | Ethionamide | 4.0 | 4183 | 5 | 424 |
| KAN | Kanamycin | 4.0 | 3313 | 6 | 2 |
| LEV | Levofloxacin | 1.0 | 4312 | 11 | 7 |
| LZD | Linezolid | 1.0 | 1169 | 1 | 9 |
| MXF | Moxifloxacin | 1.0 | 4017 | 10 | 8 |

Pseudo-targets, held-out fold then lineages, are listed in `config/stage6_screen.yaml`. An L1 pseudo-target stays non-confirmatory and is included in the median, as in Stage 5.

## Drugs that are not fit

- PZA and CAP have no rows in `UKMYC_PHENOTYPES.parquet`. CAP has a WHO catalogue (2895 rows, Group 1 = 6, Group 2 = 76). PZA has a WHO catalogue (3315 rows, Group 1 = 147, Group 2 = 304). Both ECOFFs are UNVERIFIED because the drugs are absent from UKMYC5.
- The phenotype file uses LEV, not LFX, and AMI, not AMK.
- PAS has 7038 phenotype rows. `BINARY_PHENOTYPE` is null on every row. The Role 1 L1–L4 counts are 0 resistant and 0 susceptible in each lineage. The UKMYC5 boundary is incomplete, so the ECOFF is UNVERIFIED. The WHO name is UNVERIFIED.
- RFB has a plate ECOFF of 0.12 mg/L and deduplicated labels, and the WHO name is UNVERIFIED, so it is not fit. Counts are in the inventory.
- RIF and INH are recomputed in the inventory as a check against Stage 1 and are not fit.

## What the fit is allowed to do

Features use the WHO genes for that drug that have a trusted coordinate row. A Group 1 or Group 2 variant is protected and is not edited. Group 3 and unlisted variants are not set to zero and are not treated as neutral. A gene missing from `config/gene_classes.yaml` is labelled `unassigned`. The source matrix drops columns below `min_carriers` on the source rows only. B0 is the source elastic-net at C = 1 and l1_ratio = 0.5 with a source-only intercept.

Delta for a drug is max(0.005, 5% of the median unedited source Brier on that drug's eligible pseudo-targets). The number is computed when the fit runs. The formula is fixed here.

G0 is the Stage 5 ceiling: a 5-fold SNP-cluster cross-fit on the pseudo-target. The attenuation headroom is the Stage 3 common-space greedy oracle. H is the maximum gain over kappa in {0.1, 0.25, 0.5} and B in {5, 10, 20}. The SSX headroom is the Stage 5 greedy oracle, budget at most 20, kappa at most 1.0, no scale of zero, and no sign change.

A drug is carried forward only when the median ceiling gain and the median headroom in at least one of the two action spaces are each at least that drug's delta. Otherwise the editor is not called. Holm at one-sided alpha 0.05 is applied only across drugs that are carried forward, and only when at least two are carried. It applies to the realised comparison.

The Grok editor runs only for a carried drug, on fold_L4 only, inside the Stage 5 caps, with the training cut-off marked UNVERIFIED. No file under `data/raw`, `data/derived`, or `data/sealed` is written or decrypted. `data/custodian/seal.key` is not moved.
