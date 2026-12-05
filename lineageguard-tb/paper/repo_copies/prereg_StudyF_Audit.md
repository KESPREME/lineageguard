# Study F integrity audit

Post-audit rerun on the same development data. The margins in `config/studyf.yaml` were not edited: sensitivity gain 0.03, AUROC gain 0.02, AUPRC gain 0.02. No sealed file was opened. This is not a clinical claim and it is not a retune.

The pre-audit result is tag `studyF-dev` at `96d9606b9339a325d8ccc8bcc7f224810d184d8d`. The two confirmed bugs were written down as amendment A42 before the rerun. A40 is the Study F plan amendment and A41 is the pre-audit development-result amendment, so the audit amendment is A42. The rerun used that code. The side-by-side numbers are also in `prereg/StudyF_DevResult.md`.

## Confirmed bugs, fixed before the rerun

Two pipeline bugs, not a new endpoint.

1. The WHO v2 string match wrote every promoter with a leading `c` and kept the gene written in the WHO string. `inhA_c.-777C>T` did not become `fabG1 c-15t`. `ethA_c.-7T>C` did not become `t-7c`. Amino-acid stops were looked up as `C131*`, a token the mutation table does not contain. `C131X` is an ambiguous codon (`IS_NULL`, alternate base `x`), not a stop. A stop now matches a coding indel at that codon. An `ethA_LoF`, `Rv0678_LoF`, `pepQ_LoF`, or `deletion` row matches a frameshift or start-loss in that gene.
2. Coding indels had a null amino-acid column, so the truncation weight fell back to 1. The codon is now `(c. position - 1) // 3 + 1` when the amino-acid column is missing. An upstream coordinate stays missing.

Tests: `test_promoter_key_keeps_the_reference_base`, `test_indel_codon_uses_the_coding_coordinate`, `test_inha_upstream_is_named_on_fabg1_and_a_stop_is_a_codon`, `test_ambiguous_x_codon_is_not_a_stop`, `test_stop_and_lof_match_a_frameshift_not_an_ambiguous_codon`.

A synonymous branch in the call builder referred to a codon that had not been assigned. No synonymous row reached that branch: the rerun call counts are 8761 (ethionamide), 25689 (clofazimine) and 26119 (bedaquiline), and the post-fix feature tables have the same row counts. The fitted scores were not run a second time.

## What was not a bug

Clofazimine pooled B0 AUROC stays 0.4487349174367169. Within-lineage logistic B0 AUROC on the same rerun is 0.5452023856510109 (L2), 0.5103936311366651 (L3) and 0.500987895761907 (L4). Each is at least 0.5. The pooled value concatenates fold-specific probabilities that were not recalibrated to one another. The label is not inverted: L2 B0 is above 0.5 on the same labels whose L2 full-model AUROC is 0.3047120992851817. Bedaquiline within-lineage B0 AUROC values are also above 0.5. No score sign was flipped.

inhA and fabG1 are absent from the clofazimine and bedaquiline feature tables. They are not in `config/studyf.yaml` for those drugs. The `inha_fabg1_wild_type` count equals the lineage count. That is the planned call set.

`mmpR5` does not appear in the grade 1+2 strings. Those strings, and the mutation table, use `Rv0678`.

The de-leaked SOLO rule was not retuned. On the clofazimine L2 source it sees 1264 alleles, 304 with at least 5 carriers, 4 clade markers and 3 catalogued variants. 297 alleles have at least 5 carriers and fail the Fisher exact / odds-ratio gate. The registered thresholds do exclude almost every clofazimine variant. Catalogue membership is unchanged from the pre-audit run (3, 5, 4 and 6 variants on L2, L3, L4 and L1). The rule's pooled sensitivity stays 0.017994858611825194. That is the pre-registered gate, not a string-match error.

Minor-allele rows are not a missed amino-acid code. In the candidate genes they are `Z` or `minorindel` strings. `is_confident_call` rejects them. Confident calls dropped by the 0.75 frequency rule: 0, 0 and 0. Counts are in `outputs/stage11/leaky_reference.json` under `minor_notation`. Ethionamide has 1254 `IS_MINOR` rows and 135 `IS_NULL` rows. Clofazimine has 300 and 281. Bedaquiline has 333 and 299.

## Catalogue group 1+2 keys that match the cohort

A key matches when its exact token, its stop codon on a coding indel, its loss-of-function row, or its start-loss row hits at least one cohort call. The matched and absent strings are listed in `outputs/stage11/leaky_reference.json`. Pre-audit key-set sizes were 82, 17 and 31. Those were parsed tokens, not match counts. The post-audit denominator is the grade 1+2 catalogue row.

| Drug | grade 1+2 rows | matched | absent | unparsed | exact token | stop codon | LoF | start | sensitivity | specificity | called |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ETH | 84 | 35 | 49 | 0 | 16 | 16 | 2 | 1 | 0.8113604488078542 | 0.9232645819472167 | 1849 |
| CFZ | 19 | 9 | 10 | 0 | 6 | 1 | 2 | 0 | 0.07455012853470437 | 0.9905405405405405 | 113 |
| BDQ | 33 | 16 | 17 | 0 | 9 | 5 | 2 | 0 | 0.2601626016260163 | 0.9877792246819593 | 154 |

Distinct CRyPTIC tokens that hit any of those keys: 184 ethionamide, 35 clofazimine, 37 bedaquiline. That is not the catalogue-key count.

Matched ethionamide keys include `inhA_c.-777C>T`, `inhA_c.-770T>A`, `inhA_c.-770T>C`, `inhA_c.-770T>G`, `ethA_c.-7T>C`, `ethA_LoF`, `ethA_deletion` and `ethA_p.Met1?`. The absent ethionamide keys are stop codons with no coding indel at that codon, plus `inhA_c.-778A>G`. The absent clofazimine and bedaquiline keys are stop or missense strings with no matching call, including `Rv0678_p.Met1?` and several `atpE` substitutions. They are absent from the cohort, not renamed.

The audit was opened because the pre-audit sensitivities were far from WHO catalogue figures cited for overlapping data, about 0.75, 0.17 and 0.49. Those figures were not recomputed here. The post-audit reference sensitivities are the table above.

## Feature table

Model-feature call rows, after the confident-call and 0.75 filters. Synonymous rows are not in this table.

| Drug | gene | missense | frameshift | inframe indel | start loss | promoter |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| ETH | ethA | 1645 | 495 | 61 | 40 | 64 |
| CFZ | Rv0678 | 138 | 97 | 3 | 0 | 73 |
| CFZ | pepQ | 144 | 4 | 0 | 0 | 1 |
| CFZ | mmpL5 | 17801 | 58 | 6 | 1 | 0 |
| CFZ | atpE | 9 | 1 | 0 | 0 | 0 |
| CFZ | mmpS5 | 40 | 4 | 2 | 0 | 13 |
| BDQ | Rv0678 | 154 | 121 | 7 | 0 | 80 |
| BDQ | pepQ | 144 | 4 | 0 | 0 | 2 |
| BDQ | mmpL5 | 19099 | 60 | 6 | 1 | 0 |
| BDQ | atpE | 10 | 1 | 0 | 0 | 0 |

Rv0678, pepQ, mmpL5 and atpE frameshifts and indels are in the feature table. The pre-audit ethionamide missing-codon count was 495, the same as the ethA frameshift call-row count. After the codon formula the missing-codon count is 125 on every ethionamide fold, and all 125 are upstream ethA indels. Clofazimine and bedaquiline expert-gene truncating rows with no codon: 0 and 0. The pre-audit counts were 101 and 125.

## Before and after, pre-registered logistic contrast

Pooled L2+L3+L4. The before column is the figure printed at `studyF-dev`. The after column is this rerun. `passes` is the pre-specified conjunction. B0 AUROC did not move: the baseline does not use the codon weight, and the expert indicator is binary.

| Drug | | leaky sensitivity | B0 AUROC | full AUROC | Δsensitivity | ΔAUROC | ΔAUPRC | passes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ETH | before | 0.031556802244 | 0.841891680252 | 0.88396936064 | -0.0785413744741 | 0.042077680388 | 0.0183871913212 | 0 |
| ETH | after | 0.8113604488078542 | 0.8418916802517764 | 0.8875928600956108 | -0.02384291725105192 | 0.04570117984383437 | 0.029861500767750293 | 0 |
| CFZ | before | 0.0179948586118 | 0.448734917437 | 0.406813931541 | 0.0282776349614 | -0.0419209858959 | 0.0193159008462 | 0 |
| CFZ | after | 0.07455012853470437 | 0.4487349174367169 | 0.40243376409828846 | 0.02056555269922879 | -0.046301153338428436 | 0.020816147641061655 | 0 |
| BDQ | before | 0.0406504065041 | 0.519617496085 | 0.69694374746 | -0.162601626016 | 0.177326251375 | 0.00425860406846 | 0 |
| BDQ | after | 0.2601626016260163 | 0.5196174960848076 | 0.6789224608663997 | -0.17073170731707316 | 0.15930496478159217 | 0.005170370824444423 | 0 |

Ethionamide still fails. The AUROC and AUPRC gains now each clear 0.02 with a site-resample lower bound above 0. The sensitivity difference is still negative. Clofazimine still fails: the sensitivity point is below 0.03, the wild interval includes values below 0, and the AUROC difference is negative. Bedaquiline remains descriptive. Its sensitivity site interval lies below 0. Intervals and the other rungs are in `prereg/StudyF_DevResult.md`.

The protein-model claim stays dropped for ethionamide and kept for clofazimine. Tier 2 was not a reason to refit.

## Not pre-registered

Sensitivity at a less extreme specificity. Not a success metric. For a discrete score the walk stops at the last threshold that still meets the target, so the achieved specificity can stay above 0.90. The achieved specificity is the one in the table.

| Drug | rung | target | sensitivity | achieved specificity |
| --- | --- | --- | ---: | ---: |
| ETH | full | 0.90 | 0.8043478260869565 | 0.9004213794632956 |
| ETH | full | leaky-reference specificity | 0.7370266479663394 | 0.9233754712796629 |
| ETH | B0 | 0.90 | 0.7489481065918654 | 0.9313595032157906 |
| CFZ | full | 0.90 | 0.09768637532133675 | 0.9700450450450451 |
| CFZ | full | leaky-reference specificity | 0.04627249357326478 | 0.9905405405405405 |
| CFZ | B0 | 0.90 | 0.017994858611825194 | 0.9929054054054054 |
| BDQ | full | 0.90 | 0.36585365853658536 | 0.9673444856255634 |
| BDQ | full | leaky-reference specificity | 0.07317073170731707 | 0.98828007612942 |
| BDQ | B0 | 0.90 | 0.21951219512195122 | 0.9902834819192627 |

Clofazimine B0 does not have a threshold whose specificity is near 0.90. The rule itself already sits at specificity 0.9929054054054054, and lowering the threshold leaves that point. The same is true of bedaquiline B0.
