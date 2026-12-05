# Study F development result

Post-audit rerun on the same development data. `sealed_files_opened` is false in `outputs/stage11/ETH.json`, `outputs/stage11/CFZ.json`, and `outputs/stage11/BDQ.json`. No file under `data/sealed` was opened. No outer prediction was written. Freeze 1 is not tagged. This pooled L2+L3+L4 result is a development result. It is not a sealed confirmation. It is not a clinical claim. Association is not causation.

The design was fixed in `prereg/StudyF_Plan.md` and `config/studyf.yaml` and tagged `studyF-plan` at `380c841100ae8320b56173faade998cef2f9da6b` before any Study F fit. The pre-audit development result is tag `studyF-dev` at `96d9606b9339a325d8ccc8bcc7f224810d184d8d`. Amendment A42 recorded the catalogue-match and indel-codon fixes before this rerun. The margins were not edited: sensitivity gain 0.03, AUROC gain 0.02, AUPRC gain 0.02. Ethionamide is the primary drug. Clofazimine is co-primary and uses the same margins. Bedaquiline is descriptive. A bedaquiline number is not an ethionamide or clofazimine success. L3 stays in the pool and is not judged alone.

Every post-audit metric below is copied from `outputs/stage11`. The before column is the figure printed in the `studyF-dev` result. The audit narrative is `prereg/StudyF_Audit.md`.

## Before and after

Same cohort, same margins, same de-leaked catalogue rule. The before column is the pre-audit logistic full-versus-B0 contrast. The after column is this rerun.

| Drug | | leaky sensitivity | B0 AUROC | full AUROC | Δsensitivity | ΔAUROC | ΔAUPRC | passes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ETH | before | 0.031556802244 | 0.841891680252 | 0.88396936064 | -0.0785413744741 | 0.042077680388 | 0.0183871913212 | 0 |
| ETH | after | 0.8113604488078542 | 0.8418916802517764 | 0.8875928600956108 | -0.02384291725105192 | 0.04570117984383437 | 0.029861500767750293 | 0 |
| CFZ | before | 0.0179948586118 | 0.448734917437 | 0.406813931541 | 0.0282776349614 | -0.0419209858959 | 0.0193159008462 | 0 |
| CFZ | after | 0.07455012853470437 | 0.4487349174367169 | 0.40243376409828846 | 0.02056555269922879 | -0.046301153338428436 | 0.020816147641061655 | 0 |
| BDQ | before | 0.0406504065041 | 0.519617496085 | 0.69694374746 | -0.162601626016 | 0.177326251375 | 0.00425860406846 | 0 |
| BDQ | after | 0.2601626016260163 | 0.5196174960848076 | 0.6789224608663997 | -0.17073170731707316 | 0.15930496478159217 | 0.005170370824444423 | 0 |

## Fixed choices

- Cohort: laboratory `BINARY_PHENOTYPE` from `data_build.labels.build_labels`, then `data_build.dedup.deduplicate`. The binary label is not replaced by an ECOFF call. ECOFF values stay the Stage 6 plate rule: ethionamide 4.0 mg/L, clofazimine 0.25 mg/L, bedaquiline 0.25 mg/L.
- Split: leave-one-lineage-out. For a target lineage the source is every other lineage, including L1. L1 is scored from L2+L3+L4 and is outside the primary pool. Each pooled isolate is scored