# Study C draft. Anatomy of lineage-transfer error

Status: **DRAFT — not registered.** This file needs guide approval. It is not a registration. No confirmatory Study C estimate was computed.

## Stage 5 null plan

The exploration plan was tagged `studyC-explore-plan` before the ceiling run. G0 failed for both drugs. No method is carried forward.

| Drug | G0 median ceiling gain | δ | G0 | Carried method |
|---|---:|---:|---|---|
| RIF | 0.0006823120147411311 | 0.005 | fail | none |
| INH | 0.003583794022500579 | 0.005 | fail | none |

SSX, KEB, HTM, LFR, and E8 were not run. The numbers are in `outputs/stage5/ceiling.json`. This draft stays estimation-only. It does not reopen AP-4, and it is not a rescue of Family A or of the Study B veto.

Study C is estimation only. It does not test an editor. A different edit space was the Stage 5 exploration. That exploration did not clear G0, so it is not a registered method.

## Question

Where does the unedited source model's Brier on a pseudo-target come from, and how much of that error sits in cells the editor is not allowed to touch?

## Estimands

On the outer (custodian) run, for each drug:

1. Decompose the unedited B0 Brier into calibration-in-the-large and a calibration slope, if the scored probabilities are retained. A slope was not stored in the Stage 3 pilot, so the dev disclosure below does not invent one.
2. The same Brier split by protected × resistant/susceptible cells, and by the editable stratum.
3. The share of the B0 Brier sum removed by C1 (the calibration arm), reported as a share, not as a test.

No p-value and no hypothesis test of E3, of the oracle, or of the LLM editor.

## What is confirmatory

The confirmatory estimates are the custodian's one-shot outer run, after registration and Freeze 1 final. That run is deferred. There is no custodian recipient and no age public key.

Any number computed on fold_L2, fold_L3, or fold_L4 source labels before registration is exploratory. This draft does not add one.

## What the developers have already seen

These figures are copied from the committed Stage 3 pilot, via `outputs/stage4/studyA_descriptive.json`, which reads `outputs/stage3/pilot_fold_L4.json`. They are not new estimates.

Fold_L4 source, rifampicin, pseudo-target L2, unedited B0:

| Cell | n | Mean Brier | Share of the Brier sum |
|---|---:|---:|---:|
| Resistant, protected | 1820 | 0.007908442163914661 | 0.10619643195412377 |
| Resistant, not protected | 27 | 0.8320608249091426 | 0.16575492209613107 |
| Susceptible, protected | 158 | 0.5686965960895967 | 0.6629569231245388 |
| Susceptible, not protected | 2064 | 0.0042743342337831745 | 0.06509172282520644 |

The largest share is susceptible isolates that carry a protected feature.

Fold_L4 source, isoniazid, pseudo-target L1, unedited B0:

| Cell | n | Mean Brier | Share of the Brier sum |
|---|---:|---:|---:|
| Resistant, protected | 150 | 0.038732299272454265 | 0.18981185863692462 |
| Resistant, not protected | 13 | 0.9107678128224372 | 0.3868208101274904 |
| Susceptible, protected | 49 | 0.1688965523267992 | 0.270380687732383 |
| Susceptible, not protected | 360 | 0.01300745139469206 | 0.15298664350320218 |

Resistant isolates with no protected feature are 13 rows and about 0.387 of the Brier sum. That cell is small and is not a test.

The developers have also seen the Stage 3 veto: both drugs are insufficient headroom under AP-4. Study C does not change that call.

## Analysis log

Family A is empty for Holm. Family B Holm runs only over H2 hypotheses that survive AP-11. That note belongs in the analysis log. It is not a Study C test.
