# Stage 5 report

DEV-ONLY. Studies A and B stay nulls. No sealed file was opened. `data/custodian/seal.key` is still in place (32 bytes; the contents were not read). The age recipient was recorded and was not used to re-seal.

Under a pre-registered ordered gate, no source-only method in these feature spaces reached δ for RIF or for INH. G0 failed for both drugs, so SSX, KEB, HTM, LFR, and E8 were not run. There is no realised edit to compare with identity, E3, or the oracle. Those comparisons are not computed.

## 0. What was frozen first

Tag `studyC-explore-plan` points at commit `4d814d57785c9dbe6f6cd8dfc238f23d77f8dd97`. The tag object is `d689b081364907a3e4c5c02074d3c13d2742a5f4`. The plan is `prereg/StudyC_Exploration_Plan.md` and `config/studyC_exploration.yaml`. A23 records it. The custodian age recipient `age1lmcpuc3afvpr0thk94ly05r0swjzwf730jp2037n9n6tnqyxm56q7w4adl` is in that config. The holder is the user's assistant, acting on the guide's instruction relayed by the user on 11 Nov 2026. That holder is not independent of the analysts. `config/custodian_recipient.txt` was not written.

## 1. G0, the ceiling

`outputs/stage5/ceiling.json`, SHA-256 `de681861817f399566cc29f55f5d8c50780f9023096f4cc8b07c92859c3dcfe4`.

The ceiling is a 5-fold 12-SNP-cluster cross-fit of the same elastic-net logistic family, in the source feature space, with C chosen by 3-fold inner cluster CV from {0.1, 1, 10}. Every target had zero unscored rows. B0 on each row matches the common-space unedited Brier in `outputs/stage3/veto.json`.

| Drug | Pseudo-targets | Median gain | δ | G0 |
|---|---:|---:|---:|---|
| RIF | 6 | 0.0006823120147411311 | 0.005 | fail |
| INH | 9 | 0.003583794022500579 | 0.005 | fail |

Gain is Brier(B0) − Brier(ceiling) on the cross-fitted rows. Positive means the ceiling has the lower Brier.

| Drug | Fold | Lineage | n | B0 | Ceiling | Gain | REL | Slope | CITL | R_notprot n | Addressable share |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RIF | L4 | L2 | 4069 | 0.03330923938352329 | 0.03119281800464544 | 0.002116421378877846 | 0.0017389037591554104 | 1.1018661438531074 | 0.03747967138093272 | 27 | 0.2222222222222222 |
| RIF | L4 | L3 | 843 | 0.040077543318471145 | 0.040769425542654635 | −0.000691882224183489 | 0.00193416994624105 | 1.030430900792123 | −0.02152087482329401 | 11 | 0.18181818181818182 |
| RIF | L2 | L3 | 843 | 0.03674444064549634 | 0.04077964252397586 | −0.0040352018784795204 | 0.000956467958454259 | 1.027832831099768 | −0.008753624807288196 | 11 | 0.18181818181818182 |
| RIF | L2 | L4 | 5729 | 0.03949621339653631 | 0.03748244012110617 | 0.0020137732754301405 | 0.0018596999256497175 | 1.056833135793526 | 0.041899330306573834 | 69 | 0.15942028985507245 |
| RIF | L3 | L2 | 4069 | 0.03017608788120599 | 0.03082523712715387 | −0.0006491492459478783 | 0.00024856969165382257 | 1.0490774821833089 | 0.008586104739898626 | 20 | 0.15 |
| RIF | L3 | L4 | 5729 | 0.03628328630502187 | 0.03367494154520908 | 0.0026083447598127876 | 0.0017182956835655122 | 0.991767732385824 | 0.03884787481951152 | 34 | 0.0 |
| INH | L4 | L1 | 572 | 0.05351125878262608 | 0.04762000104527209 | 0.005891257737353994 | 0.0014432420204780856 | 0.9668450350578074 | 0.018918433486152908 | 13 | 1.0 |
| INH | L4 | L2 | 4103 | 0.02977307501020309 | 0.028896498119329678 | 0.0008765768908734137 | 0.0020544384061027764 | 1.206754743360328 | −0.0040968082158877595 | 81 | 1.0 |
| INH | L4 | L3 | 868 | 0.034400997902864876 | 0.032816013046174854 | 0.001584984856690022 | 0.0007564006984658857 | 1.0787522899099178 | −0.004146751779846469 | 22 | 0.9545454545454546 |
| INH | L2 | L1 | 572 | 0.050256515005668856 | 0.04663238200822919 | 0.0036241329974396677 | 0.0010837511961945788 | 0.9625023395773663 | 0.013526000098184221 | 13 | 1.0 |
| INH | L2 | L3 | 868 | 0.03745252668181209 | 0.033868732659311514 | 0.003583794022500579 | 0.0018902892518957344 | 0.9271415634288734 | −0.008305126254152917 | 22 | 0.9545454545454546 |
| INH | L2 | L4 | 5974 | 0.03623013974877331 | 0.028887212339237852 | 0.007342927409535457 | 0.0046945798331831864 | 1.480883016435713 | 0.04715846080540492 | 127 | 0.33858267716535434 |
| INH | L3 | L1 | 572 | 0.04572054515733301 | 0.04663238200822919 | −0.0009118368508961791 | 0.002382474178695001 | 0.9501543740834955 | 0.018989976035052147 | 13 | 1.0 |
| INH | L3 | L2 | 4103 | 0.028296239983746672 | 0.028960778639093063 | −0.000664538655346391 | 0.0012801225575347036 | 0.9228058141215327 | −0.0022879662461644523 | 80 | 1.0 |
| INH | L3 | L4 | 5974 | 0.03572344453845015 | 0.028876186174469267 | 0.0068472583639808855 | 0.003902923706377102 | 1.2417029380065148 | 0.04735209708279964 | 126 | 0.3253968253968254 |

Median reliability from this file is 0.0017285997213604613 for RIF and 0.0018902892518957344 for INH. Every calibration slope above is finite. None is UNKNOWN. Median addressable share of R_notprot is 0.17061923583662714 for RIF and 1.0 for INH. The INH median is 1.0 because five of the nine shares are 1.0. Two INH targets, both with L4 held out as the pseudo-target from the other folds, are 0.33858267716535434 and 0.3253968253968254. RIF fold_L3 pseudo-target L4 has addressable share 0.0 (34 resistant isolates with no protected feature, none carrying an eligible non-silent rpoB column).

The Stage 4 panel's stored reliability medians, 0.00355 for RIF and 0.00534 for INH, come from `outputs/stage4/studyA_descriptive.json` and are not the G0 input. Both of those stored medians are also below or, for INH, only just at δ. This run's decomposition is a new calculation on the same B0 probabilities' footing as `veto.json`.

## 2. Gates that were not reached

G1, G2, and G3 were not computed. There is no SSX oracle headroom, no KEB grid, no HTM quadrature, no LFR prevalence, and no E8 comparator. Safety sensitivity and specificity were not computed. The forking-paths log is `outputs/stage5/forking_paths.json`.

G-SSX was not called. Grok calls used: 0. The training cut-off remains UNVERIFIED. The prompt templates were committed in the plan commit and were not filled with a pack.

## 3. Budget

`outputs/stage5/budget_log.json`. Instrumented ceiling-fit process time: 20.107415776999996 seconds. Grok calls: 0. Candidates started: G0 only. The cap is 48 CPU-hours and 600 Grok calls.

## 4. The null, and the descriptive findings

The null, for each drug: under the pre-registered ordered gate, no source-only method in these feature spaces reached δ. The only gate value is G0, and it failed. SSX through E8 have no G1–G3 values because they were not run.

What the ceiling shows, labelled DEV-ONLY, descriptive, and not a method result:

- For RIF, a target-trained cross-fit does not clear δ on the median (0.0006823120147411311). The reliability median in this file is 0.0017285997213604613. The addressable share of resistant isolates with no protected feature is low (median 0.17061923583662714). Stage 4 had already placed most of the RIF Brier in susceptible isolates that carry a protected feature. This run does not re-estimate that cell table and does not demonstrate a cause for the disagreement.
- For INH, the median ceiling gain is 0.003583794022500579, still below δ, even though the median addressable share is 1.0. Presence of an eligible column is not the same thing as a cross-fitted gain of δ.
- Three INH gains exceed δ: fold_L2 pseudo-target L4, 0.007342927409535457; fold_L3 pseudo-target L4, 0.0068472583639808855; fold_L4 pseudo-target L1, 0.005891257737353994. Fold_L4 L1 stays non-confirmatory. No confidence interval is attached. A bootstrap of the ceiling was not in the frozen plan, so the interval is UNKNOWN. These three numbers did not change the median gate.
- Calibration slopes on B0 are listed in the table. They are descriptive.

Studies A and B stay nulls. Family A remains untested. Study B remains H2-d for both drugs. Nothing here is a clinical claim, and nothing here is a cause.

## 5. Tests

`PYTHONPATH=. python3 -m pytest -q` collected 86 tests, failed 0, and exited 0. The previous suite was 73. `tests/test_stage5.py` adds the Stage 5 acceptance checks, including one extra clock check, so the new file contributes 13 tests.

## 6. What remains outside this run

The draft Study C stays estimation-only (`prereg/StudyC_Preregistration_DRAFT.md`). It is not registered. There is no `studyC-freeze` tag, because no drug passed G0–G3. The tag on this null plan is `freeze-studyC-rc1`.

Still deferred: an independent custodian, the key transition, a re-seal, and any sealed outer run. The recorded recipient is not independent of the analysts, and this run did not use it.
