# Stage 6 report

Dev screen of drugs other than rifampicin and isoniazid. No sealed file was opened. `data/custodian/seal.key` is still the 32-byte file that was already there. Raw tables were not modified. Studies A, B, and C for rifampicin and isoniazid stay nulls.

The minimum was written down before any resistant-isolate count: at least 30 resistant isolates in a source fold among L2, L3, and L4, and at least 10 in a pseudo-target. It is in `config/stage6_eligibility_rule.yaml`. The screen plan was tagged `stage6-screen-plan` before any fit.

## What was eligible

Ten drugs met the count rule, had a UKMYC ECOFF under the plate rule that reproduces the frozen rifampicin value 0.5 and isoniazid value 0.1, had a WHO name, had a Group 1 or Group 2 row, and had coordinates for every Group 1 or Group 2 gene: AMI, BDQ, CFZ, DLM, EMB, ETH, KAN, LEV, LZD, MXF.

PZA and CAP have catalogue rows and no phenotype rows. The phenotype file uses LEV, not LFX, and AMI, not AMK. PAS has 7038 rows and `BINARY_PHENOTYPE` is null on every one of them, so the Role 1 L1–L4 counts are 0 and 0. RFB has labels and the WHO name is UNVERIFIED, so it was not fit. The recomputed rifampicin and isoniazid deduplicated counts match the Stage 1 table (rifampicin L1 119/443, L2 1847/2222, L3 370/473, L4 1939/3790; isoniazid L1 163/409, L2 2289/1814, L3 405/463, L4 2635/3339). They were not fit.

Inventory file SHA-256 `0675148fa64289d26bd9711040db235be3b5e0d8a0158ab567705cb4a39c8bdf`.

## Gates

G0 is the Stage 5 5-fold SNP-cluster ceiling. The attenuation headroom is the common-space greedy oracle, the maximum over kappa in {0.1, 0.25, 0.5} and B in {5, 10, 20}. The SSX headroom is the Stage 5 greedy oracle. A drug is carried forward only when the median ceiling gain and the median in at least one action space are each at least that drug's delta.

Ethambutol is the only drug carried forward. Median ceiling gain 0.008505028012060219, median attenuation H 0.005042143946047489, median SSX gain 0.00978840523617766, delta 0.005, nine pseudo-targets. Ethionamide's SSX median is above its delta and its ceiling median is not, so it stops. Moxifloxacin's ceiling median is above 0.005 and both oracle medians are not, so it stops. Holm is not applied: one drug was carried forward.

Gate file SHA-256 `9f2f313763f0a433d779031b6aca8753136e2f3ac5dde28dd55e6f1dda10ba6b`. The gate runner recorded 1623.755845928 process seconds. Per-target rows are below and in `outputs/stage6/by_drug/`.

## Ethambutol editor

The prompts for the three fold_L4 pseudo-targets were hashed and committed in `a955fb5b6259fbd663dd5c8225727fa498a4733a` before any edit was written. The editor is this Grok 4.7 session. The training cut-off is UNVERIFIED. Three calls, inside the cap of 600. The action space is the Stage 5 SSX space: no scale of zero, no sign change, protected blocks not edited.

All proposed edits were accepted. No protected coefficient changed. Every accepted edit kept the sign rule. The median gain versus identity is -0.002641628201192292. The median gain versus E3 is -0.010299008495186196. Both are negative, so the realised edits did not beat identity or E3. They also sit below both oracles on every fold_L4 target.

| Fold | Lineage | Accepted | Gain vs identity | Gain vs E3 | Gain vs attenuation oracle | Gain vs SSX oracle | Sign safe | Protected change | Sensitivity margin | Specificity margin |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- |
| fold_L4 | L1, non-confirmatory | 14 | -0.004194966239537426 | -0.010299008495186196 | -0.012114281901597392 | -0.016635188682958997 | yes | no | no | yes |
| fold_L4 | L2 | 10 | -0.0009099396677054311 | 0.0012007627399057003 | -0.003480109087270894 | -0.00680003628896117 | yes | no | yes | yes |
| fold_L4 | L3 | 15 | -0.002641628201192292 | -0.013767569542259245 | -0.01643543709062112 | -0.020569180652803276 | yes | no | yes | no |

On L1 the source-locked sensitivity moved from 0.7323943661971831 to 0.676056338028169. On L3 the specificity moved from 0.8956661316211878 to 0.884430176565008. The margins are 0.02 and 0.01. L2 stayed inside both margins. E1 through E5 were scored on all nine dev pseudo-targets. Their gains versus identity are in `outputs/stage6/emb_editor.json`, SHA-256 `559a2ce03a619b5597642f07928a29ea8fec2e4f59d87de18e1b5cb337c21dc8`. On fold_L4 held against L2, every comparator gain versus identity is negative. On the other eight pseudo-targets the comparator gains versus identity are positive.

The dev oracle for ethambutol cleared the headroom gate. The realised editor did not realise that headroom.

## Addendum

`prereg/StudyC_EMB_Addendum_DRAFT.md` records this. It does not register a confirmatory claim. Rifampicin and isoniazid are unchanged.

## Tests, commits, tags

`PYTHONPATH=. python3 -m pytest -o addopts= -q` collected 90 tests and passed 90. The previous suite was 86. The four new tests are in `tests/test_stage6.py`. Tags used here: `stage6-screen-plan` on commit `b4c5d67d4faee6cf8304bf771e7035e8bb25e9a9`, and `freeze-studyC-rc2` on the commit that adds this report. `freeze-studyC-rc1` is unchanged and still the rifampicin and isoniazid null plan.

## Inventory, after the protocol dedup

Resistant and susceptible isolates. Where the protocol cohort was not built, the cell says so.

| Drug | Phenotype rows | ECOFF mg/L | WHO rows | Group 1 | Group 2 | L1 R/S | L2 R/S | L3 R/S | L4 R/S | Eligible |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- | --- |
| EMB | 21681 | 4.0 | 9509 | 10 | 3 | 71/467 | 1035/2797 | 162/623 | 762/4661 | True |
| PZA | 0 | UNVERIFIED | 3315 | 147 | 304 | not built | not built | not built | not built | False |
| LEV | 21681 | 1.0 | 4312 | 11 | 7 | 42/497 | 892/2915 | 172/624 | 478/5135 | True |
| MXF | 21681 | 1.0 | 4017 | 10 | 8 | 30/475 | 818/2909 | 91/655 | 420/4845 | True |
| AMI | 21685 | 1.0 | 3221 | 2 | 2 | 13/556 | 405/3465 | 27/785 | 237/5294 | True |
| KAN | 21684 | 4.0 | 3313 | 6 | 2 | 11/570 | 477/3498 | 33/828 | 409/5308 | True |
| CAP | 0 | UNVERIFIED | 2895 | 6 | 76 | not built | not built | not built | not built | False |
| ETH | 21681 | 4.0 | 4183 | 5 | 424 | 122/448 | 610/3289 | 49/780 | 767/4949 | True |
| BDQ | 21681 | 0.25 | 1836 | 18 | 128 | 4/533 | 59/3843 | 25/736 | 39/5404 | True |
| LZD | 21681 | 1.0 | 1169 | 1 | 9 | 16/519 | 53/3726 | 8/784 | 74/5182 | True |
| CFZ | 21683 | 0.25 | 2672 | 3 | 104 | 15/523 | 198/3455 | 35/646 | 156/4779 | True |
| DLM | 21683 | 0.12 | 1491 | 0 | 42 | 14/507 | 61/3632 | 17/718 | 48/4910 | True |
| RFB | 21682 | 0.12 | UNVERIFIED | UNVERIFIED | UNVERIFIED | 114/475 | 1873/2359 | 343/560 | 1714/4320 | False |
| PAS | 7038 | UNVERIFIED | UNVERIFIED | UNVERIFIED | UNVERIFIED | not built | not built | not built | not built | False |
| RIF | 21681 | 0.5 | 9681 | 28 | 121 | 119/443 | 1847/2222 | 370/473 | 1939/3790 | False |
| INH | 21682 | 0.1 | 9389 | 10 | 254 | 163/409 | 2289/1814 | 405/463 | 2635/3339 | False |

Codes with zero phenotype rows, other than PZA and CAP, are in the inventory JSON and are ineligible. The file uses LEV rather than LFX, and AMI rather than AMK.

## Gate medians

Delta is max(0.005, 5% of the median unedited source Brier). A pass is a median at least that large.

| Drug | n | Delta | Median ceiling gain | G0 | Median attenuation H | Attenuation | Median SSX gain | SSX | Carried |
| --- | ---: | ---: | ---: | --- | ---: | --- | ---: | --- | --- |
| AMI | 9 | 0.005 | 0.00010009888568411271 | False | 9.362267062056062e-05 | False | 0.0005803146710585405 | False | False |
| BDQ | 6 | 0.005 | 0.000591597007533023 | False | 0.0002780018737917004 | False | 0.0010017295437542597 | False | False |
| CFZ | 9 | 0.005 | 0.003864166780201444 | False | 0.001979994503078071 | False | 0.0023323326554727727 | False | False |
| DLM | 9 | 0.005 | 0.00037090221969227413 | False | 8.873541124937434e-05 | False | 0.0002891472462792904 | False | False |
| EMB | 9 | 0.005 | 0.008505028012060219 | True | 0.005042143946047489 | True | 0.00978840523617766 | True | True |
| ETH | 9 | 0.005316659573926244 | 0.0038508437001524287 | False | 0.004168568504102507 | False | 0.006759668499914329 | True | False |
| KAN | 9 | 0.005 | -0.0022911895715016836 | False | 0.00015483269247238904 | False | 0.0007729098282660517 | False | False |
| LEV | 9 | 0.005 | 0.0021310514354328167 | False | 0.0008866790259797128 | False | 0.0012176996561897233 | False | False |
| LZD | 7 | 0.005 | -2.612228272720965e-05 | False | 6.39627044374258e-06 | False | 0.00025087548238604887 | False | False |
| MXF | 9 | 0.005 | 0.006400572632073612 | True | 0.0017570322767399074 | False | 0.0012562619946285963 | False | False |

## Per-target gate values

Gain is Brier(B0) minus Brier(ceiling), or the oracle gain. An L1 row is non-confirmatory and is inside the median.

| Drug | Fold | Lineage | n | Resistant | Ceiling gain | Attenuation H | SSX gain |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| AMI | fold_L2 | L1 | 569 | 13 | -0.0068419679168726585 | 1.1412165720529888e-05 | 0.00019914425625139863 |
| AMI | fold_L2 | L3 | 812 | 27 | -0.0003807656508866518 | 5.2295717274553066e-05 | 0.000275588228300502 |
| AMI | fold_L2 | L4 | 5531 | 237 | 0.00010009888568411271 | 2.940166379020344e-05 | 0.00021289867862101484 |
| AMI | fold_L3 | L1 | 569 | 13 | -0.006551919857643605 | 0.00019021989504329137 | 0.00038965514810213216 |
| AMI | fold_L3 | L2 | 3870 | 405 | 0.0005461965442561355 | 6.538525757963931e-05 | 0.0005803146710585405 |
| AMI | fold_L3 | L4 | 5531 | 237 | 0.0015114249307023424 | 0.0009674340780991449 | 0.001365025470207077 |
| AMI | fold_L4 | L1 | 569 | 13 | -0.002258761503022271 | 0.0033093973325281356 | 0.004691433079958984 |
| AMI | fold_L4 | L2 | 3870 | 405 | 0.000274143557282152 | 9.362267062056062e-05 | 0.0008000555930840862 |
| AMI | fold_L4 | L3 | 812 | 27 | 0.0012654505275523174 | 0.0015922809658999604 | 0.0019860069896701932 |
| BDQ | fold_L2 | L3 | 761 | 25 | 0.0019164240200391092 | 0.0001678969876261309 | 0.0013864326897812668 |
| BDQ | fold_L2 | L4 | 5443 | 39 | 0.0017818252151784461 | 0.0007990516327916666 | 0.0012983741817363453 |
| BDQ | fold_L3 | L2 | 3902 | 59 | 0.0007276161559112201 | 7.003617489179798e-05 | 0.00041228935629747734 |
| BDQ | fold_L3 | L4 | 5443 | 39 | 0.0004555778591548258 | 0.0003881067599572699 | 0.0007050849057721742 |
| BDQ | fold_L4 | L2 | 3902 | 59 | 6.357299569388804e-05 | 8.803927850198866e-05 | 0.00041613842248791784 |
| BDQ | fold_L4 | L3 | 761 | 25 | -0.004210420644260172 | 0.0011811443616970042 | 0.004014133391509415 |
| CFZ | fold_L2 | L1 | 538 | 15 | 3.453429942345751e-05 | 0.0007002425920828934 | 0.0010786369419425942 |
| CFZ | fold_L2 | L3 | 681 | 35 | 0.000683902497608524 | 0.0005579425410105129 | 0.0013930438807414972 |
| CFZ | fold_L2 | L4 | 4935 | 156 | 0.0014772591002035207 | 0.001489220924554887 | 0.0016698081331423878 |
| CFZ | fold_L3 | L1 | 538 | 15 | 0.005795331117532894 | 0.0052763226006331855 | 0.005941901242408929 |
| CFZ | fold_L3 | L2 | 3653 | 198 | 0.004864837171372448 | 0.0031165066166761665 | 0.00239545290119772 |
| CFZ | fold_L3 | L4 | 4935 | 156 | 0.003864166780201444 | 0.002849922858064839 | 0.004330063506058052 |
| CFZ | fold_L4 | L1 | 538 | 15 | 0.00701733332590888 | 0.00544044067929109 | 0.006681178101149272 |
| CFZ | fold_L4 | L2 | 3653 | 198 | 0.004174168957310383 | 0.0017789819919350816 | 0.0022426812900817814 |
| CFZ | fold_L4 | L3 | 681 | 35 | 0.0014125300754958409 | 0.001979994503078071 | 0.0023323326554727727 |
| DLM | fold_L2 | L1 | 521 | 14 | 0.0005853832702507403 | 0.0004889272839801867 | 0.0007550926176154264 |
| DLM | fold_L2 | L3 | 735 | 17 | 0.0008309114535352408 | 8.873541124937434e-05 | 0.0013908572725705726 |
| DLM | fold_L2 | L4 | 4958 | 48 | 0.0001513637911665644 | 6.822615237674252e-05 | 0.0002891472462792904 |
| DLM | fold_L3 | L1 | 521 | 14 | 0.0004305616320510845 | 0.00017289065445249413 | 0.00021678371113202644 |
| DLM | fold_L3 | L2 | 3693 | 61 | -4.12333058231254e-05 | 0.00015333785171355377 | 0.00015320954427263875 |
| DLM | fold_L3 | L4 | 4958 | 48 | 0.00037090221969227413 | 9.02721594429022e-06 | 0.00015169383538978475 |
| DLM | fold_L4 | L1 | 521 | 14 | 0.000251007494856674 | 0.00018143410557205572 | 0.0004541911446020175 |
| DLM | fold_L4 | L2 | 3693 | 61 | 7.51981293595251e-05 | 4.046122702018248e-05 | 9.699212409258057e-05 |
| DLM | fold_L4 | L3 | 735 | 17 | 0.0004322305205847997 | 3.141893448321484e-05 | 0.0004892616685234982 |
| EMB | fold_L2 | L1 | 538 | 71 | 0.003188659426993097 | 0.0035023499970298078 | 0.00978840523617766 |
| EMB | fold_L2 | L3 | 785 | 162 | -0.018530501272518082 | 0.002456393631995679 | 0.006647322617775869 |
| EMB | fold_L2 | L4 | 5423 | 762 | -0.0025732874385793053 | 0.0007819691890898761 | 0.0016963423336962824 |
| EMB | fold_L3 | L1 | 538 | 71 | 0.005418208720532086 | 0.005271123283259328 | 0.010403378429747437 |
| EMB | fold_L3 | L2 | 3832 | 1035 | 0.009669809172336952 | 0.005042143946047489 | 0.008787589500419746 |
| EMB | fold_L3 | L4 | 5423 | 762 | 0.019607348272408967 | 0.01134215273329539 | 0.01293898544850891 |
| EMB | fold_L4 | L1 | 538 | 71 | 0.008505028012060219 | 0.007919315662059966 | 0.012440222443421571 |
| EMB | fold_L4 | L2 | 3832 | 1035 | 0.008568371099784672 | 0.002570169419565463 | 0.005890096621255739 |
| EMB | fold_L4 | L3 | 785 | 162 | 0.01402919535972108 | 0.013793808889428827 | 0.017927552451610984 |
| ETH | fold_L2 | L1 | 570 | 122 | -0.003122383539345297 | 0.004497253775865684 | 0.009306134448549025 |
| ETH | fold_L2 | L3 | 829 | 49 | 0.0021683751039830723 | 0.0023621111054861407 | 0.006637330312891751 |
| ETH | fold_L2 | L4 | 5716 | 767 | 0.0042971970961185185 | 0.0008357801098211048 | 0.0024487572461092955 |
| ETH | fold_L3 | L1 | 570 | 122 | -0.005923802252377444 | 0.004168568504102507 | 0.006759668499914329 |
| ETH | fold_L3 | L2 | 3899 | 610 | 0.0038508437001524287 | 0.0020287577591436845 | 0.0024525146738495207 |
| ETH | fold_L3 | L4 | 5716 | 767 | 0.008095445103608628 | 0.006500857946390187 | 0.008113347790169728 |
| ETH | fold_L4 | L1 | 570 | 122 | 0.001520076920306923 | 0.004290527700763061 | 0.007486338691041275 |
| ETH | fold_L4 | L2 | 3899 | 610 | 0.008530159708565993 | 0.004732325201639187 | 0.0053834791327910525 |
| ETH | fold_L4 | L3 | 829 | 49 | 0.0060144000049347085 | 0.003543139579707727 | 0.008136222595647426 |
| KAN | fold_L2 | L1 | 581 | 11 | -0.0062304634771635226 | 0.0001038311373279463 | 0.000548387511802171 |
| KAN | fold_L2 | L3 | 861 | 33 | -0.0028330864215402613 | 0.00012207124768553491 | 0.0004402517245776314 |
| KAN | fold_L2 | L4 | 5717 | 409 | 0.000740331635354842 | 3.8084755108677704e-05 | 0.0003007647599750918 |
| KAN | fold_L3 | L1 | 581 | 11 | -0.005120186226081088 | 0.0002824466010549146 | 0.0007338256550965053 |
| KAN | fold_L3 | L2 | 3975 | 477 | 0.0002212267114629629 | 0.00015483269247238904 | 0.0007729098282660517 |
| KAN | fold_L3 | L4 | 5717 | 409 | 0.001975189939092091 | 0.00040756208938620697 | 0.0008248783327945847 |
| KAN | fold_L4 | L1 | 581 | 11 | -0.0032562301954300443 | 0.0024625130878031583 | 0.003542695335684746 |
| KAN | fold_L4 | L2 | 3975 | 477 | 0.0009428975098804068 | 5.256477506364321e-05 | 0.0011249391094107705 |
| KAN | fold_L4 | L3 | 861 | 33 | -0.0022911895715016836 | 0.0016434311589456387 | 0.0018262253229603606 |
| LEV | fold_L2 | L1 | 539 | 42 | -0.0020031565899916587 | 0.0008866790259797128 | 0.0012176996561897233 |
| LEV | fold_L2 | L3 | 796 | 172 | 0.0032577047828091787 | 0.002728774257610374 | 0.0020822196075728217 |
| LEV | fold_L2 | L4 | 5613 | 478 | 0.0021425019319034205 | 0.0002867853257105882 | 0.0002903372895642978 |
| LEV | fold_L3 | L1 | 539 | 42 | -0.0007300878057087193 | 0.0011487721100420165 | 0.0015825115379022453 |
| LEV | fold_L3 | L2 | 3807 | 892 | 0.004755213465730754 | 0.0024186753891487986 | 0.0017219711162775528 |
| LEV | fold_L3 | L4 | 5613 | 478 | 0.0006574861653101706 | 0.0004249641169436942 | 0.0004890703821888998 |
| LEV | fold_L4 | L1 | 539 | 42 | 0.0021310514354328167 | 0.0007238262739478543 | 0.0011193101000691597 |
| LEV | fold_L4 | L2 | 3807 | 892 | 0.0066160950647290995 | 0.0041976535771669765 | 0.0029450060526527225 |
| LEV | fold_L4 | L3 | 796 | 172 | -0.004449576933562467 | 0.00032746049903551594 | 0.0007839279191291029 |
| LZD | fold_L2 | L1 | 535 | 16 | -0.0010720448651651074 | 8.815204861462381e-05 | 0.00025087548238604887 |
| LZD | fold_L2 | L4 | 5256 | 74 | 0.00029283388587494387 | 3.393106392180628e-06 | 7.165763937364705e-06 |
| LZD | fold_L3 | L1 | 535 | 16 | -0.0012070360063198074 | 5.257870089795877e-05 | 0.00037686844165372296 |
| LZD | fold_L3 | L2 | 3779 | 53 | 0.0005043926472195204 | 0.0003222141407036531 | 0.0003686156874243788 |
| LZD | fold_L3 | L4 | 5256 | 74 | 0.0004581134424602347 | 6.39627044374258e-06 | 1.3959577654836311e-05 |
| LZD | fold_L4 | L1 | 535 | 16 | -0.0010814388877110233 | 5.131496651947232e-06 | 0.00028381917320285943 |
| LZD | fold_L4 | L2 | 3779 | 53 | -2.612228272720965e-05 | 3.8785753674313445e-06 | 1.3271697913262367e-05 |
| MXF | fold_L2 | L1 | 505 | 30 | 0.0046942558807452 | 0.000365245468602636 | 0.0008726153601459272 |
| MXF | fold_L2 | L3 | 746 | 91 | 0.009953361596774186 | 0.003008655469812986 | 0.0049641479620776766 |
| MXF | fold_L2 | L4 | 5265 | 420 | 0.01558745600178529 | 0.0017570322767399074 | 0.0009978832644373034 |
| MXF | fold_L3 | L1 | 505 | 30 | 0.0060005296451719585 | 0.0005411886366588278 | 0.0011419212369147974 |
| MXF | fold_L3 | L2 | 3727 | 818 | 0.0026661192119155352 | 0.0018549765420408995 | 0.0015962002103918765 |
| MXF | fold_L3 | L4 | 5265 | 420 | 0.0012365813697821845 | 0.00023602290835825906 | 0.00031037944690865196 |
| MXF | fold_L4 | L1 | 505 | 30 | 0.006400572632073612 | 0.0009747809144180775 | 0.0012562619946285963 |
| MXF | fold_L4 | L2 | 3727 | 818 | 0.03244166567193895 | 0.004897008435822067 | 0.002772318316890496 |
| MXF | fold_L4 | L3 | 746 | 91 | 0.009776177276051526 | 0.0017911102292508738 | 0.0023339006660794137 |
