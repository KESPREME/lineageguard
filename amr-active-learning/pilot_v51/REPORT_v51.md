# LineageGuard-AL v5.1 run report (K. pneumoniae, S. aureus)

Plan: `PLAN_v5.1.md`, sha256 `497dec2ca73d287cae868072d585460afdeca1d50dd4243df6aea6e3748cfa59`, locked 2026-11-26 02:31:47 IST (lgal commit b8ec00b), before download.
Deviations: `v51/DEVIATIONS.md`. Plot: `pilot_v51/plots/screen_v51.png`. Raw: `pilot_v51/screen_v51.json`, `pilot_v51/screen_sensitivity_seed*.json`.

## Data verification

- Mendeley zs2mbjv7dn v3: 25/25 files downloaded, sha256 matched the Mendeley listing (`data/mendeley_kp_sa_fetch_log.json`). Result tarballs not fetched.
- Kp: Rtab 3,205 genomes x 73,561 genes (14,349 accessory kept, 0.01-0.99); VCF 3,205 samples, 364,832 sites (96,256 with MAF 0.02-0.98; top 20,000 kept).
- Sa: Rtab 3,796 genomes x 19,946 genes (6,061 kept); VCF 3,796 samples, 130,831 sites (36,888 variable; 20,000 kept).
- 15/15 Mendeley split tables byte-identical to the local AMR_prediction GitHub copies. Every R/S-labelled genome had features (0 dropped).

## Per-pair counts (clade_* rows only, R/S) and non-clade audit table

| pair | clade n (R/S) | eligible verified clades | training (R/S) | val (R/S) |
|---|---|---|---|---|
| kp:amikacin | clade_1:454 (389/65); clade_2:439 (64/375); clade_3:477 (97/380); clade_4:641 (36/605) | clade_1, clade_2, clade_3 | 343 (243/100) | 346 (31/315) |
| kp:cefepime | clade_1:393 (367/26); clade_2:350 (202/148); clade_3:313 (219/94); clade_4:521 (321/200) | clade_2, clade_3, clade_4 | 241 (223/18) | 298 (172/126) |
| kp:cefoxitin | clade_1:339 (303/36); clade_2:314 (116/198); clade_3:280 (71/209); clade_4:569 (406/163) | clade_2, clade_3, clade_4 | 207 (166/41) | 270 (75/195) |
| kp:gentamicin | clade_1:454 (170/284); clade_2:552 (252/300); clade_3:593 (351/242); clade_4:652 (426/226) | clade_1, clade_2, clade_3, clade_4 | 346 (229/117) | 461 (157/304) |
| kp:imipenem | clade_1:451 (352/99); clade_2:393 (92/301); clade_3:408 (66/342); clade_4:633 (204/429) | clade_1, clade_2, clade_3, clade_4 | 377 (281/96) | 362 (38/324) |
| kp:meropenem | clade_1:453 (357/96); clade_2:426 (100/326); clade_3:422 (84/338); clade_4:638 (214/424) | clade_1, clade_2, clade_3, clade_4 | 383 (286/97) | 346 (47/299) |
| kp:nitrofurantoin | clade_1:171 (169/2); clade_2:199 (119/80); clade_3:170 (103/67); clade_4:363 (312/51) | clade_4 | 87 (85/2) | 144 (86/58) |
| kp:piperacillin_tazobactam | clade_1:429 (180/249); clade_2:414 (129/285); clade_3:419 (144/275); clade_4:614 (260/354) | clade_1, clade_2, clade_3, clade_4 | 262 (90/172) | 385 (117/268) |
| kp:tetracycline | clade_1:310 (63/247); clade_2:268 (168/100); clade_3:255 (184/71); clade_4:541 (316/225) | clade_1, clade_2, clade_3, clade_4 | 145 (40/105) | 239 (140/99) |
| kp:tobramycin | clade_1:433 (418/15); clade_2:390 (240/150); clade_3:383 (264/119); clade_4:615 (298/317) | clade_2, clade_3, clade_4 | 283 (264/19) | 322 (179/143) |
| sa:cefoxitin | clade_1:137 (98/39); clade_2:132 (60/72); clade_3:186 (166/20); clade_4:260 (260/0) | none | 318 (202/116) | 83 (83/0) |
| sa:ciprofloxacin | clade_1:406 (185/221); clade_2:284 (23/261); clade_3:274 (87/187); clade_4:409 (406/3) | clade_1, clade_3 | 637 (112/525) | 133 (132/1) |
| sa:clindamycin | clade_1:339 (172/167); clade_2:175 (20/155); clade_3:92 (19/73); clade_4:137 (108/29) | clade_1 | 342 (81/261) | 1 (1/0) |
| sa:erythromycin | clade_1:507 (261/246); clade_2:373 (42/331); clade_3:298 (87/211); clade_4:416 (267/149) | clade_1, clade_2, clade_3, clade_4 | 767 (175/592) | 139 (64/75) |
| sa:methicillin | clade_1:196 (77/119); clade_2:224 (19/205); clade_3:168 (59/109); clade_4:342 (338/4) | none | 1030 (596/434) | 72 (62/10) |

All 4 clade_* values verified (within-clade median Hamming < between) on every pair.

## v5.1 headroom screen (locked: seed 11)

| pair | zs AUROC | zs nAUPRC | within gap | aug gap | pass (locked) | aug gap seeds 23/37/53/71 (descriptive) | would pass /4 |
|---|---|---|---|---|---|---|---|
| kp:amikacin | 0.726 | 0.365 | -0.016 | 0.062 | fail | 0.118 / 0.153 / 0.198 / 0.237 | 4 |
| kp:cefepime | 0.849 | 0.746 | 0.005 | 0.069 | fail | -0.040 / 0.171 / -0.045 / 0.028 | 1 |
| kp:cefoxitin | 0.630 | 0.401 | -0.007 | 0.087 | fail | 0.336 / 0.140 / 0.294 / 0.331 | 4 |
| kp:gentamicin | 0.912 | 0.798 | 0.040 | 0.078 | fail | 0.062 / 0.066 / 0.037 / 0.041 | 0 |
| kp:imipenem | 0.907 | 0.790 | -0.030 | -0.003 | fail | -0.001 / 0.089 / 0.048 / -0.005 | 0 |
| kp:meropenem | 0.892 | 0.640 | 0.181 | 0.191 | fail | 0.120 / 0.158 / 0.054 / 0.041 | 1 |
| kp:nitrofurantoin | - | - | - | - | not screenable: 1 eligible verified clades (<2) | - | - |
| kp:piperacillin_tazobactam | 0.559 | 0.119 | 0.113 | 0.080 | fail | 0.104 / 0.121 / 0.099 / 0.139 | 1 |
| kp:tetracycline | 0.836 | 0.785 | -0.068 | 0.009 | fail | 0.107 / 0.128 / 0.093 / 0.146 | 3 |
| kp:tobramycin | 0.863 | 0.762 | 0.053 | 0.072 | fail | -0.005 / 0.183 / 0.102 / 0.174 | 3 |
| sa:cefoxitin | - | - | - | - | not screenable: 0 eligible verified clades (<2) | - | - |
| sa:ciprofloxacin | 0.973 | 0.933 | 0.007 | 0.012 | fail | 0.010 / 0.044 / -0.000 / 0.041 | 0 |
| sa:clindamycin | - | - | - | - | not screenable: 1 eligible verified clades (<2) | - | - |
| sa:erythromycin | 0.980 | 0.905 | -0.049 | 0.024 | fail | -0.001 / 0.029 / 0.007 / 0.054 | 0 |
| sa:methicillin | - | - | - | - | not screenable: 0 eligible verified clades (<2) | - | - |

## Pilot

Not run. 0 of 11 screenable pairs passed the locked gate, and PLAN_v5.1 section 3 item 6 says no pilot is run then.
