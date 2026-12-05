# v8_dev data-access log
- 2026-12-03 ~17:47 IST: a `head` on data/mendeley_kp/train_test_split_tobramycin.tsv printed its first data row, exposing the `split` (clade_k) value of ONE genome (573.12900 -> clade_3). Accidental; not used by any script or result; not repeated. All later reads of that file use usecols=['genome_id','SIR'].
