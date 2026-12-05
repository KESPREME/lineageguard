Study H locked scorer bundle.

Run from this directory:
  ./score.sh genotypes.csv --out scores.csv

Or:
  PYTHONPATH=. python3 scripts/score_external.py genotypes.csv --out scores.csv

The input is a genotype table. A phenotype column is refused.
Stage-1 calls are the column stage1, with values R and rule_negative.
score_fitch is the locked model f8509247. tau is -0.22517993338392062.

This bundle has no isolate phenotype table and no sealed labels.
outputs/stage6/inventory.json keeps gene coordinates only.
config/study.yaml keeps the loci block only.
data/raw/who/web_annex_b.bin is the WHO graded mutation list used as the
Stage-1 catalogue. The reference sequence is NC_000962.3.fasta.
lock.json stores the frozen tau, model hashes, and aggregate training
summaries. It is not an isolate phenotype table.

Python packages and the versions this bundle was run with are in
requirements.txt.
