# Bridge gate pre-specification (written 2026-11-14 21:08 IST before any bridge sample was run)

Set: bridge_manifest.csv (100 CRyPTIC isolates, genotype-only selection, seed 20261114; strata A 8 large ethA deletions, B 12 ethA small indels, C 60 ethA/fabG1/inhA carriers, D 20 random; pilot bridge isolates excluded).
Truth: CRyPTIC v3.4.1 MUTATIONS (non-null, non-minor rows) and PREDICTIONS (ETH, WHO-UCN-GTB-PCI-2023.5).
Pipeline: /workspace/tg/run_batch.py, depth cap 60x, unchanged after this file.

Isolates that fail processing are reported and count as failures for G2 (denominator stays 100).

G1 per-variant concordance >= 99% over >= 300 compared variants.
  Compared set = union of CRyPTIC calls and our calls in: target genes ethA, ethR, fabG1, inhA, mshA (coding + promoter windows ethA/ethR -38, fabG1 -100, inhA -18, mshA -100)
  plus coding regions of 23 panel genes (katG rpoB rpoC embB embA embC gyrA gyrB pncA rpsL ahpC Rv0678 eis tlyA ubiA atpE rplC pepQ ddn fbiA fgd1 Rv2983 gid).
  Reason for the panel: CRyPTIC lists only 169 target-gene variants for these 100 isolates (counted from MUTATIONS before the run), below the 300 floor.
  Excluded from G1: CRyPTIC large deletions (del_x, or deletions >= 50 bp; these are G3), and our calls at positions CRyPTIC marks null (X) or minor (Z/z), which are counted and reported.
  Match: SNP/MNP/promoter names exact; indels exact, else same gene+type+length within 10 nt.
  Concordance = matched / (matched + ours-only + CRyPTIC-only). Target-gene-only concordance reported as secondary (no floor).
G2 WHO ETH prediction agreement >= 99/100: our R/S/U from the CRyPTIC EFFECTS ETH map (3,345 mutations), unseen ethA stop/frameshift/large deletion = R, unseen synonymous = S, other unseen = U; R > U > S. Compared with CRyPTIC PREDICTIONS ETH.
G3 every CRyPTIC large ethA deletion (del_x or deletion >= 50 bp in ethA incl. promoter) detected: our large-deletion rule call in ethA, or our ethA deletion indel >= 50 bp.
PASS = G1 and G2 and G3.
