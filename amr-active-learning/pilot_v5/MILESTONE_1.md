# Milestone 1 — Days 1–2 checks + pilot-pair choice

Date: 25 Nov 2026 (IST). Box: 8 cores, 15.6 GiB RAM, no GPU, no sudo. Source-LOCO only;
no confirmatory target labels touched. Nobody contacted; no sign-ups.

## 1a. AMRFinderPlus 4.2.7 timing & RAM benchmark (db 2026-10-29.1, 1 thread)
Assemblies pulled from the BV-BRC public genome API (no login). 15 genomes (5 × 3 species).
Correct `--organism` per species. Real AMRFinderPlus (detects e.g. gyrA_S83L point mutation).

| Species (`--organism`) | n | warm-mean s/genome | peak RSS |
|---|---:|---:|---:|
| Escherichia | 5 | 25.0 (cold 71.3 dropped) | ~185 MB |
| Klebsiella_pneumoniae | 5 | 31.9 | ~185 MB |
| Staphylococcus_aureus | 5 | 11.8 | ~181 MB |

Peak worker RSS ≈ 185 MB ≪ 2.5 GiB. Warm-mean across species ≈ 23 s/genome.
Projected 8-way-parallel annotation of the ~14,508-genome six-pair union ≈ 11–12 h wall
(projection from this benchmark) → the 35 h 6-vs-8-pair gate is met; 8-pair branch feasible.

## 1b. BioProject / lab-field completeness audit
The Yu checkm metadata has no BioProject column, so the BV-BRC public genome API was
queried for the chosen pair (E. coli–ciprofloxacin), 194 genomes sampled:
- `bioproject_accession` populated: **78.4%** (just under the plan's 80% threshold).
- `sequencing_center` populated: 0%.
Per PLAN_v5 §3 item 3, with BioProject < 80% populated the confirmatory split is **by
genetic clusters only**, reporting BioProject overlap — which is what the pipeline does.

## 1c. Source-LOCO headroom screen (E. coli drug pairs)
Only E. coli has a local pangenome+SNP cache; K. pneumoniae / S. aureus feature matrices
are separate Mendeley datasets not present locally (logged blocker). Gates (PLAN_v5 §3):
zero-shot AUROC ∈ [0.58,0.88], nAUPRC ∈ [0.15,0.85], oracle gap ≥ 0.10. Within-clade oracle
is data-starved vs the larger cross-clade source model (reads negative); the augmented
(source + full target pool) oracle is the fairer AL ceiling and is reported too.

| Pair | zs AUROC | zs nAUPRC | within-clade gap | aug gap | AUROC✓ | nAUPRC✓ | passes |
|---|---:|---:|---:|---:|:--:|:--:|:--:|
| E. coli–ciprofloxacin | 0.875 | 0.674 | 0.081 | **0.172** | Y | Y | no (gap<0.10) |
| E. coli–trimethoprim | 0.907 | 0.822 | −0.215 | 0.017 | n | Y | no |
| E. coli–tobramycin | 0.863 | 0.723 | −0.039 | 0.039 | Y | Y | no |
| E. coli–ceftazidime | 0.894 | 0.827 | −0.145 | 0.019 | n | Y | no |
| E. coli–ampicillin | 0.952 | 0.936 | −0.100 | 0.006 | n | n | no |
| E. coli–amoxicillin_clavulanic_acid | 0.786 | 0.481 | −0.121 | 0.004 | Y | Y | no |
| E. coli–cefotaxime | 0.921 | 0.869 | −0.041 | −0.002 | n | n | no |

## Chosen pilot pair and why
**E. coli–ciprofloxacin (DEMONSTRATION pair).** No E. coli pair clears the pre-registered
oracle-gap headroom gate — every pair sits at/near the zero-shot transfer ceiling, exactly
as PLAN_v5 predicted (gene-mediated resistance transfers well across E. coli clades). Among
the pairs that pass the transfer-difficulty windows (AUROC and nAUPRC), ciprofloxacin has the
highest augmented headroom (0.172). So the mini-AL runs on it as a **pipeline shakedown**; the
AL-signal verdict is advisory, not a qualified go/no-go. A qualified verdict needs a pair with
real transfer headroom — most likely a non-E. coli species the plan names (K. pneumoniae–
gentamicin, S. aureus–erythromycin) or M. tuberculosis — which needs the user's OK to fetch
per-species Yu Mendeley feature data (public, no sign-up) or annotate assemblies at scale.

Caveat: under the pangenome-annotation catalogue proxy, ciprofloxacin's catalogue term is
near-inert (its resistance is chromosomal gyrA/parC, not accessory genes), so LICA ≈
coverage+EPIG on this pair. A gene-mediated drug would exercise the catalogue term fully.
