# Novelty audit log — LineageGuard-AL

Compiled 21 Nov 2026 (IST) from the saved files in `lit/audit/`. No search was re-run for this log; one extra metadata/abstract lookup was made on 21 Nov 2026 08:31 IST (`closest_abstracts.txt`, OpenAlex) for papers whose abstracts were not saved. Hit counts are copied from `log_*.txt` / `res_*.json`. Run times converted from the UTC stamps in each JSON.

## 1. Sources and status

| Source | Run (IST) | Queries | Status |
|---|---|---|---|
| PubMed (NCBI E-utilities esearch, field [tiab]) | 15 Nov 2026 18:54 IST | 16 (T1a–T4b, C1–C6) | OK, 16/16 |
| Europe PMC REST (TITLE/ABSTRACT fields; covers MEDLINE/PubMed + PMC) | 15 Nov 2026 18:54 IST | 16 (T1a–T4b, C1–C6) | OK, 16/16 |
| bioRxiv/medRxiv preprints via Europe PMC (SRC:PPR) | 15 Nov 2026 18:54 IST | 16 (T1a–T4b, C1–C6) | OK, 16/16 |
| arXiv API (all: fields) | 15 Nov 2026 18:54 IST | 16 (T1a–T4b, C1–C6) | OK, 16/16 |
| Crossref works API (query.bibliographic, relevance-ranked) | 15 Nov 2026 18:54 IST | 16 (T1a–T4b, C1–C6) | Ran 16/16, but counts are relevance-ranked totals (whole index matches any term) — **not meaningful as hit counts**; only top-15 titles were screened |
| OpenAlex works API (search=) | 15 Nov 2026 18:54 IST | 16 (T1a–T4b, C1–C6) | Ran 16/16; full-text relevance search, counts inflated the same way; top-15 screened |
| Semantic Scholar Graph API /paper/search | 17 Nov 2026 18:02 IST | 16 (T1a–T4b, C1–C6) | **Partial: 1/16** (T1a only); T1b–C6 failed with HTTP 429 rate limiting |
| Round 2 (PubMed, Europe PMC, OpenAlex, OpenAlex forward-citation) | 15 Nov 2026 ~18:56 IST (file mtime; no UTC stamp saved) | 16 | OK (`res_round2.json`) |
| Round 3 (arXiv `abs:` fields, Europe PMC) | 15 Nov 2026 ~18:57 IST (file mtime) | 10 | OK (`res_round3.json`) |
| **Google Scholar** | 15 Nov 2026 ~18:54 IST | 1 attempted | **Not reached.** `gs1.html` is Google's "We're sorry… automated queries" block page. **Not searched systematically.** |
| **IEEE Xplore** | 15 Nov 2026 ~18:54 IST | 1 attempted | **Not reached.** `ieee1.json`/`ieee2.html` are the "IEEE Xplore – Unable to Load Page" shell; no records returned. **Not searched systematically.** IEEE papers were found only indirectly via Crossref/OpenAlex (e.g., Wu 2010 BIBE, Nashaat 2018 BigData). |
| Scopus / Web of Science | — | 0 | Not attempted (subscription; no sign-up allowed). |
| Conference proceedings (NeurIPS/ICML/ICLR/RECOMB/ISMB/BIBM) | — | — | Not searched directly; partly covered by arXiv, Crossref and OpenAlex indexing. |

## 2. Query strings and hit counts (round 1)

Keyword strings (used for Crossref, OpenAlex, Semantic Scholar), Boolean strings for PubMed and Europe PMC, and arXiv term lists, verbatim from `audit.py`.

### T1a (theme T1)
- Keyword: `active learning antimicrobial resistance genome prediction`
- PubMed: `"active learning"[tiab] AND (antimicrobial[tiab] OR antibiotic[tiab] OR "drug resistance"[tiab]) AND (genom*[tiab] OR sequencing[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:antimicrobial OR ABSTRACT:antibiotic OR ABSTRACT:"drug resistance") AND (ABSTRACT:genom* OR ABSTRACT:sequencing)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'antimicrobial resistance']`
- Hits: pubmed=2; epmc=3; biorxiv_epmc=1; arxiv=0; crossref=5202134; openalex=16737; s2=3887

### T1b (theme T1)
- Keyword: `active learning antimicrobial susceptibility testing whole genome sequencing`
- PubMed: `"active learning"[tiab] AND ("susceptibility testing"[tiab] OR "phenotypic testing"[tiab] OR "AST"[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:"susceptibility testing" OR ABSTRACT:"phenotypic testing")` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'susceptibility']`
- Hits: pubmed=0; epmc=0; biorxiv_epmc=0; arxiv=13; crossref=4885066; openalex=7662; s2=FAILED (HTTP Error 429: )

### T1c (theme T1)
- Keyword: `active learning tuberculosis drug resistance mutations`
- PubMed: `"active learning"[tiab] AND (tuberculosis[tiab] OR mycobacter*[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:tuberculosis OR ABSTRACT:mycobacter*)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'tuberculosis']`
- Hits: pubmed=10; epmc=8; biorxiv_epmc=2; arxiv=1; crossref=5310463; openalex=10697; s2=FAILED (HTTP Error 429: )

### T1d (theme T1)
- Keyword: `active learning genotype phenotype pathogen label acquisition`
- PubMed: `"active learning"[tiab] AND (genotype[tiab] OR genotypic[tiab]) AND (phenotype[tiab] OR phenotypic[tiab]) AND (bacteri*[tiab] OR virus[tiab] OR viral[tiab] OR pathogen*[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:genotyp*) AND (ABSTRACT:phenotyp*) AND (ABSTRACT:bacteri* OR ABSTRACT:viral OR ABSTRACT:pathogen*)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'genotype', 'phenotype']`
- Hits: pubmed=0; epmc=0; biorxiv_epmc=0; arxiv=1; crossref=3748485; openalex=6672; s2=FAILED (HTTP Error 429: )

### T2a (theme T2)
- Keyword: `phylogeny-aware active learning batch selection`
- PubMed: `"active learning"[tiab] AND (phylogen*[tiab] OR clade*[tiab] OR lineage*[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:phylogen* OR ABSTRACT:clade* OR ABSTRACT:lineage*)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'phylogenetic']`
- Hits: pubmed=10; epmc=16; biorxiv_epmc=6; arxiv=1; crossref=3974735; openalex=771; s2=FAILED (HTTP Error 429: )

### T2b (theme T2)
- Keyword: `phylogenetic diversity selection isolates for phenotyping`
- PubMed: `(phylogen*[tiab]) AND ("representative" [tiab] OR "subsampling"[tiab] OR "selection of isolates"[tiab]) AND (phenotyp*[tiab]) AND (bacteri*[tiab]) AND ("machine learning"[tiab] OR prediction[tiab])`
- Europe PMC: `(ABSTRACT:phylogen*) AND (ABSTRACT:"representative isolates" OR ABSTRACT:subsampling OR ABSTRACT:"isolate selection") AND (ABSTRACT:phenotyp*) AND (ABSTRACT:"machine learning" OR ABSTRACT:prediction)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['phylogenetic', 'subsampling', 'phenotype']`
- Hits: pubmed=6; epmc=4; biorxiv_epmc=1; arxiv=0; crossref=1063275; openalex=52180; s2=FAILED (HTTP Error 429: )

### T3a (theme T3)
- Keyword: `knowledge-guided active learning rule disagreement sample selection`
- PubMed: `"active learning"[tiab] AND ("knowledge"[tiab] OR "rule-based"[tiab] OR "expert rules"[tiab] OR mechanistic[tiab]) AND (disagree*[tiab] OR inconsisten*[tiab] OR violat*[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:knowledge OR ABSTRACT:"rule-based" OR ABSTRACT:mechanistic) AND (ABSTRACT:disagree* OR ABSTRACT:inconsisten* OR ABSTRACT:violat*)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'knowledge', 'rule']`
- Hits: pubmed=41; epmc=44; biorxiv_epmc=7; arxiv=25; crossref=5169253; openalex=69566; s2=FAILED (HTTP Error 429: )

### T3b (theme T3)
- Keyword: `resistance mechanism catalogue discordance prioritise isolates phenotypic testing`
- PubMed: `(discordan*[tiab]) AND ("whole genome sequencing"[tiab] OR WGS[tiab]) AND ("susceptibility"[tiab]) AND (prioriti*[tiab] OR "targeted"[tiab] OR "reflex"[tiab])`
- Europe PMC: `(ABSTRACT:discordan*) AND (ABSTRACT:"whole genome sequencing" OR ABSTRACT:WGS) AND (ABSTRACT:susceptibility) AND (ABSTRACT:prioriti* OR ABSTRACT:reflex)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['discordance', 'genome', 'susceptibility']`
- Hits: pubmed=16; epmc=5; biorxiv_epmc=0; arxiv=0; crossref=2291299; openalex=31; s2=FAILED (HTTP Error 429: )

### T4a (theme T4)
- Keyword: `active learning distribution shift bacterial genomic prediction`
- PubMed: `"active learning"[tiab] AND ("distribution shift"[tiab] OR "domain shift"[tiab] OR "covariate shift"[tiab] OR "domain adaptation"[tiab]) AND (genom*[tiab] OR bacteri*[tiab] OR microb*[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:"distribution shift" OR ABSTRACT:"domain shift" OR ABSTRACT:"covariate shift" OR ABSTRACT:"domain adaptation") AND (ABSTRACT:genom* OR ABSTRACT:bacteri* OR ABSTRACT:microb*)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'distribution shift', 'genomic']`
- Hits: pubmed=1; epmc=1; biorxiv_epmc=0; arxiv=0; crossref=5357565; openalex=18764; s2=FAILED (HTTP Error 429: )

### T4b (theme T4)
- Keyword: `antimicrobial resistance prediction lineage shift domain adaptation population structure`
- PubMed: `("antimicrobial resistance"[tiab]) AND ("machine learning"[tiab]) AND ("population structure"[tiab] OR lineage*[tiab]) AND (generali*[tiab] OR "out-of-distribution"[tiab] OR "domain adaptation"[tiab] OR "distribution shift"[tiab])`
- Europe PMC: `(ABSTRACT:"antimicrobial resistance") AND (ABSTRACT:"machine learning") AND (ABSTRACT:"population structure" OR ABSTRACT:lineage*) AND (ABSTRACT:"out-of-distribution" OR ABSTRACT:"domain adaptation" OR ABSTRACT:"distribution shift")` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['antimicrobial resistance', 'population structure']`
- Hits: pubmed=7; epmc=0; biorxiv_epmc=0; arxiv=1; crossref=5267963; openalex=3497; s2=FAILED (HTTP Error 429: )

### C1 (theme C)
- Keyword: `selective phenotyping genetic mapping design`
- PubMed: `"selective phenotyping"[tiab]`
- Europe PMC: `ABSTRACT:"selective phenotyping" OR TITLE:"selective phenotyping"` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['selective phenotyping']`
- Hits: pubmed=23; epmc=31; biorxiv_epmc=1; arxiv=7; crossref=4069274; openalex=152834; s2=FAILED (HTTP Error 429: )

### C2 (theme C)
- Keyword: `training population optimization genomic selection population structure CDmean`
- PubMed: `("training population"[tiab] OR "training set"[tiab]) AND (optimi*[tiab]) AND ("genomic selection"[tiab] OR "genomic prediction"[tiab])`
- Europe PMC: `(ABSTRACT:"training population" OR ABSTRACT:"training set") AND ABSTRACT:optimi* AND (ABSTRACT:"genomic selection" OR ABSTRACT:"genomic prediction")` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['training population', 'genomic selection']`
- Hits: pubmed=114; epmc=129; biorxiv_epmc=20; arxiv=2; crossref=5092402; openalex=81; s2=FAILED (HTTP Error 429: )

### C3 (theme C)
- Keyword: `active learning genomic selection which individuals to phenotype`
- PubMed: `"active learning"[tiab] AND ("genomic selection"[tiab] OR "genomic prediction"[tiab] OR GWAS[tiab] OR "association study"[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:"genomic selection" OR ABSTRACT:"genomic prediction" OR ABSTRACT:GWAS OR ABSTRACT:"association stud*")` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'genomic selection']`
- Hits: pubmed=1; epmc=3; biorxiv_epmc=2; arxiv=0; crossref=4343505; openalex=68259; s2=FAILED (HTTP Error 429: )

### C4 (theme C)
- Keyword: `phylogenetic paired comparison bacterial GWAS sister isolates discordant`
- PubMed: `(bacteri*[tiab]) AND (GWAS[tiab] OR "genome-wide association"[tiab]) AND ("paired"[tiab] OR "sister"[tiab] OR "matched pairs"[tiab] OR convergen*[tiab]) AND (phylogen*[tiab])`
- Europe PMC: `(ABSTRACT:bacteri*) AND (ABSTRACT:GWAS OR ABSTRACT:"genome-wide association") AND (ABSTRACT:paired OR ABSTRACT:sister OR ABSTRACT:convergen*) AND ABSTRACT:phylogen*` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['bacterial', 'GWAS', 'phylogenetic']`
- Hits: pubmed=5; epmc=8; biorxiv_epmc=3; arxiv=0; crossref=1571799; openalex=17; s2=FAILED (HTTP Error 429: )

### C5 (theme C)
- Keyword: `active learning spurious correlation confounding disambiguating examples`
- PubMed: `"active learning"[tiab] AND (confound*[tiab] OR spurious[tiab] OR "shortcut"[tiab])`
- Europe PMC: `(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:confound* OR ABSTRACT:spurious OR ABSTRACT:shortcut)` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['active learning', 'spurious']`
- Hits: pubmed=23; epmc=23; biorxiv_epmc=3; arxiv=11; crossref=3765616; openalex=434; s2=FAILED (HTTP Error 429: )

### C6 (theme C)
- Keyword: `optimal experimental design sample selection residualized population structure D-optimal genotypes`
- PubMed: `("optimal design"[tiab] OR "D-optimal"[tiab] OR "experimental design"[tiab]) AND ("population structure"[tiab] OR kinship[tiab] OR phylogen*[tiab]) AND (phenotyp*[tiab]) AND (select*[tiab])`
- Europe PMC: `(ABSTRACT:"optimal design" OR ABSTRACT:"D-optimal") AND (ABSTRACT:"population structure" OR ABSTRACT:kinship OR ABSTRACT:phylogen*) AND ABSTRACT:phenotyp*` (bioRxiv run appends ` AND SRC:PPR`)
- arXiv: `['optimal design', 'population structure']`
- Hits: pubmed=7; epmc=2; biorxiv_epmc=0; arxiv=0; crossref=635841; openalex=31057; s2=FAILED (HTTP Error 429: )

Theme key: T1 AL for WGS→AST/AMR label acquisition; T2 phylogeny/clade-aware selection; T3 mechanism/rule-disagreement selection; T4 AL or AMR prediction under distribution/lineage shift; C = adjacent fields (selective phenotyping, genomic-selection training-set optimisation, bacterial GWAS designs, spurious-correlation AL, optimal design under population structure).

## 3. Rounds 2–3 (targeted follow-ups)

| ID | Query | Hits |
|---|---|---|
| pubmed:R2a | `("adaptive design"[tiab] OR "experimental design"[tiab] OR "adaptive sampling"[tiab] OR "sequential design"[tiab]) AND (GWAS[tiab] OR "genome-wide association"[tiab]) AND (bacteri*[tiab] OR microb*[tiab])` | 5 |
| pubmed:R2b | `("which isolates"[tiab] OR "isolate selection"[tiab] OR "selecting isolates"[tiab]) AND (phenotyp*[tiab]) AND (sequenc*[tiab])` | 6 |
| pubmed:R2c | `("expected information gain"[tiab] OR "information gain"[tiab] OR "Bayesian optimal design"[tiab]) AND (genotyp*[tiab]) AND (phenotyp*[tiab])` | 7 |
| pubmed:R2d | `("active learning"[tiab] OR "adaptive sampling"[tiab]) AND ("antimicrobial resistance"[tiab] OR "antibiotic resistance"[tiab])` | 31 |
| pubmed:R2e | `("training set"[tiab] OR "training population"[tiab]) AND (optimi*[tiab]) AND (bacteri*[tiab] OR pathogen*[tiab] OR antimicrob*[tiab])` | 74 |
| epmc:R2a | `(ABSTRACT:"adaptive design" OR ABSTRACT:"experimental design" OR ABSTRACT:"adaptive sampling") AND (ABSTRACT:GWAS OR ABSTRACT:"genome-wide association") AND (ABSTRACT:bacteri* OR ABSTRACT:microb*)` | 6 |
| epmc:R2d | `(ABSTRACT:"active learning" OR ABSTRACT:"adaptive sampling" OR ABSTRACT:"adaptive experimental design") AND (ABSTRACT:"antimicrobial resistance" OR ABSTRACT:"antibiotic resistance")` | 35 |
| epmc:R2f | `(ABSTRACT:"active learning") AND (ABSTRACT:"antimicrobial resistance" OR ABSTRACT:"antibiotic resistance" OR ABSTRACT:"resistance prediction")` | 19 |
| openalex:R2a | `bayesian adaptive experimental design bacterial GWAS phenotyping isolates` | 560 |
| openalex:R2d | `active learning antimicrobial resistance prediction genomes` | 16730 |
| openalex:R2g | `sibling pair design phylogenetically matched isolates resistance mutation` | 881 |
| openalex:cites_Yu2025 | `filter=cites:W4417458415` | 30 |
| openalex:cites_Yu2025_preprint | `filter=cites:W4417458415` | 30 |
| openalex:cites_BASSGWAS | `filter=cites:W7204884435` | 0 |
| openalex:cites_PARNAS | `filter=cites:W4377086862` | 50 |
| arxiv:C7 | `abs:"active learning" AND abs:confound*` | 9 |
| arxiv:C8 | `abs:"active learning" AND abs:"causal effect"` | 7 |
| arxiv:C9 | `abs:"experimental design" AND abs:phylogen*` | 4 |
| arxiv:C10 | `abs:"active learning" AND abs:"population structure"` | 0 |
| arxiv:C11 | `abs:"active learning" AND abs:counterfactual AND abs:pairs` | 0 |
| arxiv:C12 | `abs:"batch active learning" AND abs:"log-determinant"` | 0 |
| arxiv:T1e | `abs:"active learning" AND (abs:bacterial OR abs:bacteria) AND abs:genome` | 1 |
| epmc:C7 | `(ABSTRACT:"active learning") AND (ABSTRACT:confound* OR ABSTRACT:"population structure" OR ABSTRACT:"lineage effect*")` | 18 |
| epmc:C9 | `(ABSTRACT:"experimental design" OR ABSTRACT:"optimal design") AND ABSTRACT:phylogen* AND (ABSTRACT:phenotyp* OR ABSTRACT:trait*) AND (ABSTRACT:select* OR ABSTRACT:sampling)` | 11 |
| epmc:C13 | `(ABSTRACT:"phylogenetically independent contrasts" OR ABSTRACT:"pairwise comparisons" OR ABSTRACT:"sister pairs" OR ABSTRACT:"matched pairs") AND (ABSTRACT:"antimicrobial resistance" OR ABSTRACT:"drug resistance") AND (ABSTRACT:genom*)` | 18 |

Note: `cites_Yu2025` and `cites_Yu2025_preprint` resolved to the same OpenAlex work (W4417458415; OpenAlex merged preprint and article), so the 30 citing works are one list. `cites_BASSGWAS` = 0 (posted 31 Aug 2026).

## 4. Screening outcome

Top-15 (round 1) or top-20/25 (rounds 2–3) titles per query were screened by title; abstracts were read for candidates. Most PubMed/Europe PMC "active learning" hits are education papers (teaching method), a known homonym. Candidates carried into `NOVELTY_FINAL.md`:

- Helekal et al. 2026, BASS-GWAS (bioRxiv 10.64898/2026.08.26.747358) — found by pubmed:R2a and openalex:R2a; **full text read** (`bass.xml.txt`).
- Wu, Walsh & Rosenfeld 2010 (IEEE BIBE, 10.1109/BIBE.2010.25) — abstract read (`wu_nashaat_abstracts.txt`); closed access, full text not read.
- Nashaat et al. 2018 (IEEE BigData, 10.1109/BigData.2018.8622459) — abstract read; closed access, full text not read.
- Isidro et al. 2015 (TAG, training-set optimisation under population structure), Akdemir & Isidro-Sánchez 2019 (Sci Rep, targeted training-population design), Rincent et al. 2012 (Genetics, CDmean) — found by C1/C2; abstracts read (`closest_abstracts.txt`).
- Cheon, Nguyen & Unno 2026 (Brief Bioinform, discordance analysis + ML) — pubmed:T4b and cites_Yu2025; abstract read.
- Doolan 2026 (BIROn repository, narrative review: discordance-directed inference in MTBC) — openalex:T3b; abstract read; not peer-review status checked (**unverified**).
- Serrano et al. 2026 (bioRxiv, AL for whole-cell antibiotic discovery) — T1c; abstract read.
- Earle et al. 2016 (Nat Microbiol, lineage effects in bacterial GWAS) — arxiv:T4b; metadata verified, abstract not available in OpenAlex.
- Huang, Qi & Niu 2026 (bioRxiv, phylogenetic dependence in model evaluation) — cites_PARNAS/cites_Yu2025; abstract read.
- PARNAS (Markin et al. 2023) — abstract read; already baseline B10.

No record found in any reached source describes active learning (or adaptive design) for **predicting** isolate-level AMR phenotypes in held-out bacterial lineages.

## 5. Gaps that limit any "first" claim

1. Google Scholar and IEEE Xplore were **not** searched (both blocked). Semantic Scholar covered 1 of 16 queries.
2. Scopus/Web of Science not searched.
3. Screening was title-level on top-ranked records; relevance ranking can bury matches in Crossref/OpenAlex (counts in the millions).
4. Wu 2010 and Nashaat 2018 full texts not read (closed access).
5. Preprints after 15 Nov 2026 not covered.

To close before submission: rerun the 16 queries on Google Scholar and IEEE Xplore from a normal browser session (manual, export records), and Semantic Scholar with an API key or slower pacing; record dates here.
