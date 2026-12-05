# Layout notes for the LineageGuard-AMR paper

Written 11 November 2026 (Asia/Calcutta) from papers already opened for this project, plus the Billows *Bioinformatics* PMC text. This is typography and section order, not a claim about scientific novelty.

## WeightLoop (Li et al., arXiv:2611.07319, 5 November 2026)

Source: `wl_notes/weightloop-pdf.txt`, `wl_notes/WeightLoop_primary_HTML.md`, and the arXiv abstract (`wl_notes/arxiv-2611.07319-abs.md`). Full HTML and PDF were opened 10-11 November 2026. Preprint, not peer-reviewed. The arXiv record lists 5 pages, 2 figures and 3 tables.

The PDF is a compact two-column computer-science preprint:

- Title, then authors with numeric superscripts and compact multi-institution affiliation lines, then a corresponding-author note.
- A short unstructured abstract in the first column. The introduction starts immediately beside and below it. There is no separate related-work section; prior work is folded into the introduction.
- A keyword block after the abstract (scientific recommendation, model editing, experimental feedback, and related terms).
- Numbered sections: 1 Introduction, 2 WeightLoop (methods, with subsections such as "Fixed editor, updating predictor"), 3 Evaluation and Results (methods and results together), 4 Conclusion, then References.
- Figure 1 is a workflow diagram placed early, in the introduction. Figure 2 is a multi-panel results figure. Tables sit in the results section.
- There is no standalone Limitations, Data availability, Author contributions, or "Use of AI tools" block in the extracted text. Acknowledgements, if present, are not prominent in the extract.

Implication for us: keep a workflow figure early, keep the abstract short enough to be read in one sitting, and do not copy the "no limitations / no data statement" habit. This paper is a benchmark, so those back-matter blocks belong.

## MuseAMR (Liu et al., medRxiv 10.64898/2026.07.20.26358475, posted 22 July 2026)

Source: `Novelty_LitCheck.md` section 5.1, which records that the full text was opened on 11 November 2026. A local full-text extract was not in `novelty_sources/` or `wl_notes/` at the time these notes were written. A fetch of the medRxiv page, if obtained later, should be saved under `paper/evidence/` rather than pasted into this file.

From the opened-text summary, MuseAMR follows a standard biomedical preprint pattern: title and authors, a long prose abstract, then Introduction, Methods, Results and Discussion, with a preprint banner that the article has not been peer-reviewed. The authors report isolate counts, external validation by region, and a few-shot protocol in the methods and results rather than in a separate "related work" section. Code or data pointers, if present on the medRxiv record, sit with the article front or back matter.

Implication for us: treat MuseAMR as a biomedical IMRaD paper, cite it in Related work and Methods (as the source of the frozen-head analogue, which does not reproduce their network), and keep the same "this is a preprint" honesty that their page already states.

## BIG-TB (Tasmin, Mohanty, Kulkarni, Farhat and Green, bioRxiv 2026.01.30.702134, posted 2 February 2026)

Source: `novelty_sources/bigtb_paper.txt` (bioRxiv landing page), `novelty_sources/bigtb.md`, and the official README summary in `Novelty_LitCheck.md`. The landing-page extract is not a substitute for the PDF typography.

bioRxiv front matter:

- A descriptive title that names the organism in italics (*Mycobacterium tuberculosis*).
- Authors with ORCID, numbered affiliations (college or department, city, postcode), and a corresponding-author email.
- A long unstructured abstract that states the problem, the resource, the tasks, the main numbers, and a code URL (`https://github.com/SAGE-Lab-UMass/Big-TB-benchmark`).
- Immediately after the abstract: Competing Interest Statement, footnotes with emails, Funder Information, and a CC-BY-NC 4.0 licence line.
- Tabs on the record for Abstract, Full Text, Info/History, Metrics, and Data/Code.

Implication for us: put the data and code pointer in both the abstract and a dedicated back-matter section. State competing interests and funding plainly. Do not bury the GitHub or archive link.

## *Bioinformatics* research articles (Billows et al., 2023, as the opened example)

Source: `novelty_sources/billows.txt` (PMC full text of Billows, Phelan, Xia, Peng, Clark and Chang, *Bioinformatics* 39(7):btad428, DOI 10.1093/bioinformatics/btad428, opened 10 November 2026).

Observed layout:

- Journal running head, DOI, PMCID and PMID, editor name, and received / revised / accepted dates.
- Title in sentence-like descriptive form, with the organism name italicised.
- Numbered affiliations (department, institution, city, country) and a corresponding author with postal address and email.
- A structured abstract with the journal's own headings: Motivation, Results, and Availability and implementation (a repository URL, not a second results paragraph).
- Numbered IMRaD sections in sentence-case or near-sentence-case headings: 1 Introduction, 2 Materials and methods (with 2.1, 2.2, ...), 3 Results (again with numbered subsections), 4 Discussion, 5 Conclusion.
- Back matter in a fixed order after the conclusion: Supplementary data, Funding, Conflict of interest, References, and a Data Availability Statement. Author contributions were not a prominent standalone heading in this extract.
- Methods are split into short, named subsections (data, labels, splits, model training, feature weighting, feature selection). Results subsections start with the cohort, then predictive performance, then ablations or alternatives.
- Tables and figures are captioned in the results, not in an appendix, unless they are supplementary.

*Bioinformatics* PDFs are typically two-column once typeset. This project was asked for a one-column `article` class with `natbib`, which is closer to a preprint or a *PLOS* / *Microbial Genomics* working file than to the journal's final two-column PDF. That is acceptable for a preprint. If the manuscript is later submitted to *Bioinformatics*, the abstract can be remapped to Motivation / Results / Availability without changing the results.

## *Microbial Genomics* and nearby journals

A full *Microbial Genomics* PDF was not re-opened for these notes. Paganini et al. (*Microbial Genomics*, December 2025) appears in `Novelty_LitCheck.md` only as a PubMed abstract; the PDF is unverified and is not used as a layout source.

From the journal's usual Microbiology Society pattern (treat as a convention to match, not as a page-by-page audit of one article):

- An Impact Statement and a Data Summary often sit between the abstract and the introduction.
- Sections are Introduction, Methods, Results, Discussion (sometimes combined Results and Discussion).
- Back matter is unusually complete: funding, conflicts, ethical approval, CRediT author contributions, acknowledgements, and a data bibliography.

*PLOS Computational Biology* likewise uses a structured or lightly structured abstract, a Data Availability Statement, and author-contribution and competing-interest blocks. Those back-matter items are the parts worth copying even in an `article`-class preprint.

## What we will adopt

The manuscript is a preprint-style, registered-report-flavoured benchmark, not a five-page methods letter and not a journal typeset proof. The working choices, consistent with the sources above and with the writing brief, are:

1. One-column `article`, 11 pt, A4, `natbib` author-year citations, `booktabs` tables, `siunitx` numbers, `hyperref`, `graphicx`, and `tikz`.
2. A descriptive title in sentence case, organism names italicised.
3. Numbered affiliations. Dr A. Robert Singh is the last author (supervisor). No AI system is an author. If the institutional affiliation cannot be confirmed from the project files, a visible `\textit{[Affiliation]}` placeholder is used rather than an invented address.
4. A structured abstract with background, methods, results, and conclusions (or equivalent short labels). The abstract must say, in plain words, that the reported numbers are development-fold pseudo-targets and that the sealed outer evaluation has not been run.
5. Sections in this order: Introduction; Related work (kept as its own section, unlike WeightLoop, because this is a benchmark paper); Methods with short named subsections; Results; Discussion; Limitations; Conclusion; then Data and code availability, Author contributions, Acknowledgements, Use of AI tools, and References.
6. A TikZ study-design figure early (WeightLoop and *Bioinformatics* both place the design where the reader meets the study, not only at the end).
7. Result tables in the results section, with 95% intervals, not as screenshots of spreadsheets.
8. Honest framing in the title, abstract, and limitations: this is a preprint or registered-report-style study pending Freeze 1 sign-off and the one-time held-out run.
