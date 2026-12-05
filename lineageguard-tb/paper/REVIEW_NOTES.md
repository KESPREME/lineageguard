# Review notes: LineageGuard_IEEE.pdf (15 Nov 2026, IST)

Files: `LineageGuard_IEEE.tex`, `refs.bib`, `fig1.pdf` (from `make_fig1.py`), `LineageGuard_IEEE.pdf` (5 pages, US letter, IEEEtran conference), `page1.png`. Build copy in `ieee/`. Number sources: `FACTS.md` (§§1–9). Argon review: `ARGON9_CROSSCHECK.md`.

## Authors must check before submission

1. **Dr. A. Robert Singh's approval.** He is listed as third author because the 12 Nov draft (`main.tex`) lists him as last author. He has not seen this paper. Nobody was contacted. Confirm authorship, order and affiliation with him, or move him to the acknowledgment.
2. **Affiliation.** "Department of Computing Technologies" was not found in any existing draft, so the paper uses only "SRM Institute of Science and Technology, Kattankulathur, Chennai, India". Add the department if you confirm it. Add emails and a corresponding author.
3. **Target venue.** Not chosen. Check the page limit, page size (now US letter), whether references count toward the limit, the copyright notice, and double-blind rules (the PDF names authors and an internal repository process).
4. **Title.** Argon title 1 was edited from "Why ... Fails" to "... Does Not Transfer ..." to avoid a causal claim. Change back only if you accept that wording.
5. **AI statement.** One neutral sentence in the acknowledgment, following the "Use of AI tools" section of the 12 Nov draft. Check it against the venue's policy.
6. **Protocol wording.** "Internally locked, hash-versioned plans", distinguished from public pre-registration. Do not upgrade to "pre-registered".
7. **External test.** Not run. The paper mentions it only as future work, with no numbers.

## Items that are unverified or not used

- Bridge 1 G2 threshold is ≥ 99/100 (`TG/BRIDGE_GATE_REPORT.md`). The paper says only "failed (98 of 100)".
- Not cited, not cleared: Study E and E2 numbers, Study F confidence intervals, "18–76 MB" QC-failure file sizes, download-size estimates (842.4 GB vs 176.5 GB, A47_draft only), Argon's compute-budget motive.
- WHO 3rd edition: only the grading of the four alleles was checked (all "uncertain significance", Web Annex C). Other 3rd-edition changes for ETH were not assessed. The change-icon value 0 in that file is not defined in its legend, so the paper makes no "unchanged" claim.
- Study F is described as "a full logistic ETH model against a baseline model". Check that this matches your own description of B0.
- `NOVELTY.md` named amendment "A18" for pre-Freeze-1 runs. The correct entry is A1 (`AMENDMENTS.md`). The paper uses A1.
- Commented-out unverified references in `refs.bib`: who2024tpp, blanchard2010, sagawa2019dro. Not cited.

## Checks done

- Every number in the PDF body was traced to `FACTS.md` or the files it names. Rounded values only.
- 34 references cited, all with DOIs or publisher pages checked this session (Crossref, Zenodo, arXiv, WHO).
- Fig. 1 uses only `T3_folds.csv`, the Part 1 L2 audit counts and `mask_cryptic.csv`. Argon's homoplasy-vs-susceptible-proportion panel was replaced, because per-allele susceptible proportions in the Study H cohort are not in a cleared source.
- No causal or clinical-validation claim. No sealed label opened. Nothing sent.
