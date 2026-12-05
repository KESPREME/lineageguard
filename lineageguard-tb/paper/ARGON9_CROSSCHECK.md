# Argon (prompt 9) crosscheck

Checked 15 Nov 2026 (IST). Source: `/workspace/gemini_ask/gemini_response9.md` (Gemini chat 257e267a4158e1c4). Every Argon statement was treated as a claim. Numbers were checked against `FACTS.md` and the repo copies. References were resolved on Crossref and abstracts read on Europe PMC (`lit2/argon_refs.txt`, `lit2/xref_argon.jsonl`, `lit2/argon_abstracts.txt`).

Verdicts: **A** accepted, **M** modified, **R** rejected.

## 1. Numbers

| # | Argon claim | Verdict | Check |
|---|---|---|---|
| N1 | Firth β = 2.50, SE 0.14 | A | FACTS §4: 2.5035549096948744, SE 0.1447641913682419 |
| N2 | Capped breadth 47–77% on genome-ordered runs | A | FACTS §5.1: 51%, 47%, 77% |
| N3 | 366 of 413 S rescues in L2; 163 from S266R | A | FACTS §3 |
| N4 | Alleles S266R, N345K, A381P, P334A | A | FACTS §3 and §4 |
| N5 | S266R has 9 parsimony origins; Fitch flagged only N345K | A | FACTS §4 |
| N6 | IUT gate: Δsens LB > +0.01, Δspec LB > −0.03 | A | FACTS §3 |
| N7 | Study G Δsens +0.070, Δspec −0.045 | A | FACTS §3 (rounded) |
| N8 | G5 98/105 (93.3%) vs 98% | A | FACTS §5.3 |
| N9 | 1,046-isolate external manifest | A (as manifest size only) | FACTS §1; no reads or labels used |
| N10 | CRyPTIC v3.4.1 | A | FACTS §1 (bridge truth; prespec) |
| N11 | A47 committed "one minute before Bridge 2" | A (wording: "about one minute") | Commit 00:39:32 IST; batch start about 00:40 IST is derived from finish time minus wall time |
| N12 | "+9.4 pp" ETH sensitivity from in-sample studies | M | Kulkarni 2025 regression vs SOLO, which the authors call in-sample. It is one study, not "studies", and not pooled CV |
| N13 | FRS 0.9 erased true indels | A | FACTS §5.1: 4 true indels at FRS 0.86–0.89 |

## 2. Framing and wording

| # | Argon point | Verdict | Reason |
|---|---|---|---|
| F1 | (a) locked protocol is hygiene, not novelty | A | Matches NOVELTY.md and user rule. Paper calls it a protocol, not a contribution |
| F2 | (b) Fitch split is not a method contribution | A | Study H is reported as exploratory |
| F3 | (c) LOLO rescue failure with allele decomposition is the main finding | A | Used as primary finding. "Proving" and "because ... act as" changed to association wording; the L2 audit is descriptive |
| F4 | (e) streaming audit is citable | M | Reported as a disclosed engineering finding. Kulma 2026 is single-author (Argon wrote "et al.") |
| F5 | "genuine polygenic ethA signal" | M | FC4 tests one masked, convergent, uncatalogued ethA non-synonymous exposure. Paper says "association", not "polygenic" or "genuine" |
| F6 | Exact protocol wording | A (lightly edited) | Kept "internally locked", "hash-versioned", distinction from public pre-registration |
| F7 | Outline I–V | A with edits | Section V merged with limitations; A–F condensed to one paragraph and one table block |
| F8 | Title option 1 | M | "A Gate-Audited Study" kept. "Why ... Fails" softened to avoid a causal claim: "Machine-Learning Rescue of Catalogue-Negative Ethionamide Resistance Does Not Transfer Across Mycobacterium tuberculosis Lineages: A Gate-Audited Study" |
| F9 | Table I, Table II | A | Built from FACTS only |
| F10 | Fig. 1A false-rescue breakdown by lineage and allele | M | Allele breakdown exists only for L2. L3 and L4 shown as totals |
| F11 | Fig. 1B homoplasy count vs susceptibility proportion | M | Susceptible proportion per allele is not in a cleared Study H source. Panel uses carriers vs Fitch origins from `mask_cryptic.csv` instead |
| F12 | "neutral sublineage alleles (S266R)" | R | Neutrality is not shown. WHO 3rd ed. grades all four as uncertain significance. User rule bars treating unlisted variants as neutral |
| F13 | "ENA coordinate-sorted FASTQ truncation", "undocumented" | M | Files were not truncated. Genome-ordered reads plus a read cap gave low breadth. Kulma 2026 already describes non-random read order |

## 3. Reviewer-attack answers

| # | Argon advice | Verdict | Reason |
|---|---|---|---|
| RA1 | Negative results answer | A (softened) | No clinical-deployment claim |
| RA2 | Run the 1,046-isolate external test post hoc and report it | R | Parent/user decision: not run now. Mentioned only as future work, with no numbers |
| RA3 | Concede Study H is post hoc | A | Stated in Methods and Limitations |
| RA4 | Clockwork/Minos is "Hunt et al. 2022, Nature Communications" | M | Correct venue is Genome Biology 23:147 (10.1186/s13059-022-02714-x) |
| RA4b | Pipeline built "to avoid terabytes on undergraduate compute" | R | Motive not in a source. The paper says only that a streamed, read-capped targeted pipeline replaced clockwork through amendments A46 and A47. Download-size estimates are not in FACTS and are not cited |
| RA5 | "Locks predated the 30 Oct 2026 release" | R | False. Study G and the A45 Study H freeze were in November 2026. Paper says the 2nd edition was used to match CRyPTIC v3.4.1 PREDICTIONS |
| RA5b | Check 3rd-ed. grading of the four alleles | A, done | WHO 3rd ed. Web Annex C: all four "3) Uncertain significance" (FACTS §7) |
| RA5c | Publish hashes showing the crash preceded metrics | A | Paper states the gate crashed before any comparison and inputs matched recorded hashes |

## 4. References

| Argon reference | DOI (Crossref verified) | Verdict | Note |
|---|---|---|---|
| Hicks 2019 PLoS Comput Biol | 10.1371/journal.pcbi.1007349 | A, cited (M description) | Abstract: performance varies by drug, dataset, species. Not "lineage" specifically |
| Moradigaravand 2018 PLoS Comput Biol | 10.1371/journal.pcbi.1006258 | A, cited (M description) | E. coli; population structure alone gave accuracy 0.79 |
| Coll 2014 Nat Commun | 10.1038/ncomms5812 | A (already in bib) | 62-SNP barcode confirmed |
| Napier 2020 Genome Med | 10.1186/s13073-020-00817-3 | A, cited | 90-SNP barcode confirmed |
| Manson 2017 Nat Genet | 10.1038/ng.3767 | M, in bib, not cited | Paper is about harbinger mutations before MDR, not homoplasy-aware GWAS |
| Coll 2018 Nat Genet | 10.1038/s41588-017-0029-0 | A (already in bib) | |
| Brossier 2011 AAC | 10.1128/aac.01030-10 | A, cited (M description) | 87 isolates; many new ethA/ethR changes; mechanism unknown in 19% of ETH-R |
| Walker 2022 Lancet Microbe | in bib (walker2022who) | A | |
| Laurent 2025 Microbiol Spectr | 10.1128/spectrum.02157-24 | A, cited | Title: all parts of the catalogue must be applied |
| Hermans 2026 Microbiol Spectr | 10.1128/spectrum.01821-26 | A, cited (M description) | Edge cases for rifampin, delamanid, pretomanid, not ETH |
| Chen 2019 EBioMedicine | in bib (chen2019wdnn) | A | |
| Green 2022 Nat Commun | in bib (green2022cnn) | A | |
| Hunt 2022 (Minos) | 10.1186/s13059-022-02714-x | M | Genome Biology, not Nat Commun |
| Kulma 2026 | Zenodo (in bib) | M | Single author |

No Argon reference failed to resolve. None were left unverified.

## 5. Counts

| Group | Points | Accepted | Modified | Rejected |
|---|---|---|---|---|
| Numbers | 13 | 12 | 1 | 0 |
| Framing and wording | 13 | 6 | 6 | 1 |
| Reviewer-attack answers | 8 | 4 | 1 | 3 |
| References | 14 | 7 | 7 | 0 |
| Total | 48 | 29 | 15 | 4 |

Key rejections: run the external test post hoc (RA2); "locks predated the 3rd edition" (RA5, false); "neutral" alleles (F12); the compute-budget motive (RA4b).
