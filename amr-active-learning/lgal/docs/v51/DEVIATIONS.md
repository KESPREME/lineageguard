# PLAN_v5.1 execution deviations and notes (appended after lock)

Lock: PLAN_v5.1.md sha256 497dec2ca73d287cae868072d585460afdeca1d50dd4243df6aea6e3748cfa59, 2026-11-26 02:31:47 IST (lgal commit b8ec00b).

D1. AMRFinderPlus not run on the screened pairs. AMRFinderPlus 4.2.7 (DB 2026-10-29.1) is installed on the box and was re-verified with --organism on two local benchmark assemblies (kp_573.12900, Klebsiella_pneumoniae, exit 0, 22 s at 2 threads; sa_1280.9188, Staphylococcus_aureus, exit 0, 7 s at 2 threads; S. aureus run reported gyrA_S84L and parC_S80F POINT calls). The Mendeley deposit contains no per-genome assemblies; they are on BV-BRC, outside the approval for this run. Catalogue = pre-specified fallback proxy (PLAN_v5.1 C2). Any pilot under this deviation would be UNQUALIFIED.

D2. Catalogue proxy is weak or inert on several pairs. After anchoring (D3), name collisions remain in the locked regexes: K. pneumoniae `dha*` (dihydroxyacetone kinase genes), `ndmA` (demethylase), `acc*`, `moxC`; S. aureus housekeeping `mecA` adapter protein (freq 0.896) and `msrAB` (freq 1.0). Result: every genome is R+ for Kp cefepime, cefoxitin, piperacillin-tazobactam and Sa erythromycin. N = 0 on every pair, because a chromosomal AMR-keyword gene (e.g. blaSHV in Kp) is present in nearly all genomes, which sends absence to U?. The regexes were not edited after lock. Real AMRFinderPlus calls would replace this.

D3. Implementation correction (before any label-based result): the v5 code matched determinant regexes anywhere in gene name + free annotation text (e.g. `ant` inside ordinary words; 150 "aminoglycoside" columns for Kp gentamicin). v5.1 code matches them at the start of the gene name, the same anchoring AMR_KEYWORDS already used. Made after viewing gene-name matches, before any screen metric was computed.

D4. Screen uses one seed (11), as locked. A descriptive re-run with seeds 23, 37, 53, 71 (pilot_v51/screen_sensitivity_seed*.json) shows large seed sensitivity (see report). It does not change the locked gate outcome.

D5. Per PLAN_v5.1 section 3 item 6, no pair passed, so no pilot was run.
