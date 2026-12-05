Act as the same review panel of three experts: (1) a biostatistician specializing in pre-registered trial design and multiplicity, (2) an active-learning / ML evaluation researcher, (3) a bacterial genomics expert who knows NCBI AMRFinderPlus output (Type, Scope, Subclass, Subtype columns).

Attached is PLAN_v6.0_DRAFT_r2.md, which addresses your round-1 review of r1 (16 issues).

Accepted (8): #3 development status fixed in advance (§0); #5 Method whitelist, contig-end hits present, no coverage floor, 0-hit TSVs kept; #7 code+tests+SHA before lock; #9 screen = evaluation clades, 5%/pair and 10%/clade caps; #10 censor at 60; #12 equal weight per pair, correlated-power table; #15 E. coli timing; #16 gene-name check.
Modified (8): #1 primary is the conditional split-average (seeds i.i.d. given fixed data); NB-corrected test is a pre-registered secondary, not co-primary (MDE 0.03-0.27 at S=60); clade consistency reported; split seeds salted per cell. #2 exact dual gate; MDE = max(0.02, t*SE) + 0.84SE, not 0.02 + 0.84SE. #4 lists built from fam.tsv/AMRProt.fa subtrees (blaBIL absent in DB). #6 rmt not counted (O3 kept) but a U? guard replaces N. #8 PPLD uses uncertainty on U?. #11 sort + exp(H) report. #13, #14 existing code rules documented.
Rejected sub-points (with evidence): 420 RNG seeds checked distinct; Sa 23S rows are LINEZOLID and 0 generic MACROLIDE rows; C4 fallback already defined in split.py; no scaler exists (binary features).

Task: verify each fix is correct and complete, and list any remaining blocking or should-fix issues, each with an exact fix. Do not suggest tuning on the test set, treating unlisted variants as neutral, suppressing all lineage-associated features, or causal or clinical claims.

End with exactly one final line: VERDICT: OK (no blocking or should-fix issues remain) or VERDICT: REVISE.
