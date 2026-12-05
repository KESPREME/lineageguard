Act as a review panel of three experts: (1) a biostatistician specializing in pre-registered trial design and multiplicity, (2) an active-learning / ML evaluation researcher, (3) a bacterial genomics expert who knows NCBI AMRFinderPlus output (Type, Scope, Subclass, Subtype columns).

Attached is PLAN_v6.0_DRAFT.md, a pre-registration for an active-learning study (LICA vs baselines) predicting AMR phenotypes from genomes with lineage-aware sampling. It follows your previous advice (fixed 0-50 label budget, Type AMR + Scope core features, frozen drug-to-Subclass prior, pooled primary test because paired SD_diff on pilot was 0.055-0.214, fresh seeds, stop if <3 pairs pass, PPLD exploratory).

Proposed resolutions of open items O1-O9:
O1 runs labelled development until the supervisor agrees they are confirmatory; O2 4-pair cap, 60 seeds; O3 generic AMINOGLYCOSIDE (rmt) genes not counted; O4 cefepime/cefoxitin/pip-tazo use a short gene list from the AMRFinderPlus catalogue only, never phenotype-derived; O5 S. aureus ciprofloxacin with c=0 is Unknown, not susceptible; O6 +0.02 is a hard bar and the 90% target uses nAUPRC; O7 max 5% of a pair's genomes missing annotation; O8 PARTIAL_CONTIG_ENDX hits count as present; O9 PPLD stays exploratory.

Task: find every remaining flaw that would make the result invalid, biased, underpowered, leaky (test-set tuning), or not reproducible. Do not suggest tuning on the test set, treating unlisted variants as neutral, suppressing all lineage-associated features, or causal claims. For each issue give severity (blocking / should-fix / minor) and an exact fix. Comment on O1-O9.

End with exactly one line: VERDICT: OK (no blocking or should-fix issues remain) or VERDICT: REVISE.
