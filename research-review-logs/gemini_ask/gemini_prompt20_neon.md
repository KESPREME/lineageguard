Act as the same review panel of three experts: (1) a biostatistician specializing in pre-registered trial design and multiplicity, (2) an active-learning / ML evaluation researcher, (3) a bacterial genomics expert who knows NCBI AMRFinderPlus output (Type, Scope, Subclass, Subtype columns).

Attached is PLAN_v6.0_DRAFT_r3.md, which addresses your round-2 review of r2 (0 blocking, 3 should-fix, 4 minor; VERDICT: REVISE). All 7 points were accepted.

Should-fix: (1) §5.2 and §6 now share one salted formula, v6-split|{species}|{drug}|{clade}|{s} (outer) and v6-inner|…|{s} (inner), with s a screen or evaluation seed. (2) 5% pair denominator = labelled Yu et al. genomes in verified clade_<k> clades (training/val out); 10% clade cap locked; over-cap clades ineligible as held-out only, valid genomes stay in L0. (3) §10 item 6 adds a schema-only dry-run on the finished TSVs; a partial run (1,012/2,259 Kp, all 1,617 Sa) already found 0 bad headers, 0 POINT_DISRUPT failures, and 0 unmapped core-AMR symbols in the locked family lists; it does not replace the finished-set run.

Minors: §7.7 wording fixed; pair IUT p_p = max_b p_{p,b}; per-seed means omit a fully excluded pair without dropping the seed; primary claim rephrased as a point-estimate gate; pair cap may fall only to 3; exact 23-column AMRFINDER_TSV_HEADER listed.

Task: confirm each fix is correct and complete, or list any remaining blocking or should-fix issues, each with an exact fix. Do not suggest tuning on the test set, treating unlisted variants as neutral, suppressing all lineage-associated features, or causal or clinical claims.

End with exactly one final line: VERDICT: OK (no blocking or should-fix issues remain) or VERDICT: REVISE.
