# LineageGuard-AL: PLAN v6.0 (DRAFT r2, NOT LOCKED)

**Status: DRAFT r2.** This file is not locked. There is no `PLAN_v6.0.lock`, and this file has not been committed as a locked plan. Locking needs Nipun's explicit approval. Any sha256 quoted for this file is only a draft fingerprint. The round-1 draft `PLAN_v6.0_DRAFT.md` (sha256 `4fc393e688401ffbc98efe86802a5b7e38e45af6a5cc5ad3b9acd013959a847d`) is kept unchanged.

**What r2 changes.** r2 answers the Neon High round-1 review (`/workspace/gemini_ask/gemini_response18_neon.md`, 16 issues, VERDICT: REVISE). It folds in the user's resolutions of O1–O9. Each issue, its verdict, the evidence and the change are in `PLAN_v6.0_r2_CROSSCHECK.md`. Sections changed in r2 are marked **[r2]**.

**Inferential status, fixed in advance [r2, O1].** The v6.0 source-LOCO screen and evaluation form a **pre-registered internal-validation (development) study**. This status is fixed now, before any screen runs, and it is never upgraded after results exist. The reason is §5.5: across the 5 screen seeds, a genome is in at least one screen pool with probability 1 − 0.3^5 ≈ 0.998, so the screen sees labels of almost every later evaluation test genome. "Confirmatory" is reserved for the sealed outer evaluation after Freeze 1 and Dr. Singh's sign-off. If Dr. Singh wants a different status for these runs, that decision must be recorded as a new, separately logged version **before the screen runs**, never afterward. Nobody has been contacted about this.

**What this plan closes.** PLAN_v5.1 is closed as a **null result: 0 of 11 screenable pairs passed** the locked seed-11 headroom screen (`pilot_v51/REPORT_v51.md`). That screen used the pre-specified name-regex proxy catalogue, with deviations D1–D4 (plus D5, no pilot run) logged in `v51/DEVIATIONS.md`. The v5.1 result stands as reported. It is not re-screened, re-labelled or re-qualified.

**Why this is a new version.** PLAN_v5.1 §0 says that no further design change is allowed before Freeze 1 "without a new, separately logged and user-approved version". v6.0 is that new version. It takes effect only after the user approves it and it is locked.

Prepared 1 Dec 2026 (IST) by Grok Bot (research assistant). No AI is an author. Nobody was contacted, and no sign-up was made. No sealed outer label and no custodian key was touched. No lgal code was changed. No screen, AUROC, gap or AL number has been computed on the AMRFinderPlus features. The only AMRFinderPlus outputs read for this draft were schema-level counts (Type, Scope, Subtype, Method, Class, Subclass, Element symbol, % Coverage of reference, Closest reference accession), and they were never joined to phenotype labels. Snapshot counts quoted below come from a partial, still-growing snapshot taken while `fetch_annotate.sh` was running (about 650 Kp and 1,617 Sa output files at 18:00–18:15 IST, 1 Dec 2026). They are schema checks, not dataset sizes of record.

Base document: `PLAN_v5.1.md` (sha256 `497dec2ca73d287cae868072d585460afdeca1d50dd4243df6aea6e3748cfa59`, locked 2026-11-26 02:31:47 IST, lgal commit `b8ec00b`), which in turn rests on `PLAN_v5.md`. **Every rule in PLAN_v5.1 and PLAN_v5 stays in force unless a section below replaces it.** §9 lists what is unchanged.

Evidence used: `NEON15_CROSSCHECK.md`; `/workspace/gemini_ask/gemini_response16_neon.md` (Neon, Medium); `/workspace/gemini_ask/gemini_response17_neon.md` (Neon, High); `/workspace/gemini_ask/gemini_response18_neon.md` (Neon, High, round 1 on this draft); `pilot_v5/pilot_results.json` (E. coli pilot timings and per-seed AULC); `pilot_v51/screen_v51.json`; lgal source at commit `f2a07e2`; AMRFinderPlus DB `2026-10-29.1` files `fam.tsv`, `AMRProt.fa` (headers only), `AMRProt-mutation.tsv` and `AMR_DNA-Staphylococcus_aureus.tsv`.

---

## 1. Scope

- Organism–drug pairs: the 11 pairs that were screenable under v5.1, as follows. K. pneumoniae (Kp): amikacin, cefepime, cefoxitin, gentamicin, imipenem, meropenem, piperacillin-tazobactam, tetracycline, tobramycin. S. aureus (Sa): ciprofloxacin, erythromycin.
- Not screenable, unchanged from v5.1 (fewer than 2 eligible verified clades): Kp nitrofurantoin, Sa cefoxitin, Sa clindamycin, Sa methicillin.
- **[r2]** A pair or clade from this list can still drop out before the screen under the annotation rule (§3.1). Clade eligibility (C3) is re-checked after unannotated genomes are removed.
- Data: the Yu et al. Mendeley deposit `doi:10.17632/zs2mbjv7dn.3`, as fetched under v5.1, plus BV-BRC public assemblies (approved under t80u) annotated by AMRFinderPlus. No other outside data.
- E. coli stays exploratory/shakedown only (v5.1 C1).
