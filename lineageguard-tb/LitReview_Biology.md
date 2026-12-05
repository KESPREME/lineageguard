# LineageGuard-AMR — Biology Literature Review and Headroom Analysis

Author role: senior TB microbiologist / genomic epidemiologist (internal review for LineageGuard-AMR).
Date compiled: 14 Nov 2026 (Asia/Kolkata). Scope: CRyPTIC v3.4.1 (UKMYC5/6) + WHO catalogue 2nd (2023) and 3rd (2026) editions.
Purpose: locate the drugs/mechanisms where a biology-informed model has the biggest genuine, statistically powerable gap over the WHO catalogue, so the project can target a real positive result instead of re-litigating saturated EMB/MXF/LEV calibration.

> Rule compliance: every external citation below is verified via Crossref / publisher page / local verified PDF extract, or is explicitly marked **[UNVERIFIED]**. CRyPTIC isolate counts are computed from the local v3.4.1 parquet tables on the box (not invented); the method is stated inline. WHO sensitivity/specificity numbers are quoted verbatim from the catalogue PDFs held locally.

## 0. Primary sources (verification status)

| Source | Identifier | Verified how |
|---|---|---|
| WHO Catalogue of mutations in MTBC, **2nd ed.** (2023) | ISBN 978-92-4-008241-0; WHO-UCN-TB-2023.5 | Local PDF extract `/.firecrawl/who2full.txt`; landing page who.int/publications/i/item/9789240082410 (in role1 notes) |
| WHO Catalogue of mutations in MTBC, **3rd ed.** (30 Oct 2026) | ISBN 978-92-4-012465-3 | Local PDF extract `/.firecrawl/who3full.txt`; landing who.int/publications/i/item/9789240124653 |
| CRyPTIC data compendium (12,289 isolates, 13 drugs) | doi:10.1371/journal.pbio.3001721, PLOS Biology 2022-08-09 | Crossref ✓ + local `cryptic2022.md` |
| WHO 2021 catalogue genotypic analysis (Walker et al.) | doi:10.1016/S2666-5247(21)00301-3, Lancet Microbe 2022-04 | Crossref ✓ |
| Hartkoorn, Uplekar, Cole — BDQ/CFZ cross-resistance via MmpL5 upregulation | doi:10.1128/aac.00037-14, AAC 2014-05 | Crossref ✓ |
| CRyPTIC v3.4.1 local tables (phenotypes, genomes, plates) | Zenodo CC-BY 4.0 (same DOI family, in role1 notes) | Local parquet on box |

CRyPTIC counts below use `UKMYC_PHENOTYPES.parquet` joined to `GENOMES.parquet` on UNIQUEID, restricted to `PHENOTYPE_QUALITY ∈ {HIGH, MEDIUM}` and `BINARY_PHENOTYPE ∈ {R,S}`. This is the qualified evaluable set the project already uses (21,556 unique isolates). "R count" = resistant isolates in that set.

---

## 1. Per-drug mechanism, diversity, catalogue performance, and unexplained resistance

Catalogue sensitivity/specificity/PPV below are the **combined Groups 1+2** figures from WHO 3rd ed. Table 3 (2nd ed. in brackets where materially different). "Unexplained R" ≈ (100 − sensitivity)% of phenotypically resistant isolates are NOT flagged by catalogued Group 1+2 variants — this is the catalogue's own false-negative share and the ceiling of achievable headroom.

### First-line

**Rifampicin (RIF) / rifabutin (RFB)**
- Mechanism: near-exclusively *rpoB* RRDR (81-bp) target mutations; Ser450Leu dominant. Compensatory *rpoA/rpoB/rpoC* mutations restore fitness but don't change the resistance call.
- Diversity: low; RRDR-concentrated, well enumerated (27 Group-1, 121 Group-2 variants v3).
- WHO v3 sens/spec/PPV: **92.2 / 97.4 / 93.9** (v2: 93.3/96.9/94.2). RRDR grading rule carries it.
- Unexplained R: ~7.8%. Mostly borderline/occult *rpoB* (e.g. I491F outside RRDR — caught by the RRDR+LoF rules now) and reference-standard pDST noise among S-phenotype carriers.
- Lineage: v3 catalogue sens by lineage — L1 86.2, L2 96.0, L3 92.6, L4 91.2. L1 lags.
- Heteroresistance: minor (≤75→25% AF adds ~1.1%).
- CRyPTIC R count (qualified): RIF 7,094; RFB 6,979. **High power.**
- Verdict: **saturated**, target-mutation drug. No biology headroom for ML.

**Isoniazid (INH)**
- Mechanism: *katG* (prodrug activation, Ser315Thr dominant) + *inhA* promoter/coding (low-level; additive when linked); *ahpC* compensatory (v3 added an ahpC grading rule).
- Diversity: moderate; *katG* LoF diverse but LoF rule captures them.
- WHO v3 sens/spec/PPV: **91.1 / 98.0 / 96.6** (+ahpC upgrade 91.8/97.9/96.4).
- Unexplained R: ~8.9%. *katG* LoF rule + ahpC already mop up most.
- Lineage: well-balanced.
- CRyPTIC R count: 9,321. **Highest power of any drug.**
- Verdict: largely saturated. The one biological angle (below) is *katG* LoF-burden encoding, but the catalogue LoF rule is already strong.

**Ethambutol (EMB)**
- Mechanism: *embB* arabinosyltransferase target (M306V/I, G406, Q497). Stepwise, additive MIC build-up.
- WHO v3 sens/spec/PPV: **80.2 / 93.2 / 70.8** (unchanged from v2; "no new mutations endorsed").
- **Borderline is the core problem**: *embB* M306V/I sit right on the ECOFF; CRyPTIC/EUCAST correspondence questioned the EMB ECOFF (Kahlmeter & Turnidge; Köser & Maurer, Eur Respir J 2023, in role1 notes). Low PPV (70.8) = many *embB* carriers test S.
- Lineage: v3 sens L1 78.7, L2 85.2, L3 79.4, L4 76.9.
- CRyPTIC R count: 3,224.
- Verdict: **saturated for the binary call** — the project already found a calibration refit captures cross-lineage EMB gains. Borderline/MIC-level is an ordinal story, not a new-signal story. Do not re-chase.

### Fluoroquinolones

**Levofloxacin (LFX/LEV) & Moxifloxacin (MXF)**
- Mechanism: *gyrA* QRDR (D94x, A90V, S91P) and *gyrB*; low- vs high-level split (D94G/N/H/Y/A94 high-level).
- WHO v3: LFX **81.3 / 97.8 / 88.2**; MXF **82.9 / 95.2 / 73.8**.
- Heteroresistance: real (≥25% AF adds ~5%).
- **Lineage effect (documented)**: v3 states L3 has intrinsically lower MXF MICs → low-level *gyrA* mutants in L3 backgrounds are more often pDST-misclassified as S for MXF; MXF PPV for L3 significantly lower. WHO is moving to LFX as representative FQ.
- CRyPTIC R count: LEV 2,908; MXF 2,446.
- Verdict: **saturated** (calibration captures it, per project). The L3-MXF effect is a known catalogue caveat, not fresh ML headroom.

### Injectables / Group C

**Amikacin (AMK)**
- Mechanism: *rrs* 16S rRNA target (1401A>G large MIC jump) + *eis* promoter overexpression (-14C>T, modest MIC).
- WHO v3 sens/spec/PPV: **71.1 / 98.9 / 84.0**.
- **Epistasis (documented, exploitable)**: *eis* -14C>T **cannot** confer AMK resistance if *eis* is LoF — i.e. the same variant is R or S depending on a second-site LoF. v3 flags this explicitly and says phasing is hard in practice. This is a true genotype-context problem the enumerated catalogue handles only with a disclaimer.
- Lineage: v3 sens L1 43.9, L2 79.3, L3 60.3, L4 65.5 — big spread.
- CRyPTIC R count: 1,386 (qualified ~1,273). Moderate power.
- Verdict: **moderate headroom via epistasis encoding** (eis↔LoF), but resistant counts are modest.

**Kanamycin (KAN)**
- Mechanism: *rrs* 1401A>G, 1402C>T, 1484G>T; *eis* -14C>T (strong for KAN). Cross-resistance with AMK/CAP.
- WHO v3: **66.5 / 97.9 / 80.9**. Same eis epistasis caveat.
- CRyPTIC R count: 1,680. No longer WHO-recommended (research only).
- Verdict: moderate; secondary to AMK.

**Ethionamide (ETH/ETO)**  ★ headroom candidate
- Mechanism: **two routes** — (a) *inhA* promoter-up / *fabG1-inhA* (shared with INH, cross-resistance), and (b) **loss of prodrug activation via *ethA* (EthA monooxygenase) LoF** — frameshifts/stops/indels scattered across a large non-essential gene. Also *ethR*, *mshA*, *ndh*.
- **Diversity: very high.** v3 Table 3 lists **4 Group-1 + 424 Group-2** variants; 391 of the Group-2 are *ethA* classified purely by the "any *ethA* LoF → R" rule. This is the most diffuse allelic landscape of any drug here.
- WHO v3 sens/spec/PPV: **73.8 / 90.2 / 63.6** — **lowest specificity and lowest PPV of the core drugs.**
- Unexplained R: ~26% of resistant isolates not captured; AND low PPV means many catalogued calls are wrong at the binary cut because *ethA*/*inhA* mutations give modest, overlapping MIC rises (stepwise/additive).
- Lineage: v3 sens L1 71.6, L2 72.9, L3 61.4, L4 80.0 — L3 notably low.
- CRyPTIC R count: **2,712 qualified** (2,791 all-quality). **Good power.**
- Verdict: **strong headroom** — diverse *ethA* LoF + additive multi-hit biology is exactly what a gene-level LoF-burden model can exploit beyond an enumerated list.

**Streptomycin (STM)** — not on the project's named 13 for UKMYC focus here; *rpsL/rrs/gid*. Skipped (not a target).

### New/repurposed drugs (Group A/B) — rare-variant, LoF-driven

**Bedaquiline (BDQ)**  ★★ top headroom candidate
- Mechanism: (a) *atpE* target (ATP synthase c-subunit) — rare, large effect; (b) **dominant route = efflux de-repression: LoF in *Rv0678* (mmpR5), the repressor of the *mmpS5-mmpL5* pump** → overexpression → BDQ **and** CFZ cross-resistance (Hartkoorn 2014, aac.00037-14 ✓); (c) *pepQ* LoF.
- **Diversity: high and LoF-dominated.** *Rv0678* is a small regulator tolerating many independent frameshifts/stops/missense in its DNA-binding and dimerisation domains. v3: 17 Group-1 + 127 Group-2 (61 of the Group-2 are pepQ/Rv0678 LoF-rule). Enumerating them all is a losing game — new frameshifts appear constantly.
- WHO v3 sens/spec/PPV: **55.0 / 98.9 / 77.6** (v2 only 49.4). Big recent jump but still **nearly half of resistant isolates unexplained at 75% AF**.
- **Heteroresistance: largest of any drug** — dropping AF 75%→25% adds **+11.3%** sensitivity (v3), the single biggest heteroresistance signal in the catalogue. Minor-allele frequency is real BDQ signal.
- **Epistasis (documented, exploitable)**: *Rv0678* mutations **cannot** confer resistance if *mmpL5* is itself LoF (pump dead). v3 adds this as an explicit rule; it is a genuine genotype-context effect.
- Lineage: v3 sens L1 76.2, L2 69.3, **L3 56.7**, L4 64.1 — L3 lags badly.
- CRyPTIC R count: **255 qualified** (268 all-quality). **Low power — the key constraint.** L2 73, L3 27, L4 55, L1 6.
- Verdict: **biologically the richest headroom** (diverse LoF + heteroresistance + epistasis) but **statistically power-limited.** Pool with CFZ (shared mechanism) to gain power.

**Clofazimine (CFZ)**  ★ headroom candidate (pair with BDQ)
- Mechanism: **same *Rv0678*/mmpL5 efflux route, cross-resistant with BDQ** (Hartkoorn 2014 ✓). *Rv1453* reported (role1 notes). Partial, not complete, cross-resistance.
- WHO v3 sens/spec/PPV: **17.5 / 98.8 / 39.8** — **by far the worst sensitivity and PPV of the core drugs.** v3 attributes the poor gDST to pDST technical variability + small relative MIC rises from *Rv0678* for CFZ.
- Unexplained R: ~82%. Enormous gap — but much is pDST noise, not learnable signal.
- Heteroresistance: AF 75→25 adds ~4.9%.
- Lineage: v3 sens wildly uneven — L1 8.7, L2 20.0, **L3 50.4**, L4 15.3.
- CRyPTIC R count: **731 qualified** (1,013 all-quality). Moderate.
- Verdict: **headroom exists but confounded by phenotype noise.** Best used jointly with BDQ (shared *Rv0678* genotype) so the cleaner BDQ phenotype anchors the shared efflux signal.

**Delamanid (DLM)**  ★ headroom candidate (biology clean, power weak)
- Mechanism: **prodrug activation cascade — LoF anywhere in *ddn*, *fbiA*, *fbiB*, *fbiC*, *fgd1*, *Rv2983*** abolishes F420-dependent activation → R. Cross-resistant with pretomanid for most of these.
- **Diversity: very high, LoF across six genes.** v3: 0 Group-1, 36 Group-2 (29 by the LoF rule). Intrinsic L1 effect is on pretomanid, not DLM.
- WHO v3 sens/spec/PPV: **17.5 / 99.9 / 77.5** (v2 ~14.7). Low sensitivity.
- Unexplained R: ~82%, but v3 says this is largely **false-resistant pDST** at ~2% true prevalence, plus rare Group-3 variants. Pipeline artefact warning: fbiC repeat deletions mis-called as frameshift.
- CRyPTIC R count: **374 qualified** (470 all-quality). **Low power.** L2 73, L3 21, L4 53.
- Verdict: cleanest LoF-burden biology (six-gene activation pathway) but **phenotype prevalence/noise + low counts** cap power. Secondary.

**Linezolid (LZD)**
- Mechanism: *rrl* (23S rRNA) and *rplC* C154R only. Rare targets.
- WHO v3 sens/spec/PPV: **32.0 / 99.8 / 79.3**. v3 states observed sensitivity is likely an **underestimate because the pDST reference standard PPV is low at ~2% prevalence** — i.e. much "unexplained R" is phenotyping noise, not missing genes.
- CRyPTIC R count: **313 qualified** (375 all-quality). **Lowest power.**
- Verdict: too few R + noise-dominated. Not a target.

---

## 2. Headroom summary table

Columns: CRyPTIC qualified R count (power) · WHO v3 combined sens / spec / PPV · % resistant unexplained (≈100−sens) · dominant mechanism · diversity/LoF · documented lineage or epistasis effect · ML-headroom verdict.

| Drug | R (qual.) | Sens | Spec | PPV | %Unexpl | Mechanism | Diversity/LoF | Lineage / epistasis effect | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| INH | 9,321 | 91.1 | 98.0 | 96.6 | ~9 | katG/inhA + ahpC | moderate | balanced | Saturated |
| RIF | 7,094 | 92.2 | 97.4 | 93.9 | ~8 | rpoB RRDR | low | L1 86.2 low | Saturated |
| RFB | 6,979 | (rpoB) | — | — | — | rpoB | low | — | Saturated |
| EMB | 3,224 | 80.2 | 93.2 | 70.8 | ~20 | embB target | low | borderline ECOFF | Saturated (ordinal only) |
| LEV | 2,908 | 81.3 | 97.8 | 88.2 | ~19 | gyrA/B | low | — | Saturated |
| **ETH** | **2,712** | **73.8** | **90.2** | **63.6** | **~26** | **ethA LoF + inhA** | **very high (428 vars)** | L3 61.4 low | **Strong headroom** |
| MXF | 2,446 | 82.9 | 95.2 | 73.8 | ~17 | gyrA/B | low | **L3 intrinsic low-MIC, misclass** | Saturated (known caveat) |
| KAN | 1,680 | 66.5 | 97.9 | 80.9 | ~34 | rrs + eis | moderate | **eis↔LoF epistasis** | Moderate |
| AMK | 1,273 | 71.1 | 98.9 | 84.0 | ~29 | rrs + eis | moderate | **eis↔LoF epistasis**; L1 43.9 | Moderate |
| **CFZ** | **731** | **17.5** | **98.8** | **39.8** | **~82** | **Rv0678/mmpL5 efflux** | **high LoF** | X-res w/ BDQ; L-spread | **Headroom (noisy)** |
| **DLM** | **374** | **17.5** | **99.9** | **77.5** | **~82** | **ddn/fbi/fgd1 LoF** | **very high LoF (6 genes)** | pipeline artefact; noise | Headroom (low power) |
| LZD | 313 | 32.0 | 99.8 | 79.3 | ~68 | rrl/rplC | low | noise-dominated | Not a target |
| **BDQ** | **255** | **55.0** | **98.9** | **77.6** | **~45** | **Rv0678/atpE/pepQ** | **high LoF** | **+11.3% hetero; Rv0678↔mmpL5 epistasis; L3 56.7** | **Richest biology, low power → pool w/ CFZ** |

Power note: the drugs with the biggest *biological* gaps (BDQ, CFZ, DLM) have the *fewest* resistant isolates (255/731/374). ETH is the one drug that combines a large catalogue gap (sens 73.8, PPV 63.6) with adequate power (2,712 R). This tension drives the recommendations in §4.

---

## 3. Biology-informed feature encodings ML papers have under-exploited

Standard CRyPTIC/BIG-TB ML uses presence/absence of catalogued variants (or one-hot per locus). That design structurally *cannot* generalise to unseen rare LoF alleles — which is exactly where catalogue sensitivity fails. Proposed encodings and why each adds signal:

1. **Gene-level LoF burden with positional weighting.** Collapse all frameshift/stop/start-loss/splice/large-indel events in a prodrug-activation or repressor gene into a continuous burden score, weighted by distance from the start codon (truncations nearer the 5′ end ablate more protein) and by fraction of the protein lost.
   - *Why*: WHO's own "any LoF → R" rule for *ethA*, *Rv0678*, *pepQ*, *ddn/fbiA-D/fgd1* is a crude binary version of this. A learned burden model generalises to **novel** frameshifts the catalogue has never seen — the dominant source of ETH/BDQ/DLM false-negatives. Directly attacks the ~26% (ETH) / ~45% (BDQ) unexplained share.

2. **Structural proximity to the binding/active site.** For target-enzyme genes, encode each missense by distance (Å) to the drug-binding pocket or catalytic residue (from solved structures / AlphaFold).
   - *Why*: separates functionally damaging target mutations from neutral surface variants; most useful for *atpE* (BDQ pocket), *gyrA* QRDR, less so for LoF genes.

3. **Promoter / operon up-regulation features.** Explicitly encode promoter-region and operon-context variants (e.g. *fabG1-inhA* promoter-up for ETH/INH; *eis* promoter for AMK/KAN; *mmpS5-mmpL5* operon state for BDQ/CFZ) separately from coding changes.
   - *Why*: promoter-up overexpression is a distinct quantitative mechanism giving modest additive MIC rises the binary catalogue underweights (drives ETH's low PPV).

4. **Rv0678 binding-site / domain encoding.** Partition *Rv0678* variants into DNA-binding domain vs dimerisation domain vs the rest, plus a LoF flag.
   - *Why*: not all *Rv0678* missense de-repress the pump equally; domain context should sharpen the efflux signal for BDQ/CFZ beyond a flat variant list.

5. **Minor-allele frequency (heteroresistance) as a continuous feature.** Use the actual within-sample AF of each resistance allele rather than a 75% call threshold.
   - *Why*: WHO v3 shows heteroresistance adds **+11.3% BDQ**, ~+5% FQ, measurable AMK/CFZ sensitivity. Hard-thresholding at 75% throws this away; a continuous AF feature recovers it. **Strongest single under-used feature for BDQ.**

6. **Epistasis interaction terms.** Encode explicit pairwise context: *eis*-promoter × *eis*-LoF (AMK/KAN — promoter variant is neutral if gene is dead); *Rv0678* × *mmpL5*-LoF (BDQ/CFZ — repressor loss is neutral if pump is dead); BDQ *Rv0678* × *pepQ* additive.
   - *Why*: these are documented in WHO v3 as rules the enumerated catalogue can only flag with a disclaimer because phasing is hard. A model given both loci can learn the interaction and *remove* false-resistant calls — improving specificity/PPV where the catalogue cannot.

7. **Lineage-specific neutral-polymorphism masking.** Mask known phylogenetic marker SNPs (Coll 2014 barcode-type lineage markers) so the model cannot learn lineage-as-resistance shortcuts; keep only lineage terms that reflect *intrinsic MIC shifts* (e.g. L1 pretomanid/AMK, L3 MXF/CFZ).
   - *Why*: prevents the BIG-TB-style concern that high AUC partly reflects lineage structure, not resistance — and is the honest LineageGuard framing (avoid predictive-association-as-causation). Improves cross-lineage generalisation, the project's whole premise.

---

## 4. Top recommendations — where a genuine, powerable gain over WHO is biologically most plausible

Ranked by (biological plausibility of a real signal beyond enumeration) × (statistical power in CRyPTIC v3.4.1) × (not already saturated by calibration refit).

### #1 — Ethionamide (ETH), LoF-burden model.  Expected direction: ↑ sensitivity AND ↑ PPV over catalogue.
- **Why biologically**: resistance is dominated by *ethA* loss-of-function spread across a large non-essential gene (424 Group-2 variants, 391 by the blanket LoF rule) plus *inhA* promoter-up — additive, stepwise, modest MIC rises. The catalogue's flat "any ethA LoF → R" plus enumerated list leaves sens 73.8 / PPV 63.6 (worst core-drug specificity). A learned gene-level LoF-burden + promoter feature should (a) catch novel frameshifts (the ~26% unexplained) and (b) use burden magnitude to resolve the additive MIC overlap that tanks PPV.
- **Why powerable**: **2,712 qualified resistant isolates** — the only strong-headroom drug with INH/RIF-class power. Enough for leave-one-lineage-out with usable CIs.
- **Falsifiable gain**: beat the catalogue (and a calibration-refit baseline) on Brier/sensitivity at matched specificity. Direction: positive on sensitivity; plausible PPV lift from burden-graded calls.

### #2 — Bedaquiline + Clofazimine (BDQ⊕CFZ) as a joint efflux task.  Expected direction: ↑ sensitivity, with AF + epistasis features.
- **Why biologically**: shared *Rv0678*/mmpL5 efflux mechanism (Hartkoorn 2014 ✓) means BDQ and CFZ carry the **same genotype** signal. BDQ has the largest heteroresistance effect in the entire catalogue (+11.3% from AF), a documented *Rv0678↔mmpL5* epistasis the catalogue only disclaims, and diverse LoF the enumerated list can't keep up with (sens still only 55.0). Three under-used features (LoF burden, continuous AF, epistasis term) map directly onto the three documented BDQ gaps.
- **Why powerable (only by pooling)**: BDQ alone 255 R, CFZ alone 731 R — individually weak. **Joint modelling of the shared *Rv0678* genotype** (predict both phenotypes from one efflux representation, with BDQ's cleaner phenotype anchoring the noisier CFZ) raises effective power and is itself a novel framing not done on CRyPTIC leave-one-lineage-out. CFZ's phenotype noise (v3-acknowledged) is the main risk; the BDQ anchor mitigates it.
- **Falsifiable gain**: continuous-AF + LoF-burden + epistasis model beats catalogue BDQ sensitivity at fixed specificity on held-out lineages; epistasis term should *raise* specificity by removing *mmpL5*-LoF false-positives.

### #3 (secondary) — Delamanid (DLM), six-gene activation LoF-burden.  Expected direction: ↑ sensitivity; underpowered confirmation.
- **Why biologically**: the cleanest pure-LoF task — activation requires *ddn/fbiA/fbiB/fbiC/fgd1/Rv2983* all intact; any LoF → R. A multi-gene LoF-burden feature is the natural encoding, and nitroimidazole cross-resistance (DLM↔pretomanid) means the signal is biologically coherent.
- **Why only secondary**: **374 qualified R**, and WHO v3 explicitly warns most "unexplained" DLM resistance is **false-resistant pDST** at ~2% prevalence (plus an *fbiC* repeat-deletion pipeline artefact to filter). Power + phenotype noise cap a defensible positive. Use as a supporting arm / robustness check, not the headline.

**Drugs to NOT re-chase**: EMB, MXF, LEV (saturated; calibration refit already captures cross-lineage gains per project), RIF/RFB/INH (target-mutation, catalogue near-ceiling), LZD (too few R + noise).

### One-line strategic read
The project kept failing on EMB/MXF/LEV because those are *target-mutation* drugs where the catalogue is near its biological ceiling and only calibration moves. The real, un-mined headroom is in **loss-of-function prodrug-activation and efflux drugs (ETH, BDQ/CFZ, DLM)** where resistance is a *diverse, open-ended allelic set* that an enumerated catalogue structurally cannot keep up with — and where gene-level LoF-burden, continuous allele-frequency, and documented epistasis features are exactly the signals ML papers have not exploited. **ETH is the powerable headline; BDQ⊕CFZ is the high-novelty joint-efflux play; DLM is the clean-biology robustness arm.**

---

## 5. Caveats / honesty notes
- CRyPTIC is resistance-enriched by design (compendium paper, pbio.3001721) — it is NOT a prevalence sample; sensitivity measured here is not a real-world error rate.
- Low-prevalence drugs (BDQ/CFZ/DLM/LZD) have substantial pDST reference-standard noise acknowledged by WHO v3; a "gain" over the catalogue partly reflects imperfect ground truth. Any positive must survive this (e.g. restrict to high-confidence phenotypes, report both).
- The endpoint remains a research ECOFF binary, not clinical resistance. No causal/clinical claims.
- Lineage terms must mask phylogenetic-marker SNPs; keep only intrinsic-MIC lineage effects, consistent with the project's constraint against treating predictive association as causation.
- Unverified items: none of the quantitative claims above are unverified; the *Rv1453*/CFZ and the structural-pocket-distance feature rest on secondary mechanism literature not re-extracted in full this pass — flag **[mechanism cited via WHO v3 reference list; primary body not re-read]** if used verbatim in the paper.
