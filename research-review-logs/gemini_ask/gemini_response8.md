**Q1. Methodological Soundness, A47 Pre-Specification, and Reporting the Failed Bridge**

Fixing deterministic pipeline bugs discovered on a technical bridge set and re-validating on a fresh, strictly disjoint CRyPTIC sample is methodologically sound *only because* the external Study H labels remain sealed and the locked model (`f8509247`, $\tau = -0.2252$) is unchanged. However, a skeptical reviewer will immediately suspect you of tuning the variant caller to mimic CRyPTIC quirks after failing the gate (`98/100` ETH predictions).

To insulate A47 from "tuning to the bridge" criticism, the pre-specification document must explicitly record:

* **Full provenance:** State the failed A46 commit (`ad6c5456`), the failed seed (`20261114`), and the two post-commit crash fixes (mate-desync unpaired fallback and whole-gene deletion division-by-zero).


* **Blinding attestation:** Certify that Study H external FASTQs and sealed phenotypes were never accessed during the A46 root-cause audit.


* **Specification alignment (no new free parameters):** Frame all three changes as restoring alignment with the frozen A45/model spec rather than post-hoc tuning—enforcing the pre-planned $\ge 95\%$ breadth at $5\times$ QC, matching the locked model's $\text{FRS} \ge 0.75$ feature definition, and replacing the ad-hoc gate script heuristic with the actual locked scorer (`f8509247`).


* **Disjoint sampling and stopping rule:** Hard-exclude all 100 isolates from seed `20261114`, pre-register the new PRNG seed, and commit to a strict one-shot rule (if the second bridge fails, no further iterative adjustments on CRyPTIC are permitted for confirmatory claims).



You **must** report the failed `20261114` bridge (`1593/1608` per-variant, `152/157` 5-gene, `98/100` ETH, `9/9` large deletions) alongside the root-cause analysis and the A47 re-validation. Omitting a failed pre-specified gate is undisclosed selective reporting.

**Q2. Coordinate-Sorted Runs: Upfront Detection vs. Fix (a) vs. QC Exclusion**

Do **not** simply exclude coordinate-sorted runs by QC. Coordinate-sorted FASTQs in ENA typically originate from BAM-to-FASTQ re-exports by specific submitting centers or legacy pipelines (whether specific cohorts in FIND XDR, Seq&Treat, or BV-BRC are enriched for this is *unverified*). Dropping them introduces informative missingness correlated with study center, sequencing era, or resistance phenotype, while unnecessarily shrinking your sample size.

Fix (a)—fetching the full file whenever a capped run falls below $95\%$ genome breadth at $5\times$—catches severely truncated runs like `ERR2184288`, `ERR2184543`, and `ERR2510676` (`47–77%` breadth), but it has a blind spot: a high-depth, coordinate-sorted run could theoretically reach $95.1\%$ breadth under the byte cap while leaving the terminal $4.9\%$ of `H37Rv` completely uncovered (creating false-negative calls or false whole-gene deletions in late coordinates). Combine upfront detection with fix (a): inspect the aligned coordinates of the first ~1,000 reads in the stream; if they are monotonically ordered or tightly clustered in early `H37Rv` positions, bypass the byte cap immediately, and retain fix (a) as a backstop for all other low-breadth runs. Only exclude an isolate by QC if it still fails $\ge 95\%$ breadth at $5\times$ after streaming the *entire* un-truncated FASTQ.

**Q3. Indel FRS Threshold: 0.75 vs. 0.90 vs. CRyPTIC Convention**

Use $\text{FRS} \ge 0.75$ directly. Because your locked model (`f8509247`) was trained on features defined at $\text{FRS} \ge 0.75$, applying an $\text{FRS} \ge 0.90$ post-filter in A46 introduced train-test feature mismatch and directly caused 4 false-negative homopolymer indels (`FRS 0.86–0.89`: 3 in `ethA`, 1 in `pncA`). Do not invent a separate "report 0.75–0.9 as minor" category unless the locked scorer (`f8509247`) explicitly takes a minor-allele indicator as an input feature. CRyPTIC's exact internal indel FRS convention is *unverified* from the provided summary, and adopting an external threshold that diverges from your locked model's training pipeline compromises feature integrity.

Regarding false-positive risk: homopolymer indels in the $0.75 \le \text{FRS} < 0.90$ band can arise from polymerase slippage, although `0.75` remains a strong majority read fraction and A46 had `0` false positives at `0.90`. However, in A46 your 5-gene recall was only `152/157 = 96.8%`; recovering the 3 `ethA` indels only raises it to `155/157 = 98.7%` (leaving 2 misses unexplained, presumably from the coordinate-sorted runs—exact gene breakdown of the 11 coordinate-sorted misses is *unverified*). Before locking A47, verify on the existing `20261114` VCFs that lowering indel FRS to `0.75` adds zero false positives across all 1,608 sites, and enforce a minimum local read depth (e.g., $\ge 5\times$ supporting reads) so low-coverage artifacts (such as 3 of 4 reads yielding `FRS = 0.75`) cannot pass.

**Q4. Gate Rule for ETH Predictions: Locked Scorer, 99/100 Bar, and QC Handling**

The bridge gate **must** use the locked scorer (`f8509247`) rather than a simplified proxy rule ("any large `ethA` deletion = R"). Validating a proxy heuristic that differs from the actual Study H prediction engine defeats the purpose of a pipeline bridge and caused the avoidable mismatch on `ERR4797044`. Note a critical ambiguity you must resolve in A47: CRyPTIC outputs ternary labels (`R`, `S`, and `U` for unknown, as in `ERR2184288` and `ERR4797044`), whereas your locked model applies a continuous threshold ($\tau = -0.2252$) for burden rescue. Since CRyPTIC genotypes lack phenotypes in the gate check, "ETH prediction match vs CRyPTIC" is comparing your **catalogue-rule component** (or a defined `R/S/U` mapping) against CRyPTIC's catalogue prediction—state that mapping explicitly in A47.

Do **not** lower the `99/100` (`99%`) concordance bar. However, scoring prediction concordance on isolates that fail pre-specified pipeline QC ($\ge 95\%$ breadth at $5\times$) is a design flaw, because QC-failing isolates would never be scored in Study H. For the new bridge, pre-specify:

1. Full-file retry (fix a) must rescue coordinate-sorted runs so that $\ge 98\%$ of sampled runs pass the $\ge 95\%$ at $5\times$ QC gate.


2. The $\ge 99\%$ ETH prediction match and $\ge 99\%$ variant agreement apply to **QC-passing isolates** (with pre-ordered replacement draws from the same seed if any isolate genuinely fails full-file QC).


3. Add a separate pre-specified variant recall floor (e.g., $\ge 98\%$) specifically for the **5 scored genes**, because diluting 157 variants in the 5 model genes with 1,451 variants across 23 unscored AMR genes allowed A46 to pass the aggregate variant gate (`99.07%`) while failing inside the target genes (`96.8%`).



**Q5. Additional Reviewer Rejection Risks and Single Cheapest Checks**

* Mixing 1,041 read sets with 5 assemblies: `bwa-mem + bcftools` with `FRS >= 0.75` and depth-based deletion heuristics cannot be defined identically on static fasta contigs. *Cheapest check:* Restrict primary H1 analysis to the 1,041 read isolates and report the 5 assemblies only as a secondary sensitivity row.


* Unexplained misses in the 5 scored genes: Five misses occurred in the 5 scored genes (`152/157`), of which only 3 are explained by `ethA` homopolymer indels. *Cheapest check:* Inspect the remaining 2 misses in the existing A46 BAMs right now to confirm they came from the 3 coordinate-sorted runs and not an unaddressed caller bug.


* Byte-cap sensitivity to read length and host contamination: A fixed compressed-byte cap yields widely varying effective depth across different Illumina platforms, read lengths, quality encodings, or sputum host-DNA fractions. *Cheapest check:* Require median target depth $\ge 30\times$ across the 65 target regions (alongside $\ge 95\%$ genome breadth at $5\times$) to pass the cap without full-file retry.


* Cross-contamination / mixed infections inflating burden scores: Lowering the threshold to `FRS >= 0.75` makes the burden model vulnerable to mixed strains that introduce spurious minor alleles. *Cheapest check:* Count genome-wide mixed SNPs ($0.15 \le \text{FRS} \le 0.85$) from your existing `H37Rv` `bcftools` calls and flag/exclude isolates exceeding a pre-set contamination cutoff (e.g., $>100$ mixed sites).


* Cohort and lineage confounding: Study H pools heavily resistant cohorts (`FIND XDR` 506, `Seq&Treat` 378) with `BV-BRC` (133), `Mexico` (21), and `Israel` (8); lineage-associated background variants can create spurious AUROC in pooled evaluations. *Cheapest check:* Assign major TB lineages from your existing `H37Rv` VCFs using standard barcoding SNPs (zero extra compute) and report rule-negative AUROC stratified by cohort and lineage.


* Silent accuracy degradation from the mate-desync fallback: Aligning reads as unpaired when ENA mate files desync disables paired-end insert-size evidence, degrading indel and deletion calls in `ethA`. *Cheapest check:* Log a boolean flag whenever unpaired fallback triggers and verify whether any discordant calls or coverage drops occur in those isolates.



**Q6. Full 1,046-Isolate External Run vs. Smaller Subset**

Run the **full 1,046-isolate cohort** (at minimum all 1,041 short-read runs). A ~170 GB streamed transfer taking ~14–16 hours on a 4-core machine with 243 GB disk is a single overnight job, not a prohibitive barrier. More importantly, H1 tests whether the **catalogue rule-negative** AUROC lower confidence bound exceeds `0.55`. Because external phenotypes are sealed, the exact number of rule-negative ETH-resistant isolates among the 1,046 samples is *unverified*. Once catalogue-positive isolates (`ethA` loss-of-function, `inhA` promoter, etc.) are removed, the remaining rule-negative resistant count is typically small, and the standard error of the AUROC scales with $1/\sqrt{\min(N_{\text{R, rule-neg}}, N_{\text{S, rule-neg}})}$. Subsampling to save 8–10 hours of wall-clock time will widen your confidence interval and risk failing the `>0.55` lower bound purely from loss of statistical power, while inviting reviewer accusations of post-hoc cohort selection after A45 was frozen.

**Q7. Final Verdict: Step-by-Step Execution Plan**

1. **Close the A46 5-gene audit on existing files:** Verify in the `20261114` BAM/VCF files that the 2 remaining misses in the 5 scored genes (`152/157` total, minus the 3 `ethA` indels) occurred in the 3 coordinate-sorted runs, and confirm that setting $\text{FRS} \ge 0.75$ (with $\ge 5\times$ allele depth) produces zero false positives across the 1,608 bridge sites.


2. **Draft and commit Amendment A47 before touching new data:** Lock in (i) upfront coordinate-sort detection on the first ~1,000 reads plus full-file retry whenever breadth is $<95\%$ at $5\times$ or target depth is inadequate, (ii) $\text{FRS} \ge 0.75$ for SNPs and indels matching `f8509247`, (iii) exact locked-scorer catalogue/burden evaluation with explicit handling of CRyPTIC `U` calls, (iv) automated logging of mate-desync fallbacks and mixed-infection het-SNP counts, and (v) a hard exclusion of the 100 `20261114` isolates with a newly pre-registered seed.


3. **Execute the fresh 100-isolate CRyPTIC bridge (~16 GB, ~1.5 h):** Require all pre-specified gates to pass on QC-passing isolates—$\ge 99\%$ overall variant agreement (`>=300` sites), $\ge 98\%$ variant agreement inside the 5 scored genes, $\ge 99\%$ ETH prediction agreement, and $100\%$ large-deletion recall. If it fails, stop and downgrade to exploratory analysis.


4. **Stream and score the full Study H cohort (~170 GB, ~14–16 h):** Run all 1,041 read-based isolates (plus the 5 assemblies flagged separately) through the locked A47 pipeline while phenotypes remain sealed, writing QC flags, lineage calls, and locked `f8509247` predictions ($\tau = -0.2252$) to a timestamped, SHA-256-hashed freeze file.


5. **Unblind once and report completely:** Unseal the Study H labels, compute the primary H1 rule-negative AUROC lower bound (`>0.55`) on QC-passing read isolates alongside cohort/lineage-stratified and assembly sensitivity tables, and report both the failed A46 bridge (`20261114`) and passed A47 bridge transparently.