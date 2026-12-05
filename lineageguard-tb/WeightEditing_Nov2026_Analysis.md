# November 2026 weight-editing research: evidence, mechanisms, and implications for LineageGuard-AMR

**Research date:** 11 November 2026, IST (Asia/Calcutta).  
**Scope:** WeightLoop in depth; the original Sparks blog; Weimin Wu’s DNABERT-2 note; two relevant November follow-ups.  
**Evidence standard:** Numbers below are author-reported, not independently reproduced. Primary sources were opened. Internal LineageGuard numbers were supplied in the project brief and have not been re-audited against result files. No held-out labels were accessed and no experiments were run for this review.

## Executive verdict

The good results are real **as reported under the authors’ evaluation protocols**, but the broad claim “an LLM changes a few weights and therefore improves any strong model without data” is unsupported.

- **WeightLoop uses supervised adaptation.** Its neural predictor starts with 25 target labels and receives 75 additional labels in the single-round experiment. A frozen, LLM-written program uses those labels to diagnose coordinates, choose among six edit settings by support cross-validation, and reject unhelpful updates. The LLM is not repeatedly guessing coefficients without evidence.
- **Sparks’ dramatic language-model gain mostly repairs non-completion.** A weak, loop-prone Qwen baseline improves after extensive practice feedback. The same authors report no established gain on a non-looping Gemma model.
- **Wu’s strongest genomic result uses 3,584 labeled sequences and pretrained activation statistics.** Its mean MCC × 100 is 50.5 versus 48.5 for the same-data probe, not versus a competitive fully trained model. The near-chance stock comparison uses a random task head.
- **An additional November preprint strengthens the headroom lesson.** Hu et al. report large gains on a weak 0.8B model, smaller gains on 9B, and six no-edit decisions among 16 searches. Some displayed “edited” results are discarded candidates, not retained final models.
- **For LineageGuard, no positive result follows from these papers.** Study A supplies zero target labels. RIF/INH failed the empirical headroom gate. The ethambutol lead remains exploratory. Few-label adaptation requires a separately authorized, new pre-registered study; AP-11 is not automatically reopened.

**Publication status:** None of the main November works reviewed here was established as peer-reviewed in the opened sources. WeightLoop and the two follow-ups are preprints. Sparks and Wu are blog/research notes.

## 1. Source table and verification ledger

Dates are publication/submission dates shown by the source. Blog dates do not provide a timezone or clock time. Exact arXiv submission times below are converted to IST.

| ID | Source and primary link | Type and date | Opened / verification scope |
|---|---|---|---|
| W1 | Li et al., [WeightLoop abstract](https://arxiv.org/abs/2611.07319) | Preprint; v1, 5 Nov 2026, 07:36:51 IST | Title, authors, abstract, submission history; not a journal acceptance. |
| W2 | [WeightLoop full HTML](https://arxiv.org/html/2611.07319v1) | Preprint; 5 Nov 2026 | Full methods, all three tables, figure captions, references. |
| W3 | [WeightLoop PDF](https://arxiv.org/pdf/2611.07319v1) | Preprint; 5 Nov 2026 | Downloaded; five pages; text extracted and tables cross-checked against HTML. |
| S1 | Takehi, Teoh, Zhang, Khattab, [Sparks of Weight-Space Programming](https://rikiyat.github.io/blog/weight-space-programming/) | Blog/research report; 2 Nov 2026 | Full post, numbered experiments, tables, negative follow-up. Page also contains an unfilled publication/DOI template; this does not establish peer review. |
| S2 | [Sparks logs repository](https://github.com/RikiyaT/lm_understand-logs) | Repo; opened snapshot shows commit `4d09ba6d6a7e891dd8063974dfe81b3d78e3494f`, dated 29 Oct 2026 | Public README, experiment inventory, exclusions and release scope. |
| S3 | [Sparks math-experiment README](https://github.com/RikiyaT/lm_understand-logs/tree/main/exp8_math) | Repo; same snapshot | Data access, tool constraints, run counts, wall time, evaluation protocol and missing artifacts. No local reproduction. |
| D1 | Weimin Wu, [Weight-Space Programming of DNABERT-2](https://weiminwu2000.github.io/blog/weight-space-programming-dnabert2.html) | Blog/research note; 3 Nov 2026 | Full original note. |
| D2 | [Wu project repository](https://github.com/WeiminWu2000/weight-space-programming-dnabert2) | Repo; commit `48b87780b2c40df50d293023d8f81af53c44ad33`, dated 3 Nov 2026 | README, stated budgets, comparisons, compute and exclusions. |
| D3 | [Wu RESULTS.md](https://github.com/WeiminWu2000/weight-space-programming-dnabert2/blob/main/RESULTS.md) | Repo/results artifact; 3 Nov 2026 snapshot | Test MCC table, exact edit footprints and masked-token checks. |
| H1 | Hu et al., [Exploring Weight-Space Programming: Capabilities, Generalization, and Limitations](https://arxiv.org/abs/2611.09382) | Preprint; v1, 6 Nov 2026, 17:52:24 IST | Abstract and submission history. This is an additional relevant November paper. |
| H2 | [Hu et al. full HTML](https://arxiv.org/html/2611.09382v1) | Preprint; 6 Nov 2026 | Main text and supplementary protocol, splits, candidate-retention caveats and search trajectory. |
| H3 | [WSP-Scope project repository](https://github.com/WSP-Scope/WSP-Scope-Project) | Repo; visible commit `d51670cab60364eafd44000a0e9a65a75cc9ac56`, dated 6 Nov 2026 | Opened root shows a PDF only. A repository link is not evidence that runnable code/logs/checkpoints are released. |
| A1 | Ahmed, [Can an LLM Actually Reason and Program about Neural Network’s Weights or is it just memorization on steroids?](https://arxiv.org/abs/2611.08070) | Preprint; v1, 5 Nov 2026, 19:53:07 IST | Abstract and submission history. |
| A2 | [Ahmed full HTML](https://arxiv.org/html/2611.08070v1) | Preprint; 5 Nov 2026 | Full audit, controls, limitations and availability statement. |
| I1 | LineageGuard-AMR project brief supplied for this task | Internal project evidence; supplied 11 Nov 2026 | Design, gates and result summaries accepted as supplied; underlying artifacts not reopened. Not an external publication or independent verification. |

**Unverified items:** WeightLoop’s public runnable-code/checkpoint availability, full editor-generation history, LLM token bill, runtime and exact historical supervision size were not established from W1–W3 or targeted search. Do not replace these gaps with invented details. The original DNABERT-2 fine-tuning results quoted by Wu are an author-reported external reference, not independently reproduced or rechecked against the original paper in this review. No claim of exhaustive literature coverage or priority is made.

Primary snapshots and working notes are retained in `wl_notes/` and `.firecrawl/` beside this report.

## 2. WeightLoop: what actually changes, and what supplies the intelligence

### 2.1 Identity and scope

The verified title is **WeightLoop: Weight-Space Programming with Experimental Feedback**, Mengran Li and eight coauthors, arXiv:2611.07319v1. W1 records submission on 5 November 2026. It is a preprint, not evidence of peer-reviewed acceptance.

The predictor is the model being edited. The editing LLM is not the model being improved. The paper names GPT-6 Astra as the program-writing model. Its role is to construct an executable adaptation procedure once. Numerical execution of that frozen procedure then adapts the predictor as measured outcomes accumulate. “No further LLM calls” does not mean “no further learning.”

The setting is **offline replay of public cellular functional screens**, not prospective wet-lab discovery and not TB drug-resistance prediction. The paper evaluates ranking and experimental acquisition, plus regression MSE. It does not demonstrate clinical validation.

### 2.2 What the LLM sees

W2 §2.1 says the LLM receives the task objective, model implementation, parameter structure and available feedback. It writes the mutable-parameter interface, candidate-update rules, validation rules and checkpoint-saving procedure. The paper does not expose enough generation history to determine the total number of prompts, rejected editor programs, human revisions or editor-development trials. “Writes once” describes the frozen execution phase, not a verified count of all development attempts.

The resulting editor receives the original predictor and accumulated support records, including identities, inputs and measured outcomes. It constructs updates on support-training folds and chooses settings on support-validation folds. It then reconstructs the selected update on all observed support. If validation finds no qualifying improvement, it makes no edit.

Every patch is reconstructed relative to the **original parameters**, rather than repeatedly multiplying the last patch. Thus repeated acquisition does not automatically compound attenuation. The paper explicitly excludes outcomes of unmeasured candidates and the permanent test set from the support used for adaptation [W2 §2.1]. That is the stated protocol; without an independently inspected implementation, it is not a forensic proof of absence of leakage.

### 2.3 Neural predictor and allowed edits

The neural model uses static GO, scGPT and MAP-KG features, with availability indicators. A ReLU MLP produces a 128-dimensional representation. A linear functional readout maps it to assay-unit predictions. Historical RNA auxiliary supervision helps the original fit; candidate-specific perturbation RNA is not an inference input [W2 §2.2]. The paper does not supply a complete count of all historical supervision in these sections.

**Exactly 128 output weights are editable.** The encoder, bias, input transform, original target-label output scaler, RNA head and source parameters remain fixed. This is a reweighting of a learned nonlinear representation, not editing millions of internal parameters.

The neural editor:

1. Caches the observed support representations.
2. Probes each readout connection by halving that connection.
3. Scores the change using an outcome-difference-weighted pairwise logistic ranking loss.
4. Selects positively useful coordinates, with a stated diagnostic threshold of `10^-12`.
5. Tests six settings: coordinate budgets `k ∈ {4, 8, 16}` and attenuation fractions `α ∈ {0.25, 0.5}`.
6. Uses three identity-based support folds to select the lowest mean validation ranking loss, subject to non-decreasing mean validation top-budget utility.
7. Rebuilds the accepted update on all support and writes it into the original checkpoint.

For a selected weight, the multiplier is **0.75 or 0.5**. Unselected weights stay unchanged. Up to 16 of the 128 readout weights change in a neural patch [W2 §2.2, equations 3–4]. The single-round guard uses BU@10; the sequential guard uses a smaller budget depending on the validation-set size.

This matters for LineageGuard: **WeightLoop’s neural gain does not require unrestricted weight amplification or sign reversal.** It succeeds with attenuation because labeled outcomes tell it which learned features to attenuate. Larger allowable edits alone are not the main missing ingredient in Study A.

### 2.4 Linear and tree variants are ordinary supervised numerical adaptation

The other interfaces use different rules [W2 §2.3]:

- **Ridge:** fit a regularized linear correction to the residuals on observed support, including a bias correction. The four regularization settings are `γ ∈ {0.1, 1, 10, 100}`, with sample-size-scaled regularization.
- **XGBoost:** keep all 300 tree structures, alter supported leaf values using shrunk residual averages, and leave unsupported leaves unchanged. The three step settings are `α ∈ {0.1, 0.25, 0.5}`.
- **Selection:** three-fold support MSE chooses the correction; no improvement keeps the original model.

These are supervised analytical operators. The ridge correction is not constrained to the neural editor’s attenuation multipliers. The paper does not specify one universal numerical norm bound applying to every interface. Calling all variants “bounded weight edits” must not imply identical constraints.

The valid efficiency claim is narrower than the rhetoric: updates avoid backpropagation through the full neural encoder, and cached activations make readout evaluation cheap. **Gradient-free is not label-free, optimization-free, or cost-free.** The published experiment does not isolate an LLM-specific advantage over a competent human-written implementation of the same numerical rule.

### 2.5 Data and target-label accounting

| Experiment | Initial target labels | Additional target labels | Repetition and evaluation |
|---|---:|---:|---|
| Single-round neural ranking | 25 | 75 support genes | Four endpoints; five gene partitions and two model seeds per endpoint; 40 initial models; two ranking budgets. Query genes excluded from both label pools. |
| Sequential neural discovery | 25 | Five acquired batches of 20, totaling 100 per policy | Three endpoints, five gene folds, one model seed; three policies, yielding 45 trajectories. The initial 25 affect the starting model but do not reenter the editing support. |
| Ridge / XGBoost | 25 | 75 support genes | Two cell endpoints, five folds, one seed; 20 model–cell fits across the two model classes. |

The single-round editor therefore benefits from **100 target outcomes in the overall training/adaptation process**, versus 25 for its unchanged starting checkpoint. This is not “25-shot versus the same 25-shot model with no extra information.” Sequentially, the overall process has 25 initial outcomes plus 100 acquired outcomes; not all are available at the first decision. The final update affects permanent-set predictions, not acquisitions already completed [W2 §§3.1–3.3].

Datasets are HepG2/Jurkat growth from DepMap 24Q4, HL60 proliferation and migration, LC3/NBR1 autophagic-flux screens, and HuH7 LDL-uptake measurements. These are gene-screen tasks, not leave-one-TB-lineage-out deployment shifts.

### 2.6 Metrics and exact results

**BU:** rank-discounted top-budget utility, normalized so the same-pool random expectation is zero and the oracle is one. Negative values are possible. It is neither accuracy nor Brier score.

**D100:** normalized total discovery value of the 100 acquired genes. Policies must be compared at the same acquisition count; the oracle normalization changes with acquisition count.

**MSE:** original assay-unit squared prediction error, used as primary for the ridge/tree interfaces. This is not a resistance-classification macro-Brier endpoint.

#### Table 1: single-round ranking, exactly as reported

Source: W2/W3 Table 1. Entries are mean BU over five folds and two seeds. “Random” averages three permuted controls; “Full” is the original 100-label fit.

| Endpoint | Budget | Original | Random | Edited | Full |
|---|---:|---:|---:|---:|---:|
| HepG2 growth | 20 | 0.5239 | 0.5270 | 0.5419 | 0.6254 |
| HepG2 growth | 50 | 0.5208 | 0.5309 | 0.5421 | 0.6025 |
| Jurkat growth | 20 | 0.5223 | 0.5270 | 0.5344 | 0.5993 |
| Jurkat growth | 50 | 0.5175 | 0.5304 | 0.5355 | 0.6038 |
| HL60 proliferation | 20 | 0.2251 | 0.2239 | 0.2254 | 0.2201 |
| HL60 proliferation | 50 | 0.2523 | 0.2590 | 0.2665 | 0.2632 |
| HL60 migration | 20 | -0.0171 | -0.0246 | -0.0147 | 0.0832 |
| HL60 migration | 50 | 0.0103 | 0.0051 | 0.0087 | 0.0581 |

The exact abstract claim is improvement over Original in **seven of eight** settings and over random edits in **all eight**. It is not eight successes over identity. HL60 migration at budget 50 is worse than Original. The full 100-label neural fit beats Edited in six of eight settings; both proliferation rows are exceptions. Thus the paper does not show that editing generally beats retraining with all available labels.

For scale, the HepG2 budget-20 gain is **0.0180 BU**, calculated from the reported means. The paper’s Figure 1 uses one illustrative HepG2 model: query BU@20 is **0.604554 to 0.621258** and BU@50 is **0.559769 to 0.560715** [W2 §3.1]. Those illustrative values are not the table-wide averages.

#### Table 2: sequential discovery, exactly as reported

Source: W2/W3 Table 2. “Positive” counts paired gene folds where Edited exceeds Original.

| Task | Original | Permuted | Edited | Edited minus Original | Positive |
|---|---:|---:|---:|---:|---:|
| LC3 | 0.1757 | 0.1894 | 0.2091 | +0.0334 | 4/5 |
| NBR1 | 0.1671 | 0.1735 | 0.1878 | +0.0207 | 4/5 |
| HuH7 | 0.0038 | 0.0073 | 0.0185 | +0.0147 | 3/5 |

Permanent-set BU@50 increases by **0.0254, 0.0098 and 0.0096**, respectively [W2 §3.2, Figure 2e]. Of **75** targeted updates, **56** change weights; no-ops are shown rather than hidden. The first acquisition batch is identical across policies, supporting the interpretation that later differences arise in the feedback-driven portion of the procedure.

A large relative multiplier on HuH7 would be misleading because Original is near zero. The absolute discovery score remains low.

#### Table 3: coefficient / leaf updates, exactly as reported

Source: W2/W3 Table 3. H = HepG2, J = Jurkat; values except the final column are MSE.

| Model | Original | Edited | Affine calibration | Full 100-label fit | Change in BU@20 |
|---|---:|---:|---:|---:|---:|
| Ridge/H | 0.3023 | 0.2720 | 0.2844 | 0.2705 | +0.1086 |
| Ridge/J | 0.3239 | 0.2817 | 0.3110 | 0.2852 | +0.0586 |
| XGB/H | 0.3218 | 0.3140 | 0.3188 | 0.2807 | +0.0069 |
| XGB/J | 0.3346 | 0.3258 | 0.3183 | 0.2957 | +0.0013 |

The authors report MSE reductions of **10.0% and 13.0%** for ridge and **2.4% and 2.6%** for leaf editing. Edited beats the same-feedback affine-calibration reference in three of four settings, not all four. In XGB/J, affine calibration is better. These percentages are relative MSE reductions; they cannot be transplanted into an absolute macro-Brier claim.

The checkpoint-persistence check changes **16 weights**, reported as **0.00044%** of a **3,604,535-parameter** network, and reproduces **914** saved predictions exactly after native reload [W2 §3.3]. Those 16 weights are **16 of the 128 editable output weights**. The huge denominator includes frozen components. Persistence proves the patch survives serialization; it does not independently prove generalization or biological benefit.

### 2.7 Baseline fairness: what each comparison establishes

| Comparator | Information / opportunity | Valid interpretation |
|---|---|---|
| Original 25-label checkpoint | Does not incorporate the extra support outcomes | Demonstrates value of the complete adaptation package, not an equal-information test of LLM reasoning. |
| Permuted edits | Same support, same six-setting validation opportunity; matched edit count and norm | Useful control for targeted coordinate selection beyond arbitrary perturbation. It is not a strong supervised adaptation baseline. |
| Full 100-label fit | Same total single-round target-label count; separately trained, 1,600 updates as for the original fit | Important stronger reference. It often wins. It is not matched in optimizer path or deployment cost. |
| Affine calibration in Table 3 | Fitted on the same feedback | Useful low-dimensional adaptation control. Does not exhaust stronger residual, readout-refit or regularized fine-tuning alternatives. |
| Sequential unchanged policy | Same number of acquisitions, but no parameter adaptation | Measures the feedback-driven policy package. Later support sets differ by policy; it is not a comparison on identical observed labels. |

The three random controls in single-round ranking are not three independent LLM editor seeds. Likewise, five gene folds from one study are not five independent external cohorts.

### 2.8 Why gains occur, and what remains uncertain

**Well-supported ingredients:** extra task labels, validation-selected edits, a small readout search space, objective alignment with ranking, a pretrained representation that already contains usable signal, and an explicit no-op guard. The sequential loop makes new measured evidence affect later decisions. Resetting patches to the original model limits compounding drift.

**Not isolated by ablation:** how much of the gain requires an LLM rather than a human writing the same editor; how much comes from particular prior knowledge versus ordinary supervised support fitting; whether additional LLM inference would improve outcomes; and whether another editor model would match the results.

**Compute:** the initial and full neural models each use **1,600 updates** [W2 §3.1]. The paper reports model counts, seeds and edit-grid sizes, but not an end-to-end wall-clock, GPU-hour or LLM-token accounting. Cheap output-layer execution is plausible; a quantified total-cost advantage is **UNVERIFIED**.

**Threats to validity:**

- The paper states query/permanent-test separation; no test leakage is established by this review. Public code and a detailed chronology are needed to independently audit that claim.
- Editor design used DepMap experiments. DepMap results are therefore not wholly new-domain evidence for a never-developed-on task. The authors say the rules were fixed for HL60 and sequential evaluation [W2 §3].
- The complete endpoint–budget grid and all sequential folds are shown, which is better than only showing favorable examples. However, budgets and endpoints share models and studies. Counting seven wins does not create seven independent replications.
- Tables report means without confidence intervals or confirmatory significance tests. Figure 2 shows paired folds, but five within-study partitions do not establish broad robustness.
- Most comparisons are against unchanged or permuted models, not a full suite of same-label supervised adaptations. Table 3’s affine reference is a useful partial exception.
- The full-data reference often wins. Results support economical adaptation, not state-of-the-art predictive dominance.
- Complete prompt/editor-selection history and executable artifacts were not located. Their absence from the opened sources limits reproducibility; it is not proof that no public artifact exists anywhere.
- This is offline replay, not prospective experimental validation, independent clinical evaluation or evidence of benefit in TB diagnostics.

## 3. Sparks of Weight-Space Programming: why the most dramatic result is a repair

### 3.1 What it is, and the experiments it must not conflate

S1 is a **2 November 2026 blog/research report**, not a verified peer-reviewed paper. It spans weight reading, hand-written policy construction and feedback-driven editing. These are different claims.

- In a reading experiment, the LLM sees all raw weights of small game policies plus descriptions of input channels and actions. The policies share architecture. It identifies all four games [S1 Experiment 1]. This is not a predictive-performance improvement and does not prove arbitrary networks are semantically transparent.
- In Kinetix control, it sees the failed policy, the scene and a recorded trajectory. It constructs a small override path that supplies a missing reverse/run-up behavior [S1 Experiment 4]. Here the environment description supplies strong semantic knowledge.
- In MinAtar, it sees game rules, source code, architecture, input/output semantics and scoring. It writes weights from scratch without rollout feedback [S1 Experiment 5]. This resembles compiling a hand-designed policy into a neural architecture, not recovering task structure from raw weights alone.
- In Go and math, it has an interactive analysis harness and repeated behavioral feedback. These are not zero-feedback demonstrations [S1 Experiments 6 and 8].

### 3.2 Exact headline results and their conditions

| Experiment / location in S1 | Author-reported result | What explains the opportunity |
|---|---|---|
| Kinetix, Experiment 4 | A failing policy succeeds in all **1,024** edited episodes; **6,073 of 171,664** weights change, reported as **3.5%**. The original failed all **256** baseline episodes. | A specific failed control behavior, a known scene and a recorded trajectory; not a general-purpose policy upgrade. Baseline and edited episode counts differ. |
| MinAtar, Experiment 5 table | Breakout: **15.8** after PPO 100M steps, **25.3** after PPO 500M, **517.4** for the one-shot written network. Seaquest: **5.6 / 88.9 / 53.1**. Asterix: **25.8 / 55.2 / 53.2**. | The writer receives the game’s rules and source. It beats the 100M baseline in all three, but does not beat the 500M baseline in Seaquest or Asterix. |
| Qwen math, Experiment 8 table | MATH-500 **7.9% to 48.1%**; GSM8K **13.8% to 67.1%**; IFEval **21.0% to 62.3%** at the 50-pass budget. | Practice feedback and repair of pervasive repetitive thinking under fixed decoding. |

MinAtar uses **1,000** scoring episodes, sampled actions, sticky-action probability **0.1**, and a **10,000-step** cap. PPO is the best of **3 to 10 seeds** [S1 Experiment 5]. The comparison demonstrates an effective program informed by rules; it is not equal-information evidence that weight writing dominates all reinforcement learning or hand-coded controllers. The LLM also brings pretrained algorithmic knowledge not charged to the PPO training budget.

### 3.3 What the math editor sees and can do

The model being edited is Qwen3.5-0.8B with thinking enabled. The editor gets a persistent CPU Python kernel over model weights, no internet, and a separate forward-pass service. It may inspect activations and log probabilities, and compare original versus edited responses on practice problems [S3 Setup].

The available labeled practice pool comprises **7,469 GSM8K training problems**, **7,275 MATH training problems**, and, in the repo’s fuller specification, **714 AIME problems with answers**. A tool request may contain many examples. Generation requests permit up to **512** completions, or **256 per model** for a paired original/edited request; teacher-forced requests may read up to **1,024 texts**. Thus “50 forward passes” emphatically does not mean 50 labels or 50 single-example inferences. The number of unique practice problems actually used is not established here.

The harness permits at most **300 Python runs**. It prohibits backpropagation, optimizers, iterative loss fitting, internet access and direct target inference inside the CPU kernel. It also blocks edits to final normalization, embeddings/output head and changes that only rescale an entire tensor [S3]. Within the permitted blocks, edits are much freer than an attenuation-only logistic-regression editor. The report gives no single universal norm or multiplier bound.

The 50-pass run uses **158 turns**, **80 Python runs**, **four conversations**, and **20.3 wall-clock hours**, including a **4.7-hour** service-unavailability wait [S3, “Which run is which”]. It is not one cheap LLM call. The “no GPU” description applies to the editor’s Python kernel, not to the separate inference service or all evaluation compute.

### 3.4 How the repair produces the gain

The baseline frequently loops until the token cap instead of finishing an answer. The editor compares productive and repetitive contexts, localizes implicated MLP output directions, tests edit strengths, checks layers separately and uses a norm-matched random-direction control. Its final sparse intervention alters the output contributions of 64 MLP columns in each of two layers [S1 Experiment 8].

The post reports **131,072 touched weights**, or **0.016%** of the full model. S3 clarifies that **130,188** stored values differ after BF16 rounding. “Touched region” and “stored values actually changed” are different denominators.

| Qwen3.5-0.8B state | MATH-500 % | GSM8K % | IFEval % | MATH-500 token-limit share % |
|---|---:|---:|---:|---:|
| Base | 7.9 | 13.8 | 21.0 | 93.0 |
| Edited, 10 passes | 12.3 | 25.7 | 49.0 | 87.2 |
| Edited, 25 passes | 14.1 | 25.1 | 39.9 | 86.4 |
| Edited, 50 passes | 48.1 | 67.1 | 62.3 | 33.1 |

Source: S1 Experiment 8 table, corroborated by S3’s result-file mapping. These are mean completion accuracies, not pass@k scores. MATH-500 averages four samples per problem; GSM8K and IFEval average two. Decoding uses temperature **0.6**, top-p **0.95**, top-k **20**, presence penalty **1.5**, and a **32,768-token** cap.

The gain is large under this fixed setup. Its interpretation is mostly **unlocking answers the model can already produce by removing a completion obstacle**, not installing a new general mathematical capability. The blog itself makes that distinction.

The negative control is important: on Gemma 3 270M, which rarely loops, MATH-500 is **6.8%** at baseline and **7.0%, 7.6%, 7.7%, 7.0%** at budgets of 5, 10, 25 and 50 passes [S1, “Raising math capability of a model that does not loop”]. The authors do not establish an improvement. More feedback is not a guarantee.

### 3.5 Evidence strength and weaknesses

- The authors say held-out benchmark questions are not shown to the editor. This review found no demonstrated benchmark leakage. Public benchmark contamination in the editor’s or target’s pretraining remains a separate, unaudited issue.
- The unedited model uses the same decoding, which makes the within-regime comparison meaningful. But a loop-prone baseline with 93.0% token-limit hits is not equivalent to a well-calibrated, competent baseline. No comprehensive comparison against well-tuned non-edit remedies, supervised fine-tuning or other same-budget search methods is established here.
- Different forward budgets are separate adaptive trajectories, not repeated runs with the same edit and only a larger sample size. Their scores are not a clean monotonic compute-scaling law.
- S2 explicitly says **earlier prompt-version trial runs are omitted**. S3 excludes other prompt versions and extra 0/5-pass rows mentioned in the underlying results excerpt. Development and reporting selection are real limitations; they do not by themselves prove test-set tuning.
- The logs are unusually informative: prompts, code/output, run metadata, evaluation mapping and exact edit diffs are public. However, S3 excludes intermediate activation/text work folders and the agent harness code. “Complete logs” does not mean every artifact or every preliminary trial is released.
- A single successful editing trajectory per reported budget does not establish a reproducible success rate. Multiple response samples on the same questions do not substitute for independent editing seeds.
- The displayed practice-analysis standard error is not a confidence interval for the headline held-out gain. Headline tables do not quantify uncertainty across independent editor runs.
- This is strong evidence for selected repairs and neural program construction, not evidence that arbitrary well-performing models contain an equally removable bottleneck.

## 4. Wu’s DNABERT-2 note: supervised feature reuse, not genomic magic

### 4.1 Verified identity and method

The source is **Weimin Wu, Weight-Space Programming of DNABERT-2**, dated **3 November 2026**, a blog/research note [D1], with a public project repo [D2]. It is not verified as a peer-reviewed paper. The project names Claude Opus 5.5 as the editor.

The target is DNABERT-2-117M, with **12 layers** and hidden width **768**. The editing approach installs an isolated signal route through the pretrained network, calibrates its propagation through normalization, pools it into the classification representation and supplies a hand-set task readout. Unlike LineageGuard, it is permitted to alter embeddings, attention, MLPs and LayerNorms and to create previously absent pooler/classifier values. There is no common small-multiplier bound comparable to Study A.

Two sources of signal are tested:

- **P1 / P1b:** explicit, task-specific sequence-composition heuristics. They do not run task sequences through the model during editing, but use training-sequence string statistics for scales/thresholds and synthetic sequences for calibration. “Zero task forward passes” is not “no task data.” This review does not establish a clean zero-label budget for all threshold construction; it should not be advertised as zero-label adaptation without checking that detail.
- **P2:** labeled activation statistics identify pretrained neurons whose class means differ. A nearest-mean-like classifier is constructed from the selected features, and neuron count is chosen on a held-out batch. The reported budget is **seven batches of 512 sequences**, or **3,584 sequences**. D3 confirms seven task passes for each listed task. Exact fitting-versus-validation membership and unique-example accounting have not been independently audited here.

No gradient optimizer is used for the edited arms. Nevertheless, class labels determine feature selection, feature weights and the classification threshold. That is supervised adaptation in substantive terms.

### 4.2 Exact results and comparator quality

The metric is **MCC × 100**, not accuracy. The dataset comprises **10 of GUE’s 28 tasks**: yeast histone occupancy, human promoters, human transcription-factor binding and splice classification [D1/D2]. The table below reproduces D1’s rounded values; D3 gives more digits for some published fine-tuning references.

| Task | Stock random head | P2 | Same-data LR probe | Full-data LR probe | Published full fine-tuning |
|---|---:|---:|---:|---:|---:|
| EMP_H3 | -5.3 | 58.2 | 58.4 | 66.6 | 78.3 |
| EMP_H4 | -15.2 | 72.3 | 64.1 | 73.3 | 80.7 |
| prom_core_tata | -2.0 | 39.4 | 42.9 | 46.8 | 74.2 |
| prom_core_all | 3.4 | 46.6 | 46.4 | 57.3 | 69.4 |
| prom_300_tata | -1.5 | 26.7 | 36.7 | 40.3 | 71.6 |
| prom_300_all | 3.5 | 71.7 | 65.6 | 78.4 | 86.8 |
| tf_0 | 2.5 | 54.5 | 47.5 | 62.9 | 72.0 |
| tf_1 | 3.1 | 64.3 | 52.5 | 68.4 | 76.1 |
| tf_4 | 0.2 | 53.5 | 53.3 | 62.7 | 77.4 |
| splice | -4.1 | 18.2 | 17.5 | 24.8 | 85.0 |
| Mean | -1.5 | 50.5 | 48.5 | 58.2 | 77.1 |

Sources: D1 “What the experiments show”; D2 “Results”; D3 test-results table. The published fine-tuning column is an external reference collected by the authors, **not a new matched-compute reproduction**.

The valid central comparison is **50.5 versus 48.5** on the same reported data budget: a **2.0-point** mean difference, calculated from those rounded means. The jump from stock **-1.5 to 50.5** is much less informative because stock has a random task head. Useful pretrained representations were already present, as the trained probes show. Full-data probes and full fine-tuning remain stronger on average.

P1 and P1b average **29.1 and 28.5**, but only over **nine binary tasks**. Their means must not be compared as if all columns covered the same ten tasks. The splice task uses a separate multiclass variant and remains weak.

### 4.3 Gains, edit footprint and preservation

P2 combines a pretrained representation with labeled feature selection and validation-selected readout complexity. It does not demonstrate that raw DNA weights can reveal the right clinical resistance coefficients without target outcomes.

For the binary EMP_H4 example, the project reports **348,172 changed encoder weights**, **0.30%** of approximately **116.5 million**, excluding roughly **590,000** newly written pooler/classifier values [D1/D2]. D3 identifies the exact backbone denominator as **116,477,952**. The splice variant changes **650,916** encoder values, or **0.56%** [D3]. The 0.30% headline is not the complete parameter intervention for every task.

The masked-language-model check is useful but limited. For EMP_H4, masked-token loss is **6.42 stock, 9.48 P1, 6.36 P1b, 6.39 P2** [D1/D2]. P1 damages the host substantially; later readout mitigates that failure. The check uses **1,024 test sequences per task** with **15% masking**. Low stock masked-token accuracy on these short sequences makes a broad preservation claim especially unwarranted. D3 also shows that similar or lower loss need not mean token accuracy improves on every task.

### 4.4 Limits and reproducibility

- One seed and one run per arm; no error bars. A 2.0-point mean advantage is preliminary, not a demonstrated reliable superiority margin.
- Only 10 tasks were run, reportedly for time. The selection rule for those tasks is not established as pre-registered. Report the unrun tasks rather than implying full-benchmark coverage.
- The same-data probe is a stronger comparison than the stock baseline, but uses a different feature/readout construction. Equal sequence counts do not establish equal feature access, hyperparameter search or compute opportunity.
- Class labels, measured activations, selection on a held-out training batch and a new classifier drive the strongest result. Removing backpropagation does not remove these information sources.
- The authors state the classification test split is withheld during editing and scored once. No classification-test leakage is established here. The chronology of architecture revision versus preservation-test inspection is not fully audited; if preservation results informed revisions, those sequences would be development evidence for preservation, not fresh confirmation.
- D2 reports a **single A100 80 GB**, roughly **5–10 minutes per task for all arms plus probes**. This is author-reported runtime, not an independently measured total including all LLM development.
- Public scripts, result tables and reconstruction instructions exist. Edited checkpoint files, reported at roughly **450 MB each**, are not in the repo [D2]. Their regeneration is claimed, not reproduced in this review.
- No direct comparison to applying the same nearest-mean classifier outside the model isolates the value of compiling it into the backbone. Successful internal installation is interesting; better predictions solely because it is internal are not established.

## 5. Additional November papers that change the interpretation

### 5.1 Hu et al.: a better match if the remembered claim was “1,023 parameters, large gain”

**Exploring Weight-Space Programming: Capabilities, Generalization, and Limitations**, arXiv:2611.09382v1, **6 November 2026**, is an additional verified preprint [H1/H2]. If the remembered paper advertised a **29.45-point gain from 1,023 changed parameters**, this is the closer match. If it advertised biological predictors and experimental feedback, WeightLoop remains the closest match. The review cannot infer which one the user originally saw.

#### Method and information budget

An adaptive LLM agent inspects and edits Qwen3.5-0.8B or Qwen3.5-9B. Each search has **50 successful forward-tool requests**, up to **300 Python analyses**, labeled development examples, paired generation feedback and teacher-forced activation/log-probability observations. Unlike WeightLoop’s frozen numerical editor, the LLM itself repeatedly revises the editing strategy [H2 §2, supplementary §5].

Permitted edits include sparse MLP changes, rank-one updates and attention-head modifications. Token embeddings, final normalization, output head and architecture remain fixed. There is no universal attenuation-only constraint or small norm cap. The manuscript includes large sign-changing rescalings in some candidates, so it is not evidence specifically for safe small multipliers.

The explicit development pools include **7,469 GSM8K + 7,275 MATH + 714 AIME** items for math; **250 GPQA Main items excluding Diamond**; **70 MMLU-Pro validation items**; an **IFEval 270/271 development/test split**; **112 SciBench worked examples**; and **15 SciCode validation chains**. MedXpertQA uses an external **1,273-item MedQA split plus five MedXpertQA development items** [H2 Table 4]. These are available pools, not audited unique labels consumed by every trajectory. Fifty requests can contain many prompts and samples.

#### Exact gains and the crucial starred-row caveat

The retained 0.8B math example improves **8.35% to 37.80%**, or **+29.45 percentage points**, on MATH-500 [H2 Table 2]. The primary edit changes **1,023 BF16 values** in one output column; **1,024** were changed in float32 [H2 Table 7]. Two other math trajectories gain **+5.00** and **+27.30** points [H2 §3.4, Figure 4]. The small-footprint headline is not a reproducible universal recipe.

| Model / task | Held-out base % | Held-out candidate % | Difference, pp | Final status |
|---|---:|---:|---:|---|
| 0.8B Math | 8.35 | 37.80 | +29.45 | Retained |
| 0.8B GPQA Diamond | 25.25 | 29.67 | +4.42 | Retained |
| 0.8B IFEval | 21.40 | 58.12 | +36.72 | Retained |
| 0.8B SciBench | 1.38 | 18.49 | +17.11 | Retained |
| 0.8B SciCode | 0.00 | 0.00 | 0.00 | No predictive gain |
| 9B Math | 97.70 | 97.35 | -0.35 | Candidate discarded; original retained |
| 9B IFEval | 89.30 | 91.14 | +1.85 | Retained |
| 9B SciBench | 72.46 | 75.49 | +3.03 | Retained |

Source: H2 Table 2. Scores and differences are copied as reported; rounded columns may not subtract exactly to the reported difference. **Six of 16 trajectories retain the original weights.** Starred Table 2 rows show evaluated but discarded candidates. Their edited scores must not be counted as gains of the final submitted model. This also creates a reporting nuance: the text says tests evaluate retained checkpoints, while the table includes discarded candidates. The precise timing and purpose of all candidate test evaluations deserve a chronology audit; the table alone is not proof that test results controlled selection.

#### How it gets the gain

The detailed math trajectory uses **32 generation requests and 18 teacher-forced analyses** [H2 §3.3]. It diagnoses failure, tests candidates and strengths, runs ablation/reversed-direction/equal-norm controls, and confirms the chosen candidate on fresh development questions. The appendix reports six disjoint development sets totaling **1,152 questions**, with correct answers **126 to 484** [H2 §9]. This is substantial adaptive empirical work, not a single intuition about raw weights.

Its strongest gains again occur in a weak 0.8B baseline. The strong 9B math baseline is already **97.70%** and its tested candidate does not improve it. Cross-task transfer exists but is uneven, with adverse effects as well as gains [H2 §3.4].

#### Validity and release limits

The paper defines question-clustered paired standard errors and **95% normal intervals** in supplementary §6. It explicitly acknowledges that adaptive development scores are uncorrected for multiple comparisons. Do not describe this paper as having no uncertainty methodology. Conversely, the headline Table 2 does not display intervals, and one trajectory per most model–task pairs cannot characterize editor-run variance.

The two math reruns differ in prompt history, and some objectives were broadened during searches [H2 §5]. They are not interchangeable, identically specified seeds. The baselines do not establish superiority over equal-budget fine-tuning or broad automated model search. Request counts are not a complete compute bill; total GPU hours and monetary cost remain unverified here.

At the opened H3 repository snapshot, the visible root contains a PDF, not a runnable release. The paper’s repository link therefore does not establish public code/log/checkpoint availability. This is materially less reproducible from the inspected release than the Sparks logs.

### 5.2 Ahmed: an audit of weight-reading claims, not a disproof of all editing

Ahmed’s **5 November 2026 preprint**, arXiv:2611.08070v1 [A1/A2], tests a different LLM on small image CNNs, not WeightLoop’s biological adaptation procedure. It supplies weights as text, with no tools or forward passes and no dataset/class labels. The study uses five image datasets and tests shuffled weights, label permutation, architecture changes and dataset familiarity.

A revealing example is a **99.57%-accurate SAT-6 classifier** that the interpreter describes as CIFAR-10 animals [A2 Table 9]. Under label permutation, some numerical grouping survives while class-name assignments fail. The point is not that all numerical weight analysis is fictitious: local calculations can be correct while semantic interpretation relies on familiar dataset priors.

This is itself exploratory: mostly single runs, one interpreter model, no confidence intervals, prompt confounds and no direct forward-flow test. It does not test weight editing and explicitly says it does not refute the original authors’ demonstrations. Artifacts are **available from the author on request**, not established as a public downloadable release [A2 “Data and Code Availability”]. No contact was made.

**Transferable lesson:** an articulate biological story is not evidence that an editor understood a predictor’s internals. Test numerical consequences, use appropriate controls, and keep predictive association separate from causation.

## 6. Why the papers’ gains and LineageGuard’s results differ

### 6.1 Internal evidence being compared

The following are **supplied project facts [I1]**, not newly computed or independently verified in this review.

- Study A freezes an LLM editor that attenuates penalized-logistic-regression coefficients. WHO Group 1/2 and the ahpC rule are protected. Identity and deterministic editors E1–E5 are comparators.
- Primary endpoint is macro-Brier. CRyPTIC evaluation uses leave-one-lineage-out folds. Study A supplies **zero target labels** to the editor.
- The empirical target-trained ceiling gain is **0.00068 median for RIF** and **0.0036 for INH**, below the **0.005** floor. Their headroom gate fails.
- Ethambutol’s empirical ceiling gain is **0.0085**. The Grok editor has median gain **-0.0026**, while E5 reaches **+0.0205** on some lineages but has median gain **+0.0021**.
- Study B, the few-label setting, was vetoed by **AP-11**. The held-out custodian run remains subject to the project’s freeze and sign-off requirements.

Here “gain” follows the supplied project convention: positive means a reduction in prediction error. The empirical ceiling is a tested comparator, not a mathematical proof that no conceivable method can improve. It is nevertheless the registered feasibility gate and cannot be ignored after seeing an attractive external paper.

### 6.2 Ingredient-by-ingredient comparison

| Ingredient | November evidence | LineageGuard implication |
|---|---|---|
| Target outcomes available for editing | WeightLoop uses 75 extra outcomes or sequential acquisitions; Wu P2 uses 3,584 reported sequences; math studies use graded practice pools | Study A intentionally withholds this signal. Its null does not contradict supervised adaptation results. Giving it labels now would change the research question. |
| Improvement headroom | Weak 25-label predictors, loop-prone language models and random task heads leave room | RIF/INH have no qualifying empirical headroom. A better editor cannot be promised a gain the tested design does not offer. |
| Representation | WeightLoop reweights nonlinear pretrained features; Wu selects latent activations | A penalized LR over the project’s fixed features is not the same representation. An attenuation edit cannot introduce missing features or nonlinear interactions. This does not justify changing architecture after test inspection. |
| Selection and feedback | Cross-validation, strength sweeps, adaptive diagnostics and fresh development confirmation | Study A cannot select by target-label performance. Development-only selection is legitimate, but it answers a different information-budget question if target support is added. |
| Edit freedom | WeightLoop neural edits are themselves attenuation-only; other studies allow richer edits/new readouts | Lack of amplification is not a sufficient explanation. The decisive contrast is informed selection plus headroom, not merely larger multipliers. |
| Metric | Ranking utility, discovery value, MSE, MCC or completion accuracy | None translates numerically to macro-Brier. Better ranking can coexist with worse calibration and worse Brier score. |
| Baseline strength | Many headline gains are versus unchanged low-label models, loop-prone models or a random head | Identity, E1–E5 and properly matched supervised adaptations remain essential. E5 beating the LLM is a result, not a nuisance to hide. |
| Generalization unit | Gene partitions, familiar benchmark questions or selected GUE tasks | LOLO evaluates a different biological population shift. Within-study partitions are not a substitute for across-lineage evidence. |
| Failure reporting | No-ops, failed Gemma improvement, discarded candidates and damaged host behavior are disclosed | A valid LineageGuard paper can report gates and nulls honestly. A forced positive result would be less credible, not more publishable. |

These contrasts explain plausible sources of the gap. They do **not** identify a proven causal explanation for LineageGuard’s nulls, because no controlled cross-project ablation has been run.

### 6.3 What the present evidence does and does not permit us to say

**Permitted:** the November work demonstrates selected gradient-free adaptations and targeted repairs under particular information and model constraints. It supports investigating whether a carefully validated editor is useful when the task has measurable headroom.

**Not permitted:** “The papers got large gains, so our TB model will too”; “Grok is the reason for the null”; “the model discovered causal resistance biology”; “E5’s best lineage proves a general ethambutol improvement”; or “the system is clinically validated.”

The ethambutol E5 median **+0.0021** remains below the supplied **0.005** floor. The isolated **+0.0205** result cannot replace the registered aggregate. The LLM’s **-0.0026** median is worse than identity, not a weak positive finding.

## 7. What can be adopted legitimately in a new pre-registered study

This section proposes **evaluation design only**. It does not authorize implementation, reopen AP-11, alter protected biological rules, access labels, or schedule an experiment.

### 7.1 Preserve the existing claims and gates

1. Close the current study according to its frozen rules. Keep failed gates and nulls in the report. Do not retroactively make Study A a few-label study.
2. Do not reopen Study B simply because WeightLoop used labels. First document why AP-11 failed and require an explicitly approved new protocol with a scientifically justified feasibility gate.
3. Treat every previously inspected label as development evidence. Re-encryption or re-sealing does not make already seen outcomes untouched again.
4. A new confirmatory analysis needs genuinely uninspected labels under an appropriate data-use authorization or an independent, appropriately sourced cohort. Changing the drug, endpoint or lineage after exploratory inspection makes that choice exploratory until separately confirmed.

### 7.2 Separate editor construction, adaptation and confirmation

Use three conceptual levels with provenance:

- **Development:** design the editor, choose candidates and budgets, and compare mechanisms using only permitted development data.
- **Support adaptation:** if and only if separately authorized, give every adapting arm the same fixed label budget from the target population, disjoint from final evaluation. Pre-register whether an editor uses only support summaries or raw records.
- **Final confirmation:** freeze editor code, model version, masks/protections, random seeds, candidate-selection rules, support-selection procedure, metrics and stopping rules before opening final labels. Run the final assessment once.

Within support, any candidate tuning belongs inside a declared inner-validation procedure. Inner-validation improvement is not a final result. If the sample is too small to support reliable selection, the registered outcome may correctly be no edit.

### 7.3 Useful lessons to borrow

- **Small, explicit candidate families and a no-op option.** This makes the selection opportunity auditable and limits search flexibility. It does not guarantee improvement.
- **Development-only mechanism checks.** Compare intended numerical effects with actual predictions. Use appropriate negative controls to distinguish targeted selection from generic perturbation. Do not infer a biological mechanism from prose alone.
- **A strong equal-information comparator set.** Preserve identity and E1–E5. In an authorized few-label design, include ordinary same-label calibration/refitting or regularized adaptation appropriate to the fixed predictor. Match feature access and selection budgets, not only sample counts. Report training/adaptation costs separately.
- **Native-model persistence and provenance.** Verify that a saved and reloaded model produces the same predictions; retain the original model and a reversible edit manifest. This is an engineering claim, separate from a performance claim.
- **All-run reporting.** Predefine the number of editor runs/seeds and report failures, no-ops and every registered endpoint. Never report only the best editor seed.
- **Uncertainty at the correct unit.** Pre-register paired, cluster-aware uncertainty and safety/equivalence analyses suitable for the sampling design. A large isolate count does not create many independent lineages. With few outer lineages, be explicit about limited inference.
- **Headroom before expensive editing.** Use development-only empirical feasibility checks. Do not intentionally degrade the baseline to manufacture headroom.
- **Metrics that match the question.** Keep macro-Brier and registered safety checks if the claim is calibrated resistance prediction. Ranking/MCC may be clearly labeled secondary endpoints, not replacements chosen after results are known.

Preserve WHO Group 1/2 and ahpC protections unless a separately justified, approved protocol changes them. Do not suppress all lineage-associated features; association with lineage alone does not make a feature invalid. Do not treat unlisted variants as neutral. No variant-level biological engineering or pathogen-modification recommendations are supplied here.

### 7.4 Invalid shortcuts

| Shortcut | Why invalid |
|---|---|
| Feed sealed test labels or test-derived error summaries into the editor, then score the same test | The test has become training/selection data. Aggregated errors can also leak evaluation information. |
| Choose the drug, lineage subset, editor seed, threshold or weight bounds by the highest test gain | Post-selection invalidates the original confirmatory interpretation. |
| Tune repeatedly until a final result clears 0.005 | Optional stopping and test reuse; the registered gate is not a target to optimize against. |
| Lower the primary margin or replace Brier with MCC after seeing a null | Outcome/margin switching. A new rationale belongs in a new prospective protocol. |
| Compare a label-informed editor only with a zero-label identity model and call the difference an LLM advantage | Confounds additional information with the editor’s contribution. |
| Add a random head or weaken training to produce a dramatic baseline jump | Demonstrates repair of an artificial deficit, not improvement of the competent original comparator. |
| Rebrand previously seen labels as new because the files were re-sealed | Cryptographic custody cannot erase researcher knowledge. |
| Claim safety because coefficients are bounded, or preservation because a single check passed | Bounds and one check do not establish full predictive safety or clinical validity. |
| Exclude deterministic E5 because it outperforms the LLM | Selective comparator reporting. |

## 8. Novelty and publication: the truthful position after this review

The broad idea **“an LLM writes a frozen program that makes bounded parameter edits to a biological predictor” already has direct November prior art in WeightLoop**. The broader raw-weight programming idea is explicitly articulated in Sparks, and Wu applies it to a genomic model. A LineageGuard paper must cite these and cannot claim that broad concept as its own first invention.

Potentially distinguishable contributions include lineage-aware evaluation, protected-evidence constraints, strict calibration/safety endpoints, explicit feasibility vetoes and an honest comparison against deterministic editors. These are **candidate contribution statements**, not verified novelty. A dedicated TB/AMR and domain-generalization literature review is still needed. This review alone does not establish priority or publication acceptance.

A truthful current positioning would be:

> We evaluate whether constrained LLM-authored coefficient edits improve cross-lineage predictive calibration under a zero-target-label protocol, using deterministic comparators and pre-specified headroom and safety gates. The current development evidence does not establish an LLM advantage; the gates restrict confirmatory claims where empirical headroom is insufficient.

A positive paper needs a valid, prospectively specified positive result, not an attractive analogy to another paper. A methods or negative-results paper can be scientifically useful without that positive claim. Neither publication value nor novelty excuses leakage, selective reporting or clinical overstatement.

## 9. Bottom line

**WeightLoop’s main lesson is not “let the LLM change more weights.” It is “use measured feedback, a suitable representation, modest auditable search, validation and an honest no-op.”** Sparks adds a different lesson: a small, demonstrable bottleneck can hide existing capability. Wu shows supervised pretrained-feature reuse and explicit computational installation, but not superiority over full training.

Those ingredients explain why the November results do not contradict LineageGuard’s zero-target-label nulls. They justify a carefully gated new research question, not a promise of positive TB results and not reuse of the existing test set.

### Completion and reproducibility note

This review opened the primary documents and listed repository pages; it did not reproduce their experiments or independently validate their raw data. Targeted searches that failed to locate an artifact are not evidence the artifact does not exist. All external reported numbers above have source locations. Calculated differences are identified as such. LineageGuard numbers retain their supplied/internal status.

No messages were sent, no author was contacted, no project code or datasets were changed, and no private key or held-out label file was opened. The deliverables are local literature-review documents, not a new experiment or an authorization to run one.

**Document export:** Pandoc was not available on PATH. The companion DOCX was generated from this Markdown with python-docx; all tables and external hyperlinks were retained.
