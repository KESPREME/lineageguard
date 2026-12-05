# COMPUTE_PLATFORMS

Date of this check: 21 November 2026, Asia/Kolkata (IST). Comparison of this box with Google Colab and Kaggle free-tier notebooks for the PLAN_v3 grid, including a T4 when one is actually assigned. Official limits are quoted from fetched vendor pages. Anything not on those pages is marked unverified. GPU speedups were **not** measured: this box has no GPU (`nvidia-smi` is absent; `/proc/cpuinfo` shows a KVM virtual CPU).

## 1. This box (measured)

From `lscpu`, `/proc/cpuinfo`, and `/proc/meminfo`:

- CPU: `Intel(R) Xeon(R) Processor` (the SKU string is not further identified). Family 6, model 207, stepping 2, KVM guest.
- 8 cores online, 1 thread per core, 1 socket.
- Memory: MemTotal 16,386,416 kB (15.6 GiB). SwapTotal 0.
- GPU: none detected.
- No session time cap was observed in vendor documentation for this machine; the project has previously noted that an idle pod may pause. A long job must keep a process running.

## 2. Official Colab free-tier limits

Source: official FAQ, `https://research.google.com/colaboratory/faq.html`, fetched 21 November 2026.

Verified on that page:

- Colab is free of charge and may include GPUs and TPUs, but “resources are not guaranteed and not unlimited, and usage limits sometimes fluctuate.”
- “Colab does not publish these limits, in part because they can vary over time.” The unpublished items include overall usage limits, idle timeout periods, maximum VM lifetime, and GPU types available.
- Free-tier access to GPUs is “heavily restricted.”
- “In the version of Colab that is free of charge notebooks can run for at most 12 hours, depending on availability and your usage patterns.”
- “Virtual machines are deleted when idle for a while, and have a maximum lifetime enforced by the Colab service.” The idle duration is not given as a number.
- “The types of GPUs and TPUs that are available in Colab vary over time.”

**Not official, therefore unverified:** a guaranteed free-tier T4, a published CPU-core count, and a published RAM size. Third-party pages that quote those figures were not used as evidence.

## 3. Official Kaggle free-tier limits

Sources, fetched 21 November 2026:

- `https://www.kaggle.com/docs/notebooks` (Technical Specifications).
- `https://www.kaggle.com/docs/efficient-gpu-usage`.

From the notebooks page, “at time of writing”:

- Session length: 12 hours for CPU and GPU notebooks; 9 hours for TPU notebooks. A “Save & Run All” job must also finish within those limits.
- Saved disk: 20 GB under `/kaggle/working`.
- CPU notebook: 4 CPU cores, 30 GB RAM.
- P100 GPU notebook: 1× NVIDIA Tesla P100, 4 CPU cores, 29 GB RAM. (Still listed on this official page on the fetch date.)
- T4 x2 GPU notebook: **2×** NVIDIA Tesla T4, 4 CPU cores, 29 GB RAM. This is not a single-T4 machine. Wall-clock comparisons that assume “one T4” should say so.
- Interactive editing idle time: **20 minutes** on this page.

From the efficient-GPU-usage page:

- “You can use up to a quota limit per week of GPU. The quota resets weekly and is 30 hours or sometimes higher depending on demand and resources.”
- “Interactive sessions remain active until they reach the **60 minute** idle timeout limit.” This disagrees with the 20-minute figure on the notebooks page. Both are official pages; the conflict is unresolved here.
- “Free GPU availability is limited: in busy times, you might be placed in a queue.”
- The same GPU-tips page still opens with “NVIDIA TESLA P100 GPUs.”

CPU-platform SKUs “may be variable.” No weekly cap on CPU-only notebooks is stated on those two pages.

## 4. Which pipeline pieces can use a GPU?

| Component | GPU? | Evidence | Measured here? |
|---|---|---|---|
| AMRFinderPlus | No documented GPU mode | Official “Running AMRFinderPlus” wiki: BLAST/HMMER and `--threads`; no GPU option | CPU only, §5 |
| LightGBM | Optional OpenCL GPU (`device=gpu`) | Official LightGBM GPU Tutorial (`https://lightgbm.readthedocs.io/en/latest/GPU-Tutorial.html`) | No (no GPU) |
| XGBoost | Yes, current API is `tree_method="hist"` and `device="cuda"` | Official “XGBoost GPU Support,” `https://xgboost.readthedocs.io/en/latest/gpu/index.html`. The same page states **CUDA ≥ 12.9** is required. The older `tree_method="gpu_hist"` name should not be used against current docs without checking the installed XGBoost version. Whether Colab or Kaggle images meet CUDA 12.9 is **unverified**. | No |
| Distance / kNN | Yes, in principle | PyTorch `torch.cdist` (GPU when CUDA is present). Official RAPIDS cuML API lists GPU `NearestNeighbors` and distance metrics (`https://docs.rapids.ai/api/cuml/stable/api/`). | CPU numpy vs CPU torch only |
| PLAN_v3 committee as written (5× LightGBM + 1 L2-logit) | CPU path is the default | LightGBM Python package on CPU | Yes, §5 |

On this box, CPU torch was not uniformly faster than NumPy for pairwise distances (see §5). A T4 might still help XGBoost or `torch.cdist` on GPU; that is unverified.

## 5. Measured per-round and distance times on the box

Script: `/workspace/lineageguard/al_redesign/pilot/al_round_bench.py`. Packages: LightGBM 4.7.0, scikit-learn 1.9.1, PyTorch 2.7.1+cpu. **Synthetic** Bernoulli features and labels only (n_source=2,000, n_target_labeled=50, n_pool=800, p=5,000, target weight W=5, batch b=10, 200 LightGBM trees). No real AST labels.

| Step | Wall |
|---|---:|
| 5× LightGBM (n_jobs=1) train+predict | 9.178 s |
| L2 logistic (liblinear) | 0.113 s |
| Jaccard matrix 800×5,000 (NumPy) | 0.015 s |
| Greedy facility location, b=10 | 0.021 s |
| Greedy D-optimal, b=10, p=200 | 0.016 s |
| **Serial mid-size round (sum)** | **9.34 s** |
| 5× LightGBM (n_jobs=8) | 4.632 s |

A mid-size round is therefore about **9.3 s** if each tree model uses one core, or about **5 s** wall if LightGBM may use all 8 cores (other steps stay under 0.2 s). PLAN_v3’s optimistic 12 s/round is slightly conservative relative to this synthetic mid-size case. Real feature sparsity, larger pools, and EPIG/CDmean were not timed; the PLAN risk figure of 45 s/round remains an unmeasured upper planning value, not a measurement.

Distance microbenchmark, CPU only:

| Task | NumPy | torch CPU |
|---|---:|---:|
| Squared Euclidean 1,000×5,000 | 0.016 s | 0.113 s (`cdist`) |
| Squared Euclidean 3,000×5,000 | 0.118 s | 0.263 s |
| Squared Euclidean 3,000×2,000 | 0.170 s | 0.061 s |
| Binary matmul 3,000×5,000 | 0.052 s | 0.164 s |

NumPy’s GEMM trick beat `torch.cdist` on two of three Euclidean shapes; torch won on 3,000×2,000. These are not GPU numbers.

AMRFinderPlus: mean 22.43 s/genome at 1 thread and 7.28 s/genome at 8 threads on three ~5.4 Mb *E. coli* assemblies (§1 of the addendum). Four-thread times (Kaggle’s core count; AMRFinderPlus default) were **not** measured.

## 6. Estimated wall-clock for the PLAN_v3 grid

Planning basis, taken from PLAN_v3: 6 pairs, 24 clade-units, 9 arms, 10 seeds, 10 rounds, plus 3 ablations, plus development / pseudo-target work. Confirmatory rounds: 24 × 9 × 10 × 10 = 21,600. Ablations: 24 × 3 × 10 × 10 = 7,200. Development and pseudo-target effort is held at PLAN_v3’s 40 core-h @ 12 s/round (~12,000 round-equivalents) because that block was not re-timed.

Two AL rates: **measured mid-size 9.34 s/round** on 1 core, and PLAN’s **unmeasured risk 45 s/round**. Core-hours below count 1-core serial rounds. Wall-clock then depends on how many such rounds run at once.

Annotation is a one-off, not in the original 140/400 core-h table: 14,508 unique assemblies for the six-pair union that includes *S. pneumoniae*–erythromycin.

| Block | Box, 8× 1-core jobs in parallel | Kaggle CPU or T4 x2 notebook (4 cores), CPU AL | Colab free (CPU/RAM unpublished) |
|---|---|---|---|
| Assumptions | Persistent; 8-way 1-core AL; AMRFinderPlus as 8 parallel 1-thread jobs using the measured 22.43 s/genome. 8-thread one-at-a-time AMRFinderPlus would be slower (~29 h) and is not used in this row. | Official 4 cores, 12 h session cap, 30 GB / 29 GB RAM. AMRFinderPlus 1-thread time used (4-thread time unmeasured), 4-way parallel. T4 assumed **unused** for the as-written LightGBM CPU committee and for AMRFinderPlus. | Official: ≤12 h/session, unpublished cores/RAM, GPU heavily restricted. **Cannot be estimated from official numbers.** Figures in this column are not provided as a prediction. |
| Annotation, 14,508 genomes | 14,508 × 22.43 s / 8 ≈ **11.3 h** wall, one session | 14,508 × 22.43 s / 4 ≈ 22.6 h wall, **at least two 12 h sessions**, plus queue and data staging (20 GB `/kaggle/working` may not hold every FASTA+output at once; that staging cost is unverified) | Unestimated (cores unknown; 12 h sessions) |
| AL confirmatory @ 9.34 s | 21,600 × 9.34 s / 8 ≈ **7.0 h** | 21,600 × 9.34 s / 4 ≈ 14.0 h, **two sessions** | Unestimated |
| AL ablations @ 9.34 s | 7,200 × 9.34 s / 8 ≈ **2.3 h** | ≈ 4.7 h, one session if it stays up | Unestimated |
| Dev / pseudo-target, 40 core-h @ 12 s (PLAN, not re-timed) | 40 h / 8 ≈ **5.0 h** | 40 h / 4 ≈ 10 h, may need a second session | Unestimated |
| **AL total @ 9.34 s + planned dev** | **≈ 14 h** wall | **≈ 29 h** wall, several 12 h sessions | Unestimated |
| **AL + annotation @ 9.34 s** | **≈ 25 h** wall | **≈ 51 h** wall, several sessions | Unestimated |
| Same AL at unmeasured 45 s/round (PLAN risk) | Confirmatory 33.8 h + ablations 11.3 h + dev 5 h ≈ **50 h**, plus 11.3 h annotation ≈ **61 h** | About 2× those AL walls (4 vs 8 cores), plus 22.6 h annotation, many sessions | Unestimated |

If instead each LightGBM committee uses all cores on the machine (`n_jobs` equal to the core count), the box mid-size committee was 4.63 s rather than 9.18 s, but utilisation is worse than 8 independent 1-core jobs (9.18/4.63 ≈ 2×, not 8×). Prefer 8 parallel 1-core jobs on the box, and 4 on Kaggle.

These estimates omit download time, failed reruns, EPIG/CDmean extra cost, and queueing. They assume the synthetic mid-size round represents confirmatory units; larger pools would be slower.

## 7. Verdict

For the **as-written PLAN_v3 pipeline** (CPU LightGBM committee, CPU distances, CPU AMRFinderPlus), **this box is expected to be faster and more predictable than a free Colab or Kaggle T4 notebook**. Reasons that rest on measured or official facts:

1. The box has 8 CPU cores; official Kaggle CPU and T4 x2 notebooks have 4. The AL and AMRFinderPlus work is CPU-bound as written.
2. Kaggle and Colab officially cap a session at 12 hours. The annotation pass alone is already ~23 h on 4 cores at the measured 1-thread rate, so it does not fit in one Kaggle session. The box can finish that pass in about 11 h at 8-way 1-thread parallelism.
3. AMRFinderPlus has no documented GPU mode, so a T4 does not shorten annotation.
4. Free Colab GPU access is officially “heavily restricted,” and Colab does not publish core counts, RAM, or a guaranteed T4. A Colab wall-clock cannot be honestly predicted from official documentation.
5. Kaggle’s weekly GPU quota (30 hours, sometimes higher) only matters if the code actually uses the GPU. The as-written committee would not.

A rewrite that trains XGBoost with `device="cuda"` (and a CUDA version that meets the current XGBoost requirement of CUDA ≥ 12.9, which is unverified on these platforms) might use a T4 for the committee. That speedup was not measured. Even then, annotation remains CPU-only, and 12-hour sessions plus Kaggle’s 4 CPU cores still trail this box for the end-to-end job.

**Do not treat a free T4 notebook as the faster default for PLAN_v3.**

Raw measurements: `/workspace/lineageguard/al_redesign/logs/al_round_bench.json`, `/workspace/lineageguard/al_redesign/logs/amrfinder_timing/summary.json`.
