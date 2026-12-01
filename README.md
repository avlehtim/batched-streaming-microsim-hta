# Memory-Efficient Health Economic Microsimulation in R and C++

Companion code, verified benchmark datasets, Online Supplementary Material, and figure-reproduction scripts for:

> **Memory-Efficient Health Economic Microsimulation in R and C++: Time-Stepped Vectorization, Batched Data Streaming, and Online Monte Carlo Precision Control**  
> Aku-Ville Lehtimäki ([ORCID: 0000-0003-0995-3935](https://orcid.org/0000-0003-0995-3935)), Janne Martikainen ([ORCID: 0000-0003-0855-3921](https://orcid.org/0000-0003-0855-3921))  
> School of Pharmacy, Faculty of Health Sciences, University of Eastern Finland, Kuopio, Finland

This repository serves as the memory-scalability companion to Lehtimäki & Martikainen (*PharmacoEconomics* 2026;44(4):379–387; `doi:10.1007/s40273-025-01526-8`). It implements and benchmarks five R and C++/Rcpp microsimulation architectures on a 360-month (30-year) history- and time-dependent Sick-Sicker model incorporating baseline heterogeneity, log-normal frailty, distributional cost-effectiveness analysis (DCEA) socioeconomic quintiles, age-dependent competing mortality, continuous `S1` sojourn duration effects, prior relapse history counters, and paired Common Random Numbers (CRN).

---

## Key Methodological Contributions

1. **Time-Stepped Vectorization Delivers the Primary RAM Drop (`R_vec_time_step`):** Overwriting length-`n_i` state vectors per cycle eliminates the time-horizon `n_t` dimension (`O(n_i · n_t) → O(n_i)`), cutting 16-worker parallel PSA concurrent Tree Proportional Set Size (Tree PSS) from `26,237.9 MiB` (`25.62 GiB`) in `R_vec_full` to `1,876.9 MiB` (`1.83 GiB`; `14.0×` reduction).
2. **Batched Data Streaming Bounds Memory in `n_i` & Cuts R GC Overhead (`R_stream_batched` / `Rcpp_stream`):** Partitioning cohorts into batches of size `B` with **Chan–Welford** online sufficient statistics and aggregated `(n_t + 1) × S` Markov traces holds incremental memory flat across all cohort sizes up to `n_i = 1,000,000` (`ΔPSS = 79.1 MiB` in R, `2.69 MiB` in C++ above interpreter baselines). Tuning `B ∈ [5,000, 25,000]` cuts native R runtime by **23.7%** (`9.90 s` vs. `12.97 s` unbatched at `n_i = 100,000`) via an ≈75% drop in R garbage-collection time (`6.96 s → 1.77 s`, where batch-loop overhead absorbs ~2.1 s).
3. **Compiled C++ Streaming Maximizes Speed & Shared Fork Pages (`Rcpp_stream`):** Across 16 forked PSA workers (`n_i = 100,000`, `n_t = 360`), `Rcpp_stream` completes 16 draws in **`2.09 s`** (vs. `4.78 s` for `Rcpp_full`, `25.72 s` for `R_stream_batched`, and `34.08 s` for `R_vec_full`) at **`149.8 MiB`** concurrent Tree PSS (`207×` less RAM than `Rcpp_full`'s `31,033.7 MiB` [`30.31 GiB`]).
4. **Online Chan–Welford MCSE Control & Two-Stage Stein Sampling:** Under compute constraints that push cohorts down to `n_i = 100–250`, first-order Monte Carlo variance inflates `$50,000/QALY` EVPI by **+44.11%** and **+16.46%**. On EVPI accuracy per second in this model, well-chosen fixed cohorts (`Fixed_10000`–`Fixed_50000`; `Fixed_50000` at `51.14 s`, `+0.01%` deviation) dominated all adaptive rules. Rather than beating fixed `n_i` on EVPI speed, two-stage **Stein** sampling (`Stein_Tol450`: `54.17 s`, `+0.18%` deviation, `mean MCSE = $450.78`, `max MCSE = $529` due to pilot variance underestimation) and fixed-tolerance stopping (`Adapt_Tol450`: `58.88 s`, `+0.03%` deviation, `max MCSE = $450`) replace upfront `n_i` guesswork with an interpretable monetary precision target `τ` independent of model variance.

---

## Repository Structure

```text
.
├── code/
│   ├── model_params.R              # Base-case parameters, PSA distributions, & 3-round hashed 31-bit LCG RNG
│   ├── microsim_r_architectures.R  # Native R implementations: R_vec_full, R_vec_time_step, R_stream_batched
│   ├── microsim_rcpp.cpp           # C++/Rcpp implementations: Rcpp_full, Rcpp_stream, run_rcpp_stein, CRN SplitMix64
│   ├── worker_exp1.R               # Experiment 1: Numerical equivalence across point estimates, traces, DCEA, & RNG audit
│   ├── worker_single.R             # Isolated single-process runner used by Experiment 2 & 3 (with gc.time() metrics)
│   ├── worker_parallel_psa.R       # Multi-worker parallel PSA runner used by Experiment 4 (Tree PSS & VmHWM)
│   ├── run_benchmarks.py           # Zero-dependency Linux /proc smaps_rollup (PSS) & status (VmHWM) harness (Exp 0–5)
│   ├── run_exp5_evpi.R             # Experiment 5: 1,000-draw PSA Pareto frontier (Fixed, Boundary, Adapt_Tol, Stein_Tol)
│   └── make_figures.py             # Generates Figures 1–4 (300 DPI PNG) strictly from results/*.csv
├── results/
│   ├── hardware_info.txt           # Server OS, CPU cache hierarchy, RAM, R, GCC, & Python versions
│   ├── exp0_baseline_ram.csv       # Empty Rscript and R+Rcpp interpreter PSS & RSS baselines
│   ├── exp1_verification.csv       # Point estimates, MCSEs, & max discrepancies across all 5 architectures
│   ├── exp1_dcea_subgroups_R.csv   # Equity quintile (Q1–Q5) equivalence across R architectures
│   ├── exp1_dcea_subgroups_Rcpp.csv# Equity quintile (Q1–Q5) equivalence across C++ architectures
│   ├── exp1_rng_audit.csv          # Lag-1 autocorrelation & Kolmogorov–Smirnov uniformity audit of hashed LCG
│   ├── exp2_scaling_ni.csv         # Kernel Tree PSS, ΔPSS, & runtime across n_i = 1,000 to 1,000,000
│   ├── exp2_scaling_nt.csv         # Kernel Tree PSS, ΔPSS, & runtime across n_t = 30 to 600 months
│   ├── exp3_batch_tuning.csv       # Native R batch-size sweep B = 250 to 100,000 with gc.time() decomposition
│   ├── exp3_perf_cache.csv         # Optional Linux perf stat availability record
│   ├── exp4_parallel_psa.csv       # 16-draw parallel PSA Tree PSS, VmHWM, & runtime across all 5 architectures (P = 1–16)
│   ├── exp5_evpi_bias.csv          # 1,000-PSA summary metrics across 15 Fixed, Boundary, Adapt_Tol, & Stein settings
│   ├── exp5_evpi_curve.csv         # EVPI & P(CE) across WTP thresholds ($20,000–$80,000/QALY)
│   ├── exp5_anova_decomposition.csv# O'Hagan et al. (2007) ANOVA variance decomposition
│   └── exp5_all_draws.csv          # Draw-level outputs across all 1,000 PSA iterations & 15 settings
├── figures/
│   ├── fig1_architecture.png
│   ├── fig2_memory_runtime_scaling.png
│   ├── fig3_batch_and_parallel_psa.png
│   └── fig4_evpi_bias_and_adaptive.png
├── supplement/
│   └── Online_Supplementary_Material.md  # Complete code listings (Tables S1–S2), equations, & Tables S3–S8
├── LICENSE
└── README.md
```

---

## Prerequisites

- **R** (tested on R `4.5.1`; `>= 4.2` recommended) with packages:
  - `Rcpp` (`install.packages("Rcpp")`)
  - Base `parallel` package (included with R)
- **C++11 toolchain** (tested on GCC `11.5.0`; Rtools on Windows or Xcode CLI tools on macOS)
- **Python** (tested on `3.9.25` and `3.12`) for figure generation (`make_figures.py`):
  - `numpy`, `pandas`, `matplotlib` (`pip install numpy pandas matplotlib`)
  - *Note:* `code/run_benchmarks.py` uses Python's standard library only and polls Linux `/proc/<pid>/smaps_rollup` (`Pss`) and `/proc/<pid>/status` (`VmHWM`); individual R scripts (`worker_exp1.R`, `worker_single.R`, `worker_parallel_psa.R`, `run_exp5_evpi.R`) also run directly on Windows, macOS, and Linux.

---

## Quick Start (R and Rcpp/C++)

```r
source("code/model_params.R")
source("code/microsim_r_architectures.R")
Rcpp::sourceCpp("code/microsim_rcpp.cpp")

p <- get_base_params()

# 1. Constant-memory batched streaming in pure R (plateau optimal B = 25,000)
res_r <- run_R_stream_batched(n.i = 100000L, batch_size = 25000L, p = p, seed = 42L)
print(c(INMB = res_r$inmb, MCSE = res_r$mcse_inmb, ICER = res_r$icer))
print(res_r$subgroups)

# 2. Constant-memory C++ streaming with deterministic two-stage Stein precision control
res_stein <- run_rcpp_stein(
  n_pilot = 2500L, n_max = 100000L, params = p, seed = 42L,
  mcse_tol = 450.0
)
print(c(n_sim = res_stein$n_sim, INMB = res_stein$inmb, MCSE = res_stein$mcse_inmb))
```

---

## Reproducing Experiments and Figures

Run commands from the repository root:

1. **Experiment 1 (Numerical Equivalence & Hashed RNG Audit):**
   ```bash
   Rscript code/worker_exp1.R
   ```
2. **Full Benchmark Suite (Experiments 0–5 with Linux `/proc` Tree PSS & GC profiling):**
   ```bash
   python3 code/run_benchmarks.py
   ```
3. **Experiment 5 Standalone (1,000-PSA EVPI Pareto Frontier & Two-Stage Stein):**
   ```bash
   Rscript code/run_exp5_evpi.R
   ```
4. **Regenerate Publication Figures 1–4 (`figures/*.png` at 300 DPI):**
   ```bash
   python3 code/make_figures.py
   ```

---

## Summary of Benchmark Findings (`results/`)

Reference hardware (see `results/hardware_info.txt`): Dual Intel Xeon Gold 5416S (32 physical cores / 64 logical CPUs, 64 MiB L2, 60 MiB L3 [30 MiB per socket], 502.94 GiB RAM), RHEL 9 (Linux 5.14), R 4.5.1, GCC 11.5.0. Interpreter baselines (`Exp 0`): `47.32 MiB` PSS (`Rscript`), `67.79 MiB` PSS (`Rscript + Rcpp`).

| Benchmark Comparison | Full-History Baseline | Time-Stepped R (`R_vec_time_step`) | Batched R Streaming (`R_stream_batched`) | C++ Streaming (`Rcpp_stream` / `Stein`) |
| :--- | :--- | :--- | :--- | :--- |
| **Max difference vs. full-history** (`n_i = 20,000`) | Reference | `3.89 × 10^-11` INMB (`0.0` trace) | `3.87 × 10^-11` INMB (`0.0` trace) | `0.0` exact vs. `Rcpp_full` |
| **Scaling at `n_i = 1,000,000`** (`n_t = 360`) | `21,587.8 MiB` (`R_vec_full`, `140.00 s`) / `19,384.3 MiB` (`Rcpp_full`, `12.30 s`) | `512.5 MiB` (`Δ = 465.2`, `121.21 s`) | `126.4 MiB` (`Δ = 79.1`, `106.17 s`) | `70.5 MiB` (`Δ = 2.69`, `8.65 s`) |
| **16-Worker Parallel PSA** (`n_i = 100,000`, `P = 16`) | `26,237.9 MiB` (`R_vec_full`, `34.08 s`) / `31,033.7 MiB` (`Rcpp_full`, `4.78 s`) | `1,876.9 MiB` (`33.15 s`, **14.0× less R RAM**) | `1,844.2 MiB` (`25.72 s`, **−22.4% vs. time-step**) | `149.8 MiB` (`2.09 s`, **207× less than `Rcpp_full`**) |
| **1,000-PSA EVPI at \$50,000/QALY** (vs. `Fixed_100000`) | `+44.11%` bias at `n_i = 100` (`$5,463.57`) | — | — | `+0.01%` (`Fixed_50000`, `51.14 s`); `+0.18%` dev. (`Stein_Tol450`, `54.17 s`); `+0.03%` dev. (`Adapt_Tol450`, `58.88 s`) |

---

## License

This project is released under the [MIT License](LICENSE).
