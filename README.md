# Batched Data Streaming for Health Economic Microsimulation

Companion code, benchmark datasets, and figure-reproduction scripts for:

> **Breaking the Memory Wall in Health Economic Microsimulation: A Practical Guide to Batched Data Streaming, Parallel Probabilistic Sensitivity Analysis, and Adaptive Monte Carlo Convergence in R and C++**  
> Aku-Ville Lehtimäki ([ORCID: 0000-0003-0995-3935](https://orcid.org/0000-0003-0995-3935)), Janne Martikainen ([ORCID: 0000-0003-0855-3921](https://orcid.org/0000-0003-0855-3921))  
> School of Pharmacy, Faculty of Health Sciences, University of Eastern Finland, Kuopio, Finland

This repository serves as the memory-scalability companion to Lehtimäki & Martikainen (*PharmacoEconomics* 2025;44(4):379–387; `doi:10.1007/s40273-025-01526-8`). It implements and benchmarks five R and C++/Rcpp microsimulation architectures on a 360-month (30-year) history- and time-dependent Sick-Sicker model incorporating baseline heterogeneity, log-normal frailty, distributional cost-effectiveness analysis (DCEA) socioeconomic quintiles, age-dependent competing mortality, continuous `S1` sojourn duration effects, prior relapse history counters, and paired Common Random Numbers (CRN).

---

## Key Methodological Highlights

1. **Constant *O*(1) Memory Scaling (`R_stream_batched` & `Rcpp_stream`):** Replaces full `n_i × (n_t + 1)` individual-by-cycle trajectory matrices with cache-sized batch processing (`B` individuals), **Chan–Welford** online sufficient statistics, and incremental `(n_t + 1) × S` Markov state-occupancy and DCEA subgroup accumulators.
2. **CPU Cache-Locality Speedup in Native R:** Tuning batch size to `B_opt = 25,000` accelerates pure-R execution by **21.7%** relative to an unbatched single pass (`10.68 s` vs `13.63 s` at `n_i = 100,000`, `n_t = 360`) while holding Peak RSS near `127–135 MiB`.
3. **Elimination of the Parallel PSA Memory Wall:** Across 16 parallel probabilistic sensitivity analysis (PSA) workers (`n_i = 100,000`), aggregate Peak RSS drops from `27,697.6 MiB` (`27.05 GiB`) in full-history vectorized R to `2,074.3 MiB` (`2.03 GiB`) in `R_stream_batched` (`13.4×` less RAM) and `1,191.9 MiB` (`1.16 GiB`) in `Rcpp_stream` (`23.2×` less RAM, `15.5×` faster).
4. **Adaptive Online MCSE Convergence & EVPI Bias Control:** Constraining cohort sizes (`n_i = 100` or `250`) under RAM limits leaks first-order Monte Carlo variance (`48.04%` and `27.35%` of total PSA variance) into Expected Value of Perfect Information (EVPI), biasing `$50,000/QALY` EVPI upward by **+44.11%** and **+16.46%**. Boundary-aware adaptive MCSE stopping (`Adapt_Boundary`) cuts runtime by **4.18×** (`26.46 s` vs `110.68 s`) with only **+0.74%** EVPI error and **0.0 pp** error in cost-effectiveness probability `P(CE)`.

---

## Repository Structure

```text
.
├── code/
│   ├── model_params.R              # Base-case parameters, PSA distributions, & deterministic 31-bit LCG RNG
│   ├── microsim_r_architectures.R  # Native R implementations: R_vec_full, R_vec_time_step, R_stream_batched
│   ├── microsim_rcpp.cpp           # C++/Rcpp implementations: Rcpp_full, Rcpp_stream (+ adaptive MCSE & CRN SplitMix64)
│   ├── worker_exp1.R               # Experiment 1: Numerical equivalence across point estimates, traces, & DCEA quintiles
│   ├── worker_single.R             # Isolated single-process runner used by Experiment 2 & 3
│   ├── worker_parallel_psa.R       # Multi-worker parallel PSA runner used by Experiment 4
│   ├── run_benchmarks.py           # Automated Linux /proc/<pid>/status VmHWM Peak RSS harness (Experiments 1–5)
│   ├── run_exp5_evpi.R             # Experiment 5: 1,000-draw PSA comparing fixed cohorts vs Adapt_Tol450 & Adapt_Boundary
│   └── make_figures.py             # Generates Figures 1–4 (300 DPI PNG) strictly from results/*.csv
├── results/
│   ├── hardware_info.txt           # Server OS, CPU cache hierarchy, RAM, R, GCC, & Python versions
│   ├── exp1_verification.csv       # Point estimates, MCSEs, & max discrepancies across all 5 architectures
│   ├── exp1_dcea_subgroups_R.csv   # Equity quintile (Q1–Q5) equivalence across R architectures
│   ├── exp1_dcea_subgroups_Rcpp.csv# Equity quintile (Q1–Q5) equivalence across C++ architectures
│   ├── exp2_scaling_ni.csv         # Kernel Peak RSS & runtime across cohort sizes n_i = 1,000 to 1,000,000
│   ├── exp2_scaling_nt.csv         # Kernel Peak RSS & runtime across time horizons n_t = 30 to 600 months
│   ├── exp3_batch_tuning.csv       # Native R batch-size sweep B = 250 to 100,000
│   ├── exp4_parallel_psa.csv       # 16-draw parallel PSA aggregate Peak RSS & wall-clock times (P = 1 to 16)
│   ├── exp5_evpi_bias.csv          # 1,000-PSA summary metrics, EVPI ($50k/QALY), & worst DCEA quintile MCSE
│   ├── exp5_evpi_curve.csv         # EVPI & P(CE) across WTP thresholds ($20,000–$80,000/QALY)
│   ├── exp5_anova_decomposition.csv# O'Hagan et al. (2007) ANOVA variance decomposition
│   └── exp5_all_draws.csv          # Draw-level outputs across all 1,000 PSA iterations & 11 settings
├── figures/
│   ├── fig1_architecture.png
│   ├── fig2_memory_runtime_scaling.png
│   ├── fig3_batch_and_parallel_psa.png
│   └── fig4_evpi_bias_and_adaptive.png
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
  - *Note:* `code/run_benchmarks.py` uses Python's standard library only and polls Linux `/proc/<pid>/status` (`VmHWM`) for kernel-accurate memory measurement; individual R scripts (`worker_exp1.R`, `worker_single.R`, `worker_parallel_psa.R`, `run_exp5_evpi.R`) also run directly on Windows, macOS, and Linux.

---

## Quick Start (R and Rcpp/C++)

```r
source("code/model_params.R")
source("code/microsim_r_architectures.R")
Rcpp::sourceCpp("code/microsim_rcpp.cpp")

p <- get_base_params()

# 1. Constant-memory batched streaming in pure R (cache-optimal B = 25,000)
res_r <- run_R_stream_batched(n.i = 100000L, batch_size = 25000L, p = p, seed = 42L)
print(c(INMB = res_r$inmb, MCSE = res_r$mcse_inmb, ICER = res_r$icer))
print(res_r$subgroups)

# 2. Constant-memory C++ streaming with boundary-aware adaptive stopping
res_cpp <- run_rcpp_stream(
  n_i = 100000L, params = p, seed = 42L,
  n_min = 2500L, check_every = 2500L,
  z_boundary = 4.0, mcse_tight = 300.0
)
print(c(n_sim = res_cpp$n_sim, INMB = res_cpp$inmb, MCSE = res_cpp$mcse_inmb))
```

---

## Reproducing Experiments and Figures

Run commands from the repository root:

1. **Experiment 1 (Numerical Equivalence across R & C++):**
   ```bash
   Rscript code/worker_exp1.R
   ```
2. **Full Benchmark Suite (Experiments 1–5 with Linux `/proc` Peak RSS profiling):**
   ```bash
   python3 code/run_benchmarks.py
   ```
3. **Experiment 5 Standalone (1,000-PSA EVPI Bias & Adaptive Stopping):**
   ```bash
   Rscript code/run_exp5_evpi.R
   ```
4. **Regenerate Publication Figures 1–4 (`figures/*.png` at 300 DPI):**
   ```bash
   python3 code/make_figures.py
   ```

---

## Summary of Benchmark Findings (`results/`)

Reference hardware (see `results/hardware_info.txt`): Dual Intel Xeon Gold 5416S (32 physical cores / 64 logical CPUs, 64 MiB L2, 120 MiB L3, 502.94 GiB RAM), RHEL 9 (Linux 5.14), R 4.5.1, GCC 11.5.0.

| Benchmark Comparison | Full-History Baseline | Batched R Streaming (`R_stream_batched`) | C++ Streaming (`Rcpp_stream`) |
| :--- | :--- | :--- | :--- |
| **Max difference vs. full-history** (`n_i = 20,000`) | Reference | `3.67 × 10^-11` INMB (`0.0` trace) | `0.0` exact across all metrics |
| **Peak RSS at `n_i = 250,000` (`n_t = 360`)** | `4,966.8 MiB` (`R_vec_full`) | `127.0 MiB` (**39.1× less RAM**) | `79.9 MiB` (**62.2× less RAM**) |
| **Peak RSS at `n_i = 1,000,000` (`n_t = 360`)** | `>14 GiB cap` (`18.83 GiB` raw) | `129.3 MiB` (`107.09 s`) | `81.4 MiB` mean (`9.70 s`) |
| **16-Worker Parallel PSA (`n_i = 100,000`)** | `27,697.6 MiB` (`37.38 s`) | `2,074.3 MiB` (`30.48 s`, **13.4× less RAM**) | `1,191.9 MiB` (`2.41 s`, **23.2× less RAM**) |
| **1,000-PSA EVPI at \$50,000/QALY** | `+44.11%` bias at `n_i = 100` | — | `+0.03%` (`Adapt_Tol450`), `+0.74%` (`Adapt_Boundary`, **4.18× speedup**) |

---

## License

This project is released under the [MIT License](LICENSE).
