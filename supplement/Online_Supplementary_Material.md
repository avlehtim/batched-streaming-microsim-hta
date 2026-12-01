# Online Supplementary Material

**Article:** Memory-Efficient Health Economic Microsimulation in R and C++: Time-Stepped Vectorization, Batched Data Streaming, and Online Monte Carlo Precision Control  
**Authors:** Aku-Ville Lehtimäki (ORCID: 0000-0003-0995-3935), Janne Martikainen (ORCID: 0000-0003-0855-3921)  
**Affiliation:** School of Pharmacy, Faculty of Health Sciences, University of Eastern Finland, Kuopio, Finland  
**Repository:** https://github.com/avlehtim/batched-streaming-microsim-hta  

---

## Section S1. Complete Refactored Code Templates (R and Rcpp/C++)

Tables S1 and S2 provide complete, copy-on-modify-safe native R and C++/Rcpp streaming templates matching the runnable implementations in `code/microsim_r_architectures.R` and `code/microsim_rcpp.cpp`.

**Table S1.** Step-by-step refactoring of a DARTH-style vectorized R microsimulation into constant-in-n~i~ batched data streaming (`run_R_stream_batched`) with global and DCEA subgroup Chan–Welford updates and incremental Markov traces.

| Step | Native R Implementation (run_R_stream_batched) |
| :--- | :--- |
| 1a. Initialize global Chan–Welford accumulators | `cw_n <- 0; cw_mean <- numeric(7); cw_M2 <- numeric(7)` |
| 1b. Initialize DCEA quintile & Markov trace arrays | `sub_n <- sub_dC <- sub_dE <- sub_inmb <- sub_M2 <- numeric(5); tr0_cnt <- tr1_cnt <- matrix(0, n.t+1L, 4L)` |
| 2. Loop over batches of size B (e.g., B = 25,000) | `for (i0 in seq(1L, n.i, by = batch_size)) { idx <- i0:min(n.i, i0 + batch_size - 1L); m <- length(idx)` |
| 3a. Generate hashed per-individual baseline covariates | `  cov <- init_batch_covariates(idx, seed, p)` |
| 3b. Run DARTH Probs/Costs/Effs per strategy & add traces | `  b0 <- sim_batch_strategy(cov, Trt = 0L, p); tr0_cnt <- tr0_cnt + b0$tr_cnt` |
| 3c. Run paired CRN comparator strategy & add traces | `  b1 <- sim_batch_strategy(cov, Trt = 1L, p); tr1_cnt <- tr1_cnt + b1$tr_cnt` |
| 4. Form paired outcomes, batch mean & M~2,B~ | `  dC <- b1$tc - b0$tc; dE <- b1$te - b0$te; inmb <- p$wtp * dE - dC; X <- cbind(b0$tc, b1$tc, b0$te, b1$te, dC, dE, inmb); bm <- colMeans(X); bM2 <- colSums((X - rep(bm, each = m))^2)` |
| 5a. Global Chan parallel merge | `  n_new <- cw_n + m; d <- bm - cw_mean; cw_mean <- cw_mean + d * (m / n_new); cw_M2 <- cw_M2 + bM2 + (d^2) * (cw_n * m / n_new); cw_n <- n_new` |
| 5b. Per-quintile DCEA Chan parallel merge | `  for (q in 1:5) { iq <- (cov$quintile == q); nq <- sum(iq); if (nq > 0L) { nt <- sub_n[q] + nq; dq <- mean(inmb[iq]) - sub_inmb[q]; sub_inmb[q] <- sub_inmb[q] + dq * (nq / nt); sub_M2[q] <- sub_M2[q] + sum((inmb[iq] - mean(inmb[iq]))^2) + (dq^2) * (sub_n[q] * nq / nt); sub_n[q] <- nt } }` |
| 6. Optional online MCSE stopping check | `  if (!is.null(mcse_tol) && cw_n >= n_min && sqrt((cw_M2[7] / (cw_n - 1)) / cw_n) <= mcse_tol) break }` |
| 7. Normalize traces & compute final MCSE | `tr0 <- tr0_cnt / cw_n; tr1 <- tr1_cnt / cw_n; mcse_inmb <- sqrt((cw_M2[7] / (cw_n - 1)) / cw_n)` |

**Table S2.** Rcpp/C++ streaming (`run_rcpp_stream`) and deterministic two-stage Stein (`run_rcpp_stein`) kernels using SplitMix64 CRN and scalar Welford accumulators.

| Step | C++/Rcpp Implementation (run_rcpp_stream & run_rcpp_stein) |
| :--- | :--- |
| 1. Define 24-byte Welford struct (64-bit count) | `struct WelfordStat { int64_t n=0; double mean=0.0, M2=0.0; void update(double x){ ++n; double d=x-mean; mean+=d/n; M2+=d*(x-mean); } double mcse() const { return (n>1)?std::sqrt((M2/(n-1.0))/n):0.0; } };` |
| 2. Allocate trace arrays O(n~t~ S) & stream individuals | `std::vector<double> tr0_cnt((n_t+1)*4, 0.0), tr1_cnt((n_t+1)*4, 0.0); for (int i = 0; i < n_i; ++i) {` |
| 3a. Draw covariates once per individual via rng_cov | `  SplitMix64 rng_cov(ind_seed); double age0 = sample_age(rng_cov); double frailty = sample_frailty(rng_cov); int q = std::min(4, int(rng_cov.next_unif() * 5.0));` |
| 3b. Evaluate paired strategies with CRN cycle stream | `  double tc[2]={0,0}, te[2]={0,0}; for (int trt = 0; trt <= 1; ++trt) { SplitMix64 rng_cyc(ind_seed ^ 0x517cc1b727220a95ULL);` |
| 3c. Record t = 0 baseline & step cycles t = 0..n~t~−1 | `    /* record baseline t=0 cost/util/trace in state=1; loop t=0..n_t-1 updating state, dur, rel, tc[trt], te[trt], tr_cnt[(t+1)*4+state-1] */ }` |
| 4. Update global & quintile Welford stats | `  double dc=tc[1]-tc[0], de=te[1]-te[0], inmb=mp.wtp*de-dc; w_inmb.update(inmb); sub_inmb[q].update(inmb); simulated=i+1;` |
| 5a. Two-stage Stein option (zero peeking) | `if (simulated == n_pilot) { double s0_sq = w_inmb.M2 / (simulated - 1.0); n_target = std::min<int>(n_max, std::max(n_pilot, (int)std::ceil(s0_sq / (mcse_tol * mcse_tol)))); }` |
| 5b. Online sequential boundary / tolerance option | `if (simulated >= n_min && (simulated % check_every) == 0) { double se = w_inmb.mcse(); if (std::abs(w_inmb.mean) > z_boundary * se && se <= mcse_guard) break; if (se <= mcse_tight) break; } }` |
| 6. Normalize aggregated Markov traces | `for (int k = 0; k < (n_t+1)*4; ++k) { tr0[k] = tr0_cnt[k] / simulated; tr1[k] = tr1_cnt[k] / simulated; }` |

---

## Section S2. Mathematical Formulations and Parameterization

### S2.1 Bivariate Chan–Welford Co-Moment for Multi-WTP Evaluation

Tracking the single incremental cost-effectiveness co-moment C~CE~ = Σ(ΔC~i~ − ΔC̄)(ΔE~i~ − ΔĒ) alongside marginal M~2,ΔC~ and M~2,ΔE~ enables exact first-order variance and MCSE computation at any willingness-to-pay λ from a single streaming pass:

> C~CE,new~ = C~CE,A~ + C~CE,B~ + δ~C~ · δ~E~ · (n~A~ · n~B~ / n~new~)

> Var(INMB(λ)) = λ^2^ · s~ΔE~^2^ + s~ΔC~^2^ − 2λ · (C~CE~ / (n − 1)),    MCSE(λ) = √(Var(INMB(λ)) / n)

### S2.2 Two-Stage Stein Sample Size Rule and Experiment 5 Controller Parameters

Using pilot batch B~0~ (2,500 individuals) with sample variance s~0,k~^2^ on PSA draw k, the deterministic total sample size required to target first-order MCSE ≤ τ in expectation without sequential peeking is:

> n~k~^Stein^ = min(n~max~, max(B~0~, ceil(s~0,k~^2^ / τ^2^)))

Because second-stage termination ignores interim draws, the resulting draw mean is unbiased under approximate normality (with slight residual correlation possible when cost skewness causes sample mean and sample variance to covary). Across 1,000 PSA draws in `Stein_Tol450`, zero draws reached the `n_max = 100,000` cap (`max n_sim = 93,727`; mean MCSE across all draws `$450.78`), confirming that the `$529.02` maximum MCSE (`psa_id = 143`, `n_sim = 21,691`) resulted solely from pilot variance underestimation in a skewed draw rather than hitting `n_max`.

**Table S2B.** Hyperparameters for adaptive and Stein precision controllers in Experiment 5.

| Controller Rule | Min / Pilot (n_min / B_0) | Check Interval (B_chk) | Max (n_max) | Boundary (z_crit) | Guard (τ_guard, $) | Tight / Target (τ, $) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Adapt_Boundary_Fast` | 1,000 | 1,000 | 50,000 | 3.0 | 3,000 | 500 |
| `Adapt_Boundary_Mid` | 1,000 | 1,000 | 100,000 | 3.5 | 2,500 | 400 |
| `Adapt_Boundary_Strict` | 2,500 | 2,500 | 100,000 | 4.0 | 1,200 | 300 |
| `Adapt_Tol450` | 2,500 | 2,500 | 100,000 | — | — | 450 |
| `Stein_Tol450` | 2,500 | — (2-stage) | 100,000 | — | — | 450 |

### S2.3 Discrete-Time Competing Risks and Model Parameterization

Within each monthly cycle (Δt = 1/12 yr), given active cause-specific exit hazards {r~m~} summing to r~tot~ = Σ~m~ r~m~, exit and transition probabilities follow continuous-time competing-risk scaling:

> p~exit~ = 1 − exp(−r~tot~ · Δt),    p~m~ = p~exit~ · (r~m~ / r~tot~),    p~stay~ = 1 − p~exit~

Sojourn duration d~S1,i,t~ (months) starts at 0, increments by 1 month while remaining in S1, sets to 1 upon newly entering S1, and resets to 0 immediately upon leaving S1. Prior episode count e~i,t~ increments cumulatively by 1 upon every S1 entry. Discrete annual discounting (d~c~ = d~e~ = 0.03) is evaluated monthly at cycles t = 0, 1, ..., 360 as (1 + d)^−t/12^. Utility decrements in S1 satisfy u~S1~^untreated^ = max(0.55, u~S1~ − 0.015 · d~S1~/12) and u~S1~^treated^ = max(0.65, u~Trt~ − 0.010 · d~S1~/12).

**Table S3.** Base-case parameters and probabilistic sensitivity analysis (PSA) distributions (`model_params.R`; 1,000 independent draws, seed `202612`).

| Parameter | Description | Base Case | PSA Distributionᵃ |
| :--- | :--- | :--- | :--- |
| a~i,0~ | Baseline age (years) | TruncNorm(50, 10^2^, [30, 75]) | Fixed cohort heterogeneity |
| z~i~ | Individual frailty multiplier | LogNormal(0, 0.35^2^) | Fixed cohort heterogeneity |
| g~i~ | DCEA socioeconomic quintile (H → S1 mult.) | {1, ..., 5} (1.20 to 0.80) | Uniform across quintiles |
| r~HD,0~ | Annual H → D hazard at age 50 (slope 0.085/yr) | −ln(1 − 0.005) = 0.00501 | Fixed |
| r~HS1~ | Baseline annual H → S1 hazard (+15% per e~i,t~) | −ln(1 − 0.15) = 0.16252 | Gamma(100, 100 / 0.16252) |
| r~S1H~ | Annual S1 → H recovery hazard (decay 0.05/yr) | 0.55 | Gamma(100, 100 / 0.55) |
| r~S1S2~ | Annual S1 → S2 hazard (+8%/yr in S1) | 0.14 | Gamma(80, 80 / 0.14) |
| HR~Trt~ | Treatment hazard ratio on S1 → S2 | 0.68 | LogNormal(ln(0.68), 0.12^2^) |
| RR~S1~, RR~S2~ | Mortality rate ratios in S1, S2 vs H | 3.0, 10.0 | LogNormal(ln(RR), 0.08^2^) |
| c~H~, c~S1~, c~S2~ | Annualized state costs (+$300 per e~i,t~ in S1) | $2,000; $4,000; $15,000 | c~S2~ ∼ Gamma(100, 100 / 15,000) |
| c~Trt~ | Annualized treatment cost (in S1 and S2) | $11,800 | Gamma(400, 400 / 11,800) |
| u~H~ | Annualized Healthy utility | 1.00 | Fixed |
| u~Trt~, u~S1~, u~S2~ | Annualized utilities (S1 floors 0.65 / 0.55)^b^ | 0.88; 0.75; 0.50 | Beta(147.8, 20.2); Beta(224.25, 74.75); Beta(138.4, 138.4) |

^a^Gamma distributions use shape–rate parameterization `Gamma(shape, rate)`.  
^b^Across all 1,000 PSA draws, strict utility ordering `u_Trt > u_S1 > u_S2` held in 100% of draws.

---

## Section S3. Complete Benchmark Tables

### S3.1 Empty Process Baseline, Equivalence, and Hashed RNG Independence (Exp 0 & Exp 1)

Empty R runtime baselines (`r = 3` replicates) measured `47.32 ± 0.03 MiB` Tree PSS (`55.73 ± 0.05 MiB` Peak RSS) for base `Rscript` and `67.79 ± 0.06 MiB` Tree PSS (`77.10 ± 0.04 MiB` Peak RSS) for `Rscript` with compiled `Rcpp` loaded. Verification of the 3-round hashed `init_ind_rng()` yielded lag-1 autocorrelation `r = 0.0130`, Kolmogorov–Smirnov uniformity `p = 0.2914`, and zero `NA`s over 20,000 individuals; across 20 sequential steps for 100,000 individuals, adjacent-individual correlations remained bounded within `|r| ≤ 0.0092`, and across 1,000 adjacent 360-cycle individual streams, pairwise correlation averaged `r = −0.0006` (`SD = 0.0523` vs. theoretical `1/√360 = 0.0527`). Production pipelines requiring cryptographic-grade guarantees should prefer counter-based RNG or formal TestU01 SmallCrush validation.

**Table S4.** Experiment 1 numerical equivalence (`n_i = 20,000`, `n_t = 360`, paired CRN) and DCEA quintile verification (`Rcpp_stream`).

| Metric / Architecture | ΔC ($) | ΔE (QALYs) | ICER ($/QALY) | INMB ($50k) | MCSE ($) | Max Diff vs Ref | Max Trace Diff |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| R_vec_full | 45,271.67 | 0.86620 | 52,264.66 | −1,961.65 | 738.33 | 0.00 | 0.00 |
| R_vec_time_step | 45,271.67 | 0.86620 | 52,264.66 | −1,961.65 | 738.33 | 3.89 × 10^-11^ | 0.00 |
| R_stream_batched | 45,271.67 | 0.86620 | 52,264.66 | −1,961.65 | 738.33 | 3.87 × 10^-11^ | 0.00 |
| Rcpp_full | 45,084.15 | 0.88004 | 51,229.49 | −1,082.00 | 754.77 | 0.00 | 0.00 |
| Rcpp_stream | 45,084.15 | 0.88004 | 51,229.49 | −1,082.00 | 754.77 | 0.00 | 0.00 |
| DCEA Q1 / Q5 (Rcpp_stream) | 52,005.77 / 38,178.67 | 0.95284 / 0.82234 | — | −4,363.90 / +2,938.31 | 1,717.02 / 1,707.15 | 0.00 | — |

### S3.2 Full Cohort Size, Horizon, and Garbage-Collection Scaling (Exp 2 & Exp 3)

**Table S5.** Full Experiment 2 scaling across `n_i = 1,000–1,000,000` (`n_t = 360`) and `n_t = 30–600` (`n_i = 100,000`). Values report mean Total Tree PSS / ΔPSS over empty process baseline (MiB) and simulation time (s).

| Scale | R_vec_full PSS (Δ) / Time | R_vec_time_step PSS (Δ) / Time | R_stream_batched PSS (Δ) / Time | Rcpp_full PSS (Δ) / Time | Rcpp_stream PSS (Δ) / Time |
| :--- | :--- | :--- | :--- | :--- | :--- |
| n~i~ = 1,000 | 117.3 (70.0) / 0.31 s | 117.2 (69.9) / 0.30 s | 117.6 (70.3) / 0.34 s | 76.2 (8.4) / 0.019 s | 70.4 (2.6) / 0.012 s |
| n~i~ = 5,000 | 147.5 (100.2) / 0.97 s | 117.8 (70.5) / 0.70 s | 118.2 (70.9) / 0.76 s | 166.8 (99.0) / 0.085 s | 70.4 (2.6) / 0.055 s |
| n~i~ = 10,000 | 252.8 (205.5) / 1.55 s | 118.3 (70.9) / 1.35 s | 118.6 (71.3) / 1.34 s | 263.2 (195.4) / 0.146 s | 70.4 (2.6) / 0.100 s |
| n~i~ = 25,000 | 482.7 (435.4) / 3.68 s | 123.5 (76.2) / 3.14 s | 125.0 (77.7) / 3.04 s | 552.4 (484.6) / 0.388 s | 70.4 (2.6) / 0.259 s |
| n~i~ = 50,000 | 1,098.0 (1,050.7) / 7.00 s | 125.3 (78.0) / 6.15 s | 125.2 (77.8) / 5.79 s | 1,034.4 (966.6) / 1.059 s | 70.4 (2.6) / 0.483 s |
| n~i~ = 100,000 | 2,028.3 (1,981.0) / 13.16 s | 129.4 (82.1) / 14.37 s | 125.1 (77.8) / 10.79 s | 1,999.0 (1,931.2) / 1.670 s | 70.4 (2.6) / 1.001 s |
| n~i~ = 250,000 | 4,504.1 (4,456.8) / 34.35 s | 193.5 (146.1) / 32.21 s | 125.2 (77.8) / 27.77 s | 4,896.4 (4,828.6) / 3.894 s | 70.4 (2.7) / 2.649 s |
| n~i~ = 500,000 | 8,429.0 (8,381.7) / 68.36 s | 311.2 (263.9) / 62.35 s | 126.4 (79.1) / 54.05 s | 9,725.4 (9,657.6) / 7.648 s | 70.5 (2.7) / 4.944 s |
| n~i~ = 1,000,000 | 21,587.8 (21,540.5) / 140.00 s | 512.5 (465.2) / 121.21 s | 126.4 (79.1) / 106.17 s | 19,384.3 (19,316.5) / 12.301 s | 70.5 (2.7) / 8.653 s |
| n~t~ = 30 (100k) | 298.4 (251.1) / 1.68 s | 127.8 (80.5) / 1.22 s | 125.2 (77.9) / 1.08 s | 236.6 (168.8) / 0.169 s | 70.4 (2.6) / 0.119 s |
| n~t~ = 120 (100k) | 861.0 (813.7) / 4.85 s | 128.2 (80.8) / 4.64 s | 124.6 (77.3) / 3.92 s | 717.3 (649.5) / 0.781 s | 70.4 (2.6) / 0.407 s |
| n~t~ = 600 (100k) | 3,078.5 (3,031.1) / 19.31 s | 130.4 (83.1) / 20.87 s | 127.1 (79.8) / 14.62 s | 3,280.7 (3,213.0) / 3.543 s | 70.4 (2.6) / 1.330 s |

**Table S6.** Experiment 3 native R batch-size sweep (`n_i = 100,000`, `n_t = 360`, `r = 5` replicates per batch size) showing R garbage-collection decomposition (`perf` binary unavailable on benchmark host).

| Batch Size B | Sim Time Mean ± SD (s) | R GC Time Mean (s) | Tree PSS Mean (MiB) | ΔPSS Mean (MiB) | Max Vcells Heap (MB) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 250 | 27.39 ± 2.74 | 5.55 | 98.2 | 50.9 | 44.7 |
| 500 | 18.39 ± 0.70 | 3.40 | 118.4 | 71.1 | 64.0 |
| 1,000 | 13.74 ± 0.37 | 2.19 | 117.7 | 70.4 | 64.1 |
| 2,500 | 11.29 ± 0.46 | 1.50 | 117.9 | 70.5 | 64.0 |
| 5,000 | 10.66 ± 0.12 | 1.44 | 118.2 | 70.8 | 64.0 |
| 10,000 | 10.24 ± 0.38 | 1.46 | 118.7 | 71.3 | 64.0 |
| 25,000 | 9.90 ± 0.49 | 1.77 | 125.1 | 77.8 | 64.0 |
| 50,000 | 10.67 ± 0.57 | 2.88 | 127.3 | 80.0 | 64.0 |
| 100,000 | 12.97 ± 0.62 | 6.96 | 131.5 | 84.2 | 64.0 |

### S3.3 Five-Architecture Parallel PSA and Complete 1,000-PSA EVPI Curve & ANOVA Tables (Exp 4 & Exp 5)

**Table S7.** Full Experiment 4 parallel PSA memory and runtime across `P = 1–16` forked workers (`16` draws, `n_i = 100,000`, `n_t = 360`; `r = 3` replicates for all C++ settings and `P ≥ 4` R settings). Reports concurrent Tree PSS and Sum VmHWM upper bound (MiB).

| Workers P | Rcpp_full PSS [VmHWM] / Time | R_vec_full PSS [VmHWM] / Time | R_vec_time_step PSS [VmHWM] / Time | R_stream_batched PSS [VmHWM] / Time | Rcpp_stream PSS [VmHWM] / Time |
| :---: | :--- | :--- | :--- | :--- | :--- |
| P = 1 | 1,999.2 [2,008.6] / 19.08 s | 2,708.4 [2,719.6] / 181.28 s | 133.9 [144.6] / 204.34 s | 128.4 [140.0] / 152.09 s | 70.7 [80.2] / 12.98 s |
| P = 2 | 3,951.7 [4,079.7] / 10.55 s | 4,301.6 [5,070.9] / 93.81 s | 299.7 [339.6] / 108.15 s | 291.3 [329.7] / 80.57 s | 88.9 [222.6] / 6.43 s |
| P = 4 | 7,821.6 [8,075.5] / 6.62 s | 7,641.0 [9,640.2] / 52.53 s | 530.4 [599.3] / 57.97 s | 514.3 [579.8] / 44.78 s | 98.2 [361.0] / 3.44 s |
| P = 8 | 15,555.3 [16,066.6] / 4.49 s | 13,795.9 [17,517.6] / 32.09 s | 977.9 [1,116.9] / 34.56 s | 955.2 [1,079.7] / 25.50 s | 114.9 [638.3] / 1.96 s |
| P = 16 | 31,033.7 [32,049.0] / 4.78 s | 26,237.9 [27,883.0] / 34.08 s | 1,876.9 [2,142.9] / 33.15 s | 1,844.2 [2,077.9] / 25.72 s | 149.8 [1,192.6] / 2.09 s |

**Table S8.** Complete Experiment 5 metrics across all 15 fixed, boundary-adaptive, fixed-tolerance, and two-stage Stein settings evaluated on the identical 1,000 PSA parameter draws (`Rcpp_stream`/`run_rcpp_stein`, 16 workers), including multi-WTP EVPI and balanced O'Hagan ANOVA variance shares.

| Setting | Mean n (Min–Max) | Time (s) | Mean INMB ($50k) | Mean / Max MCSE ($) | Worst Quintile MCSE ($) | O'Hagan MC Share (%) | EVPI ($30k / $50k / $80k) | Deviation vs. Ref ($50k)ᵇ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :---: |
| Fixed_100 | 100 | 0.21 | −1,229.40 | 10,282 / 19,522 | 35,040 | 48.04% | 204.58 / 5,463.57 / 1,306.02 | +44.11% |
| Fixed_250 | 250 | 0.41 | −1,293.06 | 6,564 / 10,062 | 19,568 | 27.35% | 54.88 / 4,415.45 / 834.54 | +16.46% |
| Fixed_500 | 500 | 0.77 | −1,403.75 | 4,657 / 6,778 | 12,821 | 15.86% | 16.52 / 4,007.44 / 717.74 | +5.70% |
| Fixed_1000 | 1,000 | 1.56 | −1,375.17 | 3,303 / 4,458 | 8,604 | 8.63% | 9.13 / 3,872.17 / 595.76 | +2.13% |
| Fixed_2500 | 2,500 | 3.16 | −1,270.67 | 2,091 / 2,755 | 5,163 | 3.52% | 9.15 / 3,857.04 / 574.75 | +1.73% |
| Fixed_5000 | 5,000 | 6.22 | −1,275.16 | 1,479 / 1,995 | 3,557 | 1.79% | 9.54 / 3,832.08 / 565.54 | +1.07% |
| Fixed_10000 | 10,000 | 13.92 | −1,285.60 | 1,045 / 1,397 | 2,468 | 0.89% | 10.20 / 3,818.06 / 564.79 | +0.70% |
| Fixed_25000 | 25,000 | 26.63 | −1,294.26 | 661 / 875 | 1,533 | 0.36% | 9.81 / 3,785.71 / 571.66 | −0.15% |
| Fixed_50000 | 50,000 | 51.14 | −1,258.23 | 468 / 614 | 1,076 | 0.18% | 9.14 / 3,791.57 / 564.36 | +0.01% |
| Fixed_100000 (Ref) | 100,000 | 108.18 | −1,259.50 | 331 / 438 | 757 | 0.09% | 8.86 / 3,791.34 / 564.99 | 0.00% |
| Adapt_Boundary_Fast | 9,383 (1k–50k) | 9.92 | −1,378.57 | 1,876 / 2,995 | 4,682 | N/A^a^ | 11.75 / 3,948.89 / 606.31 | +4.16% |
| Adapt_Boundary_Mid | 13,818 (1k–88k) | 15.86 | −1,356.13 | 1,592 / 2,499 | 3,917 | N/A^a^ | 8.86 / 3,911.87 / 605.07 | +3.18% |
| Adapt_Boundary_Strict | 22,538 (2.5k–100k) | 25.91 | −1,303.06 | 940 / 1,200 | 2,223 | N/A^a^ | 9.22 / 3,819.29 / 581.60 | +0.74% |
| Adapt_Tol450 | 56,095 (10k–95k) | 58.88 | −1,264.29 | 445 / 450 | 1,023 | N/A^a^ | 9.20 / 3,792.62 / 565.65 | +0.03% |
| Stein_Tol450 | 54,904 (7.9k–93.7k) | 54.17 | −1,262.17 | 451 / 529 | 1,037 | N/A^a^ | 9.10 / 3,798.13 / 566.87 | +0.18% |

^a^Balanced one-way O'Hagan ANOVA applies strictly to fixed-n~i~ designs; unadjusted variance ratios (mean(MCSE^2^)/Var(INMB)) were 3.18% (`Fast`), 2.32% (`Mid`), 0.77% (`Strict`), 0.16% (`Adapt_Tol450`), and 0.16% (`Stein_Tol450`).  
^b^Comparison against `Fixed_100000` on the same 1,000 outer parameter draws; differences near ±0.2% reflect first-order MC sampling noise rather than systematic bias.
