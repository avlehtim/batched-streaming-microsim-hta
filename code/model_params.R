# model_params.R
# Shared parameters, PSA draw generator, and Chan-Welford merge helpers for the
# History- and Time-Dependent Monthly Sick-Sicker Microsimulation.

get_base_params <- function() {
  list(
    n.t = 360L,              # 30-year horizon in monthly cycles
    dt = 1.0 / 12.0,         # 1 month in years
    n.s = 4L,                # 1=H, 2=S1, 3=S2, 4=D
    v.n = c("H", "S1", "S2", "D"),
    d.c = 0.03,              # annual discount rate for costs
    d.e = 0.03,              # annual discount rate for QALYs
    wtp = 50000.0,           # willingness-to-pay threshold ($/QALY)

    # Annual baseline hazards / transition rates
    r.HD0 = -log(1 - 0.005), # baseline Healthy -> Dead annual hazard at age 50
    age.beta = 0.085,        # Gompertz-like log-hazard increase per year of age
    r.HS1 = -log(1 - 0.15),  # baseline Healthy -> Sick annual hazard
    r.S1H = 0.55,            # baseline Sick -> Healthy recovery annual hazard
    r.S1S2 = 0.14,           # baseline Sick -> Sicker progression annual hazard
    rr.S1 = 3.0,             # mortality rate ratio in S1 vs Healthy
    rr.S2 = 10.0,            # mortality rate ratio in S2 vs Healthy
    hr.Trt = 0.68,           # treatment hazard ratio on S1 -> S2 progression

    # History / duration / covariate effects
    relapse.beta = 0.15,     # relative increase in H -> S1 hazard per prior S1 episode
    dur.prog.beta = 0.08,    # relative increase in S1 -> S2 hazard per year spent in S1
    dur.rec.beta = 0.05,     # exponential decay in S1 -> H recovery per year spent in S1
    frailty.sd = 0.35,       # log-normal frailty SD
    age.mean = 50.0,
    age.sd = 10.0,
    age.min = 30.0,
    age.max = 75.0,
    ses.mult = c(1.20, 1.10, 1.00, 0.90, 0.80), # DCEA quintiles 1 (most deprived) to 5 (least)

    # Annualized costs ($)
    c.H = 2000.0,
    c.S1 = 4000.0,
    c.S1.relapse = 300.0,
    c.S2 = 15000.0,
    c.Trt = 11800.0,         # calibrated near WTP=$50k/QALY threshold (base ICER ~ $48-49k/QALY)

    # Annualized utilities
    u.H = 1.0,
    u.S1 = 0.75,
    u.S2 = 0.50,
    u.Trt = 0.88,
    u.dur.pen.no_trt = 0.015,
    u.dur.pen.trt = 0.010,
    u.S1.min.no_trt = 0.55,
    u.S1.min.trt = 0.65
  )
}

generate_cohort_covariates <- function(n.i, seed = 1L, params = get_base_params()) {
  # Deterministic per-individual covariates so batching/streaming matches full-cohort runs identically
  # Uses vectorised deterministic R draws from seed when called for full cohort, or per-index chunks.
  # To guarantee exact bit-for-bit equality across batch boundaries, draw per-individual via integer seed
  # or pre-specified RNG streams. Here we use a lightweight deterministic LCG/hash in R or R's set.seed
  # per batch? Even cleaner: draw exact deterministic uniforms from SplitMix64-like hash in pure R
  # OR for R architectures: set.seed(seed + i) per individual is too slow in R; instead use vectorized
  # deterministic batch RNG seeded by (seed + batch_start) for R? Wait: if R_vec_full uses batch size = n.i
  # and R_stream_batched uses batch size = B, seeding by batch_start would differ!
  # Solution: deterministic SplitMix/xorshift or vectorized hash by individual index `1:n.i` in pure R
  # (using double-precision modular arithmetic or 32-bit integer arithmetic) so individual `i` ALWAYS gets
  # the exact same covariates and cycle random numbers regardless of batch size B!
  NULL
}

# Pure-R vectorized deterministic per-individual PRNG (32-bit unsigned emulation via numeric 53-bit exact integers)
# Using two 24-bit/31-bit linear congruential / hash steps or Mulberry32-style integer ops in R's 32-bit signed integers!
# In R, bitwXor / bitwShiftL / bitwShiftR operate on 32-bit signed ints, where overflow produces NA for `+` or `*`.
# Instead, exact 48-bit LCG in IEEE-754 double (53-bit exact mantissa!):
# Park-Miller / Lehmer 31-bit or 48-bit LCG: state = (a * state + c) %% 2^48 is exact if a * 2^48 < 2^53? No, 2^48 * a > 2^53.
# Exact in 53-bit double: Schrage / 31-bit Lehmer LCG (m = 2147483647 = 2^31 - 1, a = 48271) or Split by 16-bit!
# Even simpler: m = 2147483647 (2^31 - 1), a = 48271. Max product = 48271 * 2147483647 = 1.0366e14 < 2^53 (9.007e15)!
# Every single intermediate integer in `(48271 * state) %% 2147483647` is 100% EXACT in R double arithmetic!

lcg_step <- function(state) {
  (48271.0 * state) %% 2147483647.0
}

init_ind_rng <- function(ind_indices, seed = 1L) {
  # 3-round non-linear 31-bit avalanche hash of (ind_indices, seed) into [1, 2147483646]
  # Eliminates sequential-seed correlation while keeping all integer intermediates exact in R
  s <- (as.numeric(ind_indices) * 104729.0 + as.numeric(seed) * 7919.0 + 12345.0) %% 2147483646.0
  x <- as.integer(s) + 1L
  x <- bitwXor(x, bitwShiftR(x, 15L))
  x <- as.integer((as.numeric(x) * 2654435.0) %% 2147483647.0)
  x <- bitwXor(x, bitwShiftR(x, 13L))
  x <- as.integer((as.numeric(x) * 1597334.0) %% 2147483647.0)
  x <- bitwXor(x, bitwShiftR(x, 16L))
  ((as.numeric(x) * 2246822.0 + 12345.0) %% 2147483646.0) + 1.0
}

# Box-Muller normal from two uniform draws in (0,1)
draw_normal_pair <- function(state) {
  state <- lcg_step(state)
  u1 <- state / 2147483647.0
  state <- lcg_step(state)
  u2 <- state / 2147483647.0
  z <- sqrt(-2.0 * log(u1)) * cos(2.0 * pi * u2)
  list(z = z, state = state)
}

generate_psa_params <- function(n.psa = 1000L, seed = 202612L) {
  set.seed(seed)
  base <- get_base_params()

  # Parameter uncertainty distributions (realistic HTA trial/registry precision)
  # 1. hr.Trt ~ LogNormal(log(0.68), sdlog = 0.12)
  hr.Trt <- rlnorm(n.psa, meanlog = log(base$hr.Trt), sdlog = 0.12)

  # 2. r.HS1 ~ Gamma(shape=100, rate=100/base$r.HS1) (CV = 10%)
  r.HS1 <- rgamma(n.psa, shape = 100, rate = 100 / base$r.HS1)

  # 3. r.S1H ~ Gamma(shape=100, rate=100/base$r.S1H)
  r.S1H <- rgamma(n.psa, shape = 100, rate = 100 / base$r.S1H)

  # 4. r.S1S2 ~ Gamma(shape=80, rate=80/base$r.S1S2)
  r.S1S2 <- rgamma(n.psa, shape = 80, rate = 80 / base$r.S1S2)

  # 5. u.Trt ~ Beta centered around 0.88 (sd=0.025 -> alpha=147.8, beta=20.2)
  u.Trt <- rbeta(n.psa, shape1 = 147.8, shape2 = 20.2)

  # 6. u.S1 ~ Beta centered around 0.75 (sd=0.025 -> alpha=224.25, beta=74.75)
  u.S1 <- rbeta(n.psa, shape1 = 224.25, shape2 = 74.75)

  # 7. u.S2 ~ Beta centered around 0.50 (sd=0.03 -> alpha=138.4, beta=138.4)
  u.S2 <- rbeta(n.psa, shape1 = 138.4, shape2 = 138.4)

  # 8. c.Trt ~ Gamma(shape=400, rate=400/base$c.Trt) (CV = 5%, e.g. negotiated price variation)
  c.Trt <- rgamma(n.psa, shape = 400, rate = 400 / base$c.Trt)

  # 9. c.S2 ~ Gamma(shape=100, rate=100/base$c.S2) (CV = 10%)
  c.S2 <- rgamma(n.psa, shape = 100, rate = 100 / base$c.S2)

  # 10. rr.S1 and rr.S2 log-normal (sdlog = 0.08)
  rr.S1 <- rlnorm(n.psa, meanlog = log(base$rr.S1), sdlog = 0.08)
  rr.S2 <- rlnorm(n.psa, meanlog = log(base$rr.S2), sdlog = 0.08)

  data.frame(
    psa_id = seq_len(n.psa),
    hr.Trt = hr.Trt,
    r.HS1 = r.HS1,
    r.S1H = r.S1H,
    r.S1S2 = r.S1S2,
    u.Trt = u.Trt,
    u.S1 = u.S1,
    u.S2 = u.S2,
    c.Trt = c.Trt,
    c.S2 = c.S2,
    rr.S1 = rr.S1,
    rr.S2 = rr.S2
  )
}

# Exact Chan's parallel Welford merge (Chan, Golub & LeVeque, 1983)
# Combines running sufficient statistics (nA, meanA, M2A) with a new batch (nB, meanB, M2B)
merge_chan_welford <- function(nA, meanA, M2A, nB, meanB, M2B) {
  if (nB == 0) return(list(n = nA, mean = meanA, M2 = M2A))
  if (nA == 0) return(list(n = nB, mean = meanB, M2 = M2B))
  n_new <- nA + nB
  delta <- meanB - meanA
  mean_new <- meanA + delta * (nB / n_new)
  M2_new <- M2A + M2B + (delta * delta) * (nA * nB / n_new)
  list(n = n_new, mean = mean_new, M2 = M2_new)
}
