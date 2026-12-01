# microsim_r_architectures.R
# Implements 3 native R architectures for the History- & Time-Dependent Monthly Sick-Sicker Model:
#   1. run_R_vec_full()       : Classical DARTH-style full-history matrix storage O(n.i * n.t)
#   2. run_R_vec_time_step()  : Vectorized across n.i, storing only current cycle state O(n.i)
#   3. run_R_stream_batched() : Batched Data Streaming + Chan-Welford online stats + adaptive MCSE O(B) = O(1)
#
# All three architectures use identical per-individual deterministic RNG (31-bit Lehmer LCG in IEEE-754 double)
# and identical Common Random Numbers (CRN) across strategies, guaranteeing < 1e-11 numerical equivalence.

# Helper: simulate one strategy on a vector of individuals (length m) over n.t cycles in time-stepped mode
# OR full-history mode. Here we keep clean, idiomatic vectorized R code.

compute_batch_probs <- function(state_vec, age_vec, frailty_vec, ses_vec, dur_s1_vec, relapse_vec, Trt, p) {
  m <- length(state_vec)
  # Pre-allocate transition probability matrix (m x 4)
  P <- matrix(0.0, nrow = m, ncol = 4L)

  # Age-dependent background mortality annual hazard
  r_HD <- p$r.HD0 * exp(p$age.beta * (age_vec - 50.0))

  idx_H  <- which(state_vec == 1L)
  idx_S1 <- which(state_vec == 2L)
  idx_S2 <- which(state_vec == 3L)
  idx_D  <- which(state_vec == 4L)

  if (length(idx_H) > 0L) {
    r_hs1 <- p$r.HS1 * frailty_vec[idx_H] * ses_vec[idx_H] * (1.0 + p$relapse.beta * relapse_vec[idx_H])
    r_hd  <- r_HD[idx_H]
    r_tot <- r_hs1 + r_hd
    p_exit <- 1.0 - exp(-r_tot * p$dt)
    p_hs1 <- p_exit * (r_hs1 / r_tot)
    p_hd  <- p_exit * (r_hd / r_tot)
    P[idx_H, 1L] <- 1.0 - p_exit
    P[idx_H, 2L] <- p_hs1
    P[idx_H, 4L] <- p_hd
  }

  if (length(idx_S1) > 0L) {
    dur_yrs <- dur_s1_vec[idx_S1] * p$dt
    r_s1h  <- p$r.S1H * exp(-p$dur.rec.beta * dur_yrs)
    hr     <- if (Trt == 1L) p$hr.Trt else 1.0
    r_s1s2 <- p$r.S1S2 * frailty_vec[idx_S1] * (1.0 + p$dur.prog.beta * dur_yrs) * hr
    r_s1d  <- p$rr.S1 * r_HD[idx_S1]
    r_tot  <- r_s1h + r_s1s2 + r_s1d
    p_exit <- 1.0 - exp(-r_tot * p$dt)
    P[idx_S1, 1L] <- p_exit * (r_s1h / r_tot)
    P[idx_S1, 2L] <- 1.0 - p_exit
    P[idx_S1, 3L] <- p_exit * (r_s1s2 / r_tot)
    P[idx_S1, 4L] <- p_exit * (r_s1d / r_tot)
  }

  if (length(idx_S2) > 0L) {
    r_s2d <- p$rr.S2 * r_HD[idx_S2]
    p_s2d <- 1.0 - exp(-r_s2d * p$dt)
    P[idx_S2, 3L] <- 1.0 - p_s2d
    P[idx_S2, 4L] <- p_s2d
  }

  if (length(idx_D) > 0L) {
    P[idx_D, 4L] <- 1.0
  }

  P
}

compute_batch_costs <- function(state_vec, relapse_vec, Trt, p) {
  c_vec <- numeric(length(state_vec))
  c_vec[state_vec == 1L] <- p$c.H * p$dt
  idx_s1 <- (state_vec == 2L)
  if (any(idx_s1)) {
    c_vec[idx_s1] <- (p$c.S1 + p$c.S1.relapse * relapse_vec[idx_s1] + if (Trt == 1L) p$c.Trt else 0.0) * p$dt
  }
  idx_s2 <- (state_vec == 3L)
  if (any(idx_s2)) {
    c_vec[idx_s2] <- (p$c.S2 + if (Trt == 1L) p$c.Trt else 0.0) * p$dt
  }
  c_vec
}

compute_batch_utils <- function(state_vec, dur_s1_vec, Trt, p) {
  u_vec <- numeric(length(state_vec))
  u_vec[state_vec == 1L] <- p$u.H * p$dt
  idx_s1 <- which(state_vec == 2L)
  if (length(idx_s1) > 0L) {
    dur_yrs <- dur_s1_vec[idx_s1] * p$dt
    if (Trt == 1L) {
      u_s1 <- pmax(p$u.S1.min.trt, p$u.Trt - p$u.dur.pen.trt * dur_yrs)
    } else {
      u_s1 <- pmax(p$u.S1.min.no_trt, p$u.S1 - p$u.dur.pen.no_trt * dur_yrs)
    }
    u_vec[idx_s1] <- u_s1 * p$dt
  }
  u_vec[state_vec == 3L] <- p$u.S2 * p$dt
  u_vec
}

sample_next_states_vec <- function(P, u_draws) {
  # Vectorized inverse-CDF categorical sampler on 4 states using uniform draws u_draws
  c1 <- P[, 1L]
  c2 <- c1 + P[, 2L]
  c3 <- c2 + P[, 3L]
  1L + (u_draws > c1) + (u_draws > c2) + (u_draws > c3)
}

init_batch_covariates <- function(ind_indices, seed, p) {
  m <- length(ind_indices)
  rng_cov <- init_ind_rng(ind_indices, seed = seed)

  # Age (clamped normal)
  d1 <- draw_normal_pair(rng_cov)
  age0 <- pmin(pmax(p$age.mean + p$age.sd * d1$z, p$age.min), p$age.max)

  # Frailty (log-normal)
  d2 <- draw_normal_pair(d1$state)
  frailty <- exp(p$frailty.sd * d2$z)

  # Socioeconomic quintile 1..5
  s <- lcg_step(d2$state)
  u_ses <- s / 2147483647.0
  quintile <- pmin(5L, floor(u_ses * 5.0) + 1L)
  ses_mult <- p$ses.mult[quintile]

  # Separate cycle RNG seeds for paired CRN across strategies
  rng_cycle <- init_ind_rng(ind_indices, seed = seed + 99991L)

  list(age0 = age0, frailty = frailty, quintile = quintile, ses_mult = ses_mult, rng_cycle = rng_cycle)
}

# ==============================================================================
# Architecture 1: R_vec_full (Classical DARTH-style full-history matrix storage)
# ==============================================================================
run_R_vec_full <- function(n.i, p = get_base_params(), seed = 1L, keep_trace = TRUE) {
  n.t <- p$n.t
  v.dwc <- 1.0 / ((1.0 + p$d.c) ^ ((0:n.t) * p$dt))
  v.dwe <- 1.0 / ((1.0 + p$d.e) ^ ((0:n.t) * p$dt))

  cov <- init_batch_covariates(seq_len(n.i), seed = seed, p = p)

  # Allocate full-history matrices for both strategies:
  # m.M (integer n.i x (n.t+1)), m.C (double), m.E (double), m.dur (integer), m.relapse (integer)
  sim_one_strategy <- function(Trt) {
    m.M       <- matrix(1L, nrow = n.i, ncol = n.t + 1L)
    m.C       <- matrix(0.0, nrow = n.i, ncol = n.t + 1L)
    m.E       <- matrix(0.0, nrow = n.i, ncol = n.t + 1L)
    m.dur     <- matrix(0L, nrow = n.i, ncol = n.t + 1L)
    m.relapse <- matrix(0L, nrow = n.i, ncol = n.t + 1L)

    rng <- cov$rng_cycle
    m.C[, 1L] <- compute_batch_costs(m.M[, 1L], m.relapse[, 1L], Trt, p)
    m.E[, 1L] <- compute_batch_utils(m.M[, 1L], m.dur[, 1L], Trt, p)

    for (t in seq_len(n.t)) {
      age_t <- cov$age0 + (t - 1L) * p$dt
      P <- compute_batch_probs(m.M[, t], age_t, cov$frailty, cov$ses_mult, m.dur[, t], m.relapse[, t], Trt, p)
      rng <- lcg_step(rng)
      u <- rng / 2147483647.0
      next_s <- sample_next_states_vec(P, u)

      m.M[, t + 1L] <- next_s
      # Update duration in S1 and relapse counter
      entered_s1 <- (m.M[, t] != 2L) & (next_s == 2L)
      stayed_s1  <- (m.M[, t] == 2L) & (next_s == 2L)
      m.dur[, t + 1L]     <- ifelse(stayed_s1, m.dur[, t] + 1L, ifelse(entered_s1, 1L, 0L))
      m.relapse[, t + 1L] <- m.relapse[, t] + as.integer(entered_s1)

      m.C[, t + 1L] <- compute_batch_costs(next_s, m.relapse[, t + 1L], Trt, p)
      m.E[, t + 1L] <- compute_batch_utils(next_s, m.dur[, t + 1L], Trt, p)
    }

    tc <- as.vector(m.C %*% v.dwc)
    te <- as.vector(m.E %*% v.dwe)

    tr <- NULL
    if (keep_trace) {
      tr <- matrix(0.0, nrow = n.t + 1L, ncol = 4L)
      for (s_id in 1:4) {
        tr[, s_id] <- colMeans(m.M == s_id)
      }
      colnames(tr) <- p$v.n
    }

    list(tc = tc, te = te, trace = tr)
  }

  res0 <- sim_one_strategy(0L)
  res1 <- sim_one_strategy(1L)

  dC <- res1$tc - res0$tc
  dE <- res1$te - res0$te
  inmb <- p$wtp * dE - dC

  # DCEA subgroup summary (quintiles 1..5)
  sub_df <- data.frame(
    quintile = 1:5,
    n = as.integer(tabulate(cov$quintile, nbins = 5L)),
    mean_dC = vapply(1:5, function(q) mean(dC[cov$quintile == q]), numeric(1)),
    mean_dE = vapply(1:5, function(q) mean(dE[cov$quintile == q]), numeric(1)),
    mean_inmb = vapply(1:5, function(q) mean(inmb[cov$quintile == q]), numeric(1)),
    mcse_inmb = vapply(1:5, function(q) {
      idx <- cov$quintile == q
      sd(inmb[idx]) / sqrt(sum(idx))
    }, numeric(1))
  )

  list(
    n_sim = n.i,
    tc_no_trt = mean(res0$tc), mcse_tc_no_trt = sd(res0$tc) / sqrt(n.i),
    tc_trt    = mean(res1$tc), mcse_tc_trt    = sd(res1$tc) / sqrt(n.i),
    te_no_trt = mean(res0$te), mcse_te_no_trt = sd(res0$te) / sqrt(n.i),
    te_trt    = mean(res1$te), mcse_te_trt    = sd(res1$te) / sqrt(n.i),
    delta_C   = mean(dC),      mcse_delta_C   = sd(dC) / sqrt(n.i),
    delta_E   = mean(dE),      mcse_delta_E   = sd(dE) / sqrt(n.i),
    icer      = mean(dC) / mean(dE),
    inmb      = mean(inmb),    mcse_inmb      = sd(inmb) / sqrt(n.i),
    trace_no_trt = res0$trace,
    trace_trt    = res1$trace,
    subgroups    = sub_df
  )
}

# ==============================================================================
# Architecture 2: R_vec_time_step (Vectorized across n.i, O(n.i) state vectors)
# ==============================================================================
run_R_vec_time_step <- function(n.i, p = get_base_params(), seed = 1L, keep_trace = TRUE) {
  n.t <- p$n.t
  v.dwc <- 1.0 / ((1.0 + p$d.c) ^ ((0:n.t) * p$dt))
  v.dwe <- 1.0 / ((1.0 + p$d.e) ^ ((0:n.t) * p$dt))

  cov <- init_batch_covariates(seq_len(n.i), seed = seed, p = p)

  sim_one_strategy <- function(Trt) {
    state   <- rep(1L, n.i)
    dur     <- integer(n.i)
    relapse <- integer(n.i)
    rng     <- cov$rng_cycle

    tc <- compute_batch_costs(state, relapse, Trt, p) * v.dwc[1L]
    te <- compute_batch_utils(state, dur, Trt, p) * v.dwe[1L]

    tr <- NULL
    if (keep_trace) {
      tr <- matrix(0.0, nrow = n.t + 1L, ncol = 4L)
      tr[1L, 1L] <- 1.0
      colnames(tr) <- p$v.n
    }

    for (t in seq_len(n.t)) {
      age_t <- cov$age0 + (t - 1L) * p$dt
      P <- compute_batch_probs(state, age_t, cov$frailty, cov$ses_mult, dur, relapse, Trt, p)
      rng <- lcg_step(rng)
      u <- rng / 2147483647.0
      next_s <- sample_next_states_vec(P, u)

      entered_s1 <- (state != 2L) & (next_s == 2L)
      stayed_s1  <- (state == 2L) & (next_s == 2L)
      dur     <- ifelse(stayed_s1, dur + 1L, ifelse(entered_s1, 1L, 0L))
      relapse <- relapse + as.integer(entered_s1)
      state   <- next_s

      tc <- tc + compute_batch_costs(state, relapse, Trt, p) * v.dwc[t + 1L]
      te <- te + compute_batch_utils(state, dur, Trt, p) * v.dwe[t + 1L]

      if (keep_trace) {
        tr[t + 1L, ] <- tabulate(state, nbins = 4L) / n.i
      }
    }

    list(tc = tc, te = te, trace = tr)
  }

  res0 <- sim_one_strategy(0L)
  res1 <- sim_one_strategy(1L)

  dC <- res1$tc - res0$tc
  dE <- res1$te - res0$te
  inmb <- p$wtp * dE - dC

  sub_df <- data.frame(
    quintile = 1:5,
    n = as.integer(tabulate(cov$quintile, nbins = 5L)),
    mean_dC = vapply(1:5, function(q) mean(dC[cov$quintile == q]), numeric(1)),
    mean_dE = vapply(1:5, function(q) mean(dE[cov$quintile == q]), numeric(1)),
    mean_inmb = vapply(1:5, function(q) mean(inmb[cov$quintile == q]), numeric(1)),
    mcse_inmb = vapply(1:5, function(q) {
      idx <- cov$quintile == q
      sd(inmb[idx]) / sqrt(sum(idx))
    }, numeric(1))
  )

  list(
    n_sim = n.i,
    tc_no_trt = mean(res0$tc), mcse_tc_no_trt = sd(res0$tc) / sqrt(n.i),
    tc_trt    = mean(res1$tc), mcse_tc_trt    = sd(res1$tc) / sqrt(n.i),
    te_no_trt = mean(res0$te), mcse_te_no_trt = sd(res0$te) / sqrt(n.i),
    te_trt    = mean(res1$te), mcse_te_trt    = sd(res1$te) / sqrt(n.i),
    delta_C   = mean(dC),      mcse_delta_C   = sd(dC) / sqrt(n.i),
    delta_E   = mean(dE),      mcse_delta_E   = sd(dE) / sqrt(n.i),
    icer      = mean(dC) / mean(dE),
    inmb      = mean(inmb),    mcse_inmb      = sd(inmb) / sqrt(n.i),
    trace_no_trt = res0$trace,
    trace_trt    = res1$trace,
    subgroups    = sub_df
  )
}

# ==============================================================================
# Architecture 3: R_stream_batched (Batched Data Streaming + Chan-Welford O(B))
# ==============================================================================
run_R_stream_batched <- function(n.i, batch_size = 2500L, p = get_base_params(), seed = 1L,
                                 keep_trace = TRUE, mcse_tol = NULL, n_min = 2500L) {
  n.t <- p$n.t
  v.dwc <- 1.0 / ((1.0 + p$d.c) ^ ((0:n.t) * p$dt))
  v.dwe <- 1.0 / ((1.0 + p$d.e) ^ ((0:n.t) * p$dt))

  # Global online Chan-Welford accumulators for 7 metrics
  metric_names <- c("tc_no_trt", "tc_trt", "te_no_trt", "te_trt", "delta_C", "delta_E", "inmb")
  cw_n    <- 0.0
  cw_mean <- setNames(numeric(7L), metric_names)
  cw_M2   <- setNames(numeric(7L), metric_names)

  # DCEA subgroup accumulators (5 quintiles x 3 metrics: dC, dE, inmb)
  sub_n    <- numeric(5L)
  sub_dC   <- numeric(5L)
  sub_dE   <- numeric(5L)
  sub_inmb <- numeric(5L)
  sub_M2_inmb <- numeric(5L)

  tr0_counts <- if (keep_trace) matrix(0.0, nrow = n.t + 1L, ncol = 4L) else NULL
  tr1_counts <- if (keep_trace) matrix(0.0, nrow = n.t + 1L, ncol = 4L) else NULL

  sim_batch_strategy <- function(cov, Trt, tr_counts) {
    m <- length(cov$age0)
    state   <- rep(1L, m)
    dur     <- integer(m)
    relapse <- integer(m)
    rng     <- cov$rng_cycle

    tc <- compute_batch_costs(state, relapse, Trt, p) * v.dwc[1L]
    te <- compute_batch_utils(state, dur, Trt, p) * v.dwe[1L]

    if (!is.null(tr_counts)) {
      tr_counts[1L, 1L] <- tr_counts[1L, 1L] + m
    }

    for (t in seq_len(n.t)) {
      age_t <- cov$age0 + (t - 1L) * p$dt
      P <- compute_batch_probs(state, age_t, cov$frailty, cov$ses_mult, dur, relapse, Trt, p)
      rng <- lcg_step(rng)
      u <- rng / 2147483647.0
      next_s <- sample_next_states_vec(P, u)

      entered_s1 <- (state != 2L) & (next_s == 2L)
      stayed_s1  <- (state == 2L) & (next_s == 2L)
      dur     <- ifelse(stayed_s1, dur + 1L, ifelse(entered_s1, 1L, 0L))
      relapse <- relapse + as.integer(entered_s1)
      state   <- next_s

      tc <- tc + compute_batch_costs(state, relapse, Trt, p) * v.dwc[t + 1L]
      te <- te + compute_batch_utils(state, dur, Trt, p) * v.dwe[t + 1L]

      if (!is.null(tr_counts)) {
        tr_counts[t + 1L, ] <- tr_counts[t + 1L, ] + tabulate(state, nbins = 4L)
      }
    }

    list(tc = tc, te = te, tr_counts = tr_counts)
  }

  idx_start <- 1L
  while (idx_start <= n.i) {
    idx_end <- min(n.i, idx_start + batch_size - 1L)
    ind_idx <- idx_start:idx_end
    m <- length(ind_idx)

    cov <- init_batch_covariates(ind_idx, seed = seed, p = p)
    b0 <- sim_batch_strategy(cov, 0L, tr0_counts)
    tr0_counts <- b0$tr_counts
    b1 <- sim_batch_strategy(cov, 1L, tr1_counts)
    tr1_counts <- b1$tr_counts

    dC <- b1$tc - b0$tc
    dE <- b1$te - b0$te
    inmb <- p$wtp * dE - dC

    batch_vals <- cbind(b0$tc, b1$tc, b0$te, b1$te, dC, dE, inmb)
    b_means <- colMeans(batch_vals)
    # Sum of squared deviations within batch (exact without sweep overhead)
    b_M2 <- colSums((batch_vals - rep(b_means, each = m))^2)

    if (cw_n == 0.0) {
      cw_n    <- as.numeric(m)
      cw_mean <- setNames(b_means, metric_names)
      cw_M2   <- setNames(b_M2, metric_names)
    } else {
      n_new <- cw_n + m
      delta <- b_means - cw_mean
      cw_mean <- cw_mean + delta * (m / n_new)
      cw_M2   <- cw_M2 + b_M2 + (delta * delta) * (cw_n * m / n_new)
      cw_n    <- n_new
    }

    # Update DCEA quintile accumulators via Chan-Welford
    for (q in 1:5) {
      q_idx <- which(cov$quintile == q)
      nq <- length(q_idx)
      if (nq > 0L) {
        mq_dC   <- mean(dC[q_idx])
        mq_dE   <- mean(dE[q_idx])
        mq_inmb <- mean(inmb[q_idx])
        m2q_inmb <- sum((inmb[q_idx] - mq_inmb)^2)
        if (sub_n[q] == 0.0) {
          sub_n[q] <- nq
          sub_dC[q] <- mq_dC
          sub_dE[q] <- mq_dE
          sub_inmb[q] <- mq_inmb
          sub_M2_inmb[q] <- m2q_inmb
        } else {
          n_old <- sub_n[q]
          n_tot <- n_old + nq
          w <- nq / n_tot
          sub_dC[q] <- sub_dC[q] + (mq_dC - sub_dC[q]) * w
          sub_dE[q] <- sub_dE[q] + (mq_dE - sub_dE[q]) * w
          delta_q <- mq_inmb - sub_inmb[q]
          sub_inmb[q] <- sub_inmb[q] + delta_q * w
          sub_M2_inmb[q] <- sub_M2_inmb[q] + m2q_inmb + (delta_q * delta_q) * (n_old * nq / n_tot)
          sub_n[q] <- n_tot
        }
      }
    }

    # Adaptive online stopping check
    if (!is.null(mcse_tol) && cw_n >= n_min) {
      curr_mcse_inmb <- sqrt((cw_M2["inmb"] / (cw_n - 1.0)) / cw_n)
      if (curr_mcse_inmb <= mcse_tol) {
        break
      }
    }

    idx_start <- idx_end + 1L
  }

  mcse <- sqrt((cw_M2 / (cw_n - 1.0)) / cw_n)

  if (keep_trace) {
    tr0 <- tr0_counts / cw_n
    tr1 <- tr1_counts / cw_n
    colnames(tr0) <- p$v.n
    colnames(tr1) <- p$v.n
  } else {
    tr0 <- NULL
    tr1 <- NULL
  }

  sub_df <- data.frame(
    quintile = 1:5,
    n = as.integer(sub_n),
    mean_dC = sub_dC,
    mean_dE = sub_dE,
    mean_inmb = sub_inmb,
    mcse_inmb = sqrt((sub_M2_inmb / pmax(1.0, sub_n - 1.0)) / pmax(1.0, sub_n))
  )

  list(
    n_sim = as.integer(cw_n),
    tc_no_trt = unname(cw_mean["tc_no_trt"]), mcse_tc_no_trt = unname(mcse["tc_no_trt"]),
    tc_trt    = unname(cw_mean["tc_trt"]),    mcse_tc_trt    = unname(mcse["tc_trt"]),
    te_no_trt = unname(cw_mean["te_no_trt"]), mcse_te_no_trt = unname(mcse["te_no_trt"]),
    te_trt    = unname(cw_mean["te_trt"]),    mcse_te_trt    = unname(mcse["te_trt"]),
    delta_C   = unname(cw_mean["delta_C"]),   mcse_delta_C   = unname(mcse["delta_C"]),
    delta_E   = unname(cw_mean["delta_E"]),   mcse_delta_E   = unname(mcse["delta_E"]),
    icer      = unname(cw_mean["delta_C"] / cw_mean["delta_E"]),
    inmb      = unname(cw_mean["inmb"]),      mcse_inmb      = unname(mcse["inmb"]),
    trace_no_trt = tr0,
    trace_trt    = tr1,
    subgroups    = sub_df
  )
}
