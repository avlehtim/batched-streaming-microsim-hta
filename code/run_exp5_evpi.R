# run_exp5_evpi.R: Fixed cohorts, Adaptive Pareto Frontier, and Two-Stage Stein Estimator
full_args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", full_args[grep("^--file=", full_args)])
code_dir <- if (length(file_arg) > 0L) normalizePath(dirname(file_arg[1])) else normalizePath("code")
root_dir <- normalizePath(file.path(code_dir, ".."))
res_dir  <- file.path(root_dir, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

source(file.path(code_dir, "model_params.R"))
Rcpp::sourceCpp(file.path(code_dir, "microsim_rcpp.cpp"), cacheDir = file.path(code_dir, "rcpp_cache"))

n_psa <- 1000L
psa_tbl <- generate_psa_params(n_psa, seed = 202612L)
base_p  <- get_base_params()
n_workers <- max(1L, min(16L, parallel::detectCores(logical = TRUE)))
cat(sprintf("Exp 5 using %d parallel workers\n", n_workers))

cl <- if (.Platform$OS.type == "unix") {
  parallel::makeForkCluster(n_workers)
} else {
  c0 <- parallel::makeCluster(n_workers)
  parallel::clusterExport(c0, c("code_dir"), envir = environment())
  parallel::clusterEvalQ(c0, {
    source(file.path(code_dir, "model_params.R"))
    Rcpp::sourceCpp(file.path(code_dir, "microsim_rcpp.cpp"), cacheDir = file.path(code_dir, "rcpp_cache"))
    NULL
  })
  c0
}
on.exit(parallel::stopCluster(cl), add = TRUE)

worker_psa_draw <- function(k, method, n_i, mcse_tol, n_min, check_every, z_boundary, mcse_tight, mcse_guard, base_p, psa_tbl) {
  pk <- base_p
  row <- psa_tbl[k, ]
  pk$hr.Trt <- row$hr.Trt
  pk$r.HS1  <- row$r.HS1
  pk$r.S1H  <- row$r.S1H
  pk$r.S1S2 <- row$r.S1S2
  pk$u.Trt  <- row$u.Trt
  pk$u.S1   <- row$u.S1
  pk$u.S2   <- row$u.S2
  pk$c.Trt  <- row$c.Trt
  pk$c.S2   <- row$c.S2
  pk$rr.S1  <- row$rr.S1
  pk$rr.S2  <- row$rr.S2

  res <- if (method == "stein") {
    run_rcpp_stein(n_pilot = n_min, n_max = n_i, mcse_tol = mcse_tol, params = pk, seed = k, keep_trace = FALSE)
  } else {
    run_rcpp_stream(
      n_i = n_i, params = pk, seed = k, keep_trace = FALSE,
      mcse_tol = mcse_tol, n_min = n_min, check_every = check_every,
      z_boundary = z_boundary, mcse_tight = mcse_tight, mcse_guard = mcse_guard
    )
  }
  q_mcse <- res$subgroups$mcse_inmb
  c(
    psa_id = k,
    n_sim = res$n_sim,
    dC = res$delta_C,
    dE = res$delta_E,
    inmb = res$inmb,
    mcse_inmb = res$mcse_inmb,
    mcse_dC = res$mcse_delta_C,
    mcse_dE = res$mcse_delta_E,
    q1_mcse = q_mcse[1],
    q5_mcse = q_mcse[5],
    worst_q_mcse = max(q_mcse)
  )
}

eval_psa_setting <- function(st) {
  t0 <- proc.time()[["elapsed"]]
  out <- parallel::parLapply(
    cl, seq_len(n_psa), worker_psa_draw,
    method = st$method, n_i = st$n_i, mcse_tol = st$mcse_tol,
    n_min = st$n_min, check_every = st$check_every,
    z_boundary = st$z, mcse_tight = st$tight, mcse_guard = st$guard,
    base_p = base_p, psa_tbl = psa_tbl
  )
  t1 <- proc.time()[["elapsed"]]
  df <- as.data.frame(do.call(rbind, out))
  df$setting <- st$label
  list(df = df, elapsed_sec = t1 - t0)
}

settings <- list(
  list(label = "Fixed_100",             method = "stream", n_i = 100L,    mcse_tol = -1,    n_min = 100L,  check_every = 100L,  z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_250",             method = "stream", n_i = 250L,    mcse_tol = -1,    n_min = 250L,  check_every = 250L,  z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_500",             method = "stream", n_i = 500L,    mcse_tol = -1,    n_min = 500L,  check_every = 500L,  z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_1000",            method = "stream", n_i = 1000L,   mcse_tol = -1,    n_min = 1000L, check_every = 1000L, z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_2500",            method = "stream", n_i = 2500L,   mcse_tol = -1,    n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_5000",            method = "stream", n_i = 5000L,   mcse_tol = -1,    n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_10000",           method = "stream", n_i = 10000L,  mcse_tol = -1,    n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_25000",           method = "stream", n_i = 25000L,  mcse_tol = -1,    n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_50000",           method = "stream", n_i = 50000L,  mcse_tol = -1,    n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1),
  list(label = "Fixed_100000",          method = "stream", n_i = 100000L, mcse_tol = -1,    n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1),
  list(label = "Adapt_Boundary_Fast",   method = "stream", n_i = 50000L,  mcse_tol = -1,    n_min = 1000L, check_every = 1000L, z = 3.0, tight = 500.0, guard = 3000.0),
  list(label = "Adapt_Boundary_Mid",    method = "stream", n_i = 100000L, mcse_tol = -1,    n_min = 1000L, check_every = 1000L, z = 3.5, tight = 400.0, guard = 2500.0),
  list(label = "Adapt_Boundary_Strict", method = "stream", n_i = 100000L, mcse_tol = -1,    n_min = 2500L, check_every = 2500L, z = 4.0, tight = 300.0, guard = 1200.0),
  list(label = "Adapt_Tol450",          method = "stream", n_i = 100000L, mcse_tol = 450.0, n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1),
  list(label = "Stein_Tol450",          method = "stein",  n_i = 100000L, mcse_tol = 450.0, n_min = 2500L, check_every = 2500L, z = -1,  tight = -1,    guard = -1)
)

cache_dir <- file.path(res_dir, "exp5_cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

all_draws <- list()
summary_rows <- list()
curve_rows <- list()
anova_rows <- list()
wtp_grid <- seq(20000, 80000, by = 5000)

for (st in settings) {
  rds_path <- file.path(cache_dir, paste0(st$label, ".rds"))
  if (file.exists(rds_path)) {
    cat(sprintf("Loading cached Exp5 %s...\n", st$label))
    res <- readRDS(rds_path)
  } else {
    cat(sprintf("Running Exp5 %s (method=%s, n_i=%d)...\n", st$label, st$method, st$n_i))
    res <- eval_psa_setting(st)
    saveRDS(res, rds_path)
  }
  df <- res$df
  df$elapsed_sec <- res$elapsed_sec
  all_draws[[st$label]] <- df

  inmb50 <- 50000.0 * df$dE - df$dC
  evpi50 <- mean(pmax(0.0, inmb50)) - max(0.0, mean(inmb50))
  pce50  <- mean(inmb50 > 0.0)

  var_obs <- var(inmb50)
  var_mc_mean <- mean(df$mcse_inmb^2)
  var_theta_hat <- max(0.0, var_obs - var_mc_mean)
  mc_share_pct <- 100.0 * var_mc_mean / var_obs

  anova_rows[[st$label]] <- data.frame(
    setting = st$label,
    design_type = ifelse(startsWith(st$label, "Fixed"), "fixed", "adaptive"),
    mean_n_sim = mean(df$n_sim),
    var_observed_total = var_obs,
    var_first_order_mc = var_mc_mean,
    var_second_order_theta_hat = var_theta_hat,
    sd_second_order_theta_hat = sqrt(var_theta_hat),
    mc_variance_share_pct = mc_share_pct,
    stringsAsFactors = FALSE
  )

  summary_rows[[st$label]] <- data.frame(
    setting = st$label,
    mean_n_sim = mean(df$n_sim),
    min_n_sim  = min(df$n_sim),
    max_n_sim  = max(df$n_sim),
    total_ind_millions = sum(df$n_sim) / 1e6,
    elapsed_sec = res$elapsed_sec,
    mean_dC = mean(df$dC),
    mean_dE = mean(df$dE),
    mean_inmb_50k = mean(inmb50),
    psa_sd_inmb_50k = sd(inmb50),
    mean_mcse_inmb_50k = mean(df$mcse_inmb),
    max_mcse_inmb_50k = max(df$mcse_inmb),
    mean_worst_quintile_mcse = mean(df$worst_q_mcse),
    p_ce_50k = pce50,
    evpi_50k = evpi50,
    stringsAsFactors = FALSE
  )

  for (w in wtp_grid) {
    inmb_w <- w * df$dE - df$dC
    evpi_w <- mean(pmax(0.0, inmb_w)) - max(0.0, mean(inmb_w))
    pce_w  <- mean(inmb_w > 0.0)
    curve_rows[[paste(st$label, w, sep = "_")]] <- data.frame(
      setting = st$label,
      wtp = w,
      mean_inmb = mean(inmb_w),
      p_ce = pce_w,
      evpi = evpi_w,
      stringsAsFactors = FALSE
    )
  }
}

sum_df   <- do.call(rbind, summary_rows)
curve_df <- do.call(rbind, curve_rows)
draws_df <- do.call(rbind, all_draws)
anova_df <- do.call(rbind, anova_rows)

ref_evpi50 <- sum_df$evpi_50k[sum_df$setting == "Fixed_100000"]
ref_inmb50 <- sum_df$mean_inmb_50k[sum_df$setting == "Fixed_100000"]
ref_pce50  <- sum_df$p_ce_50k[sum_df$setting == "Fixed_100000"]
ref_time   <- sum_df$elapsed_sec[sum_df$setting == "Fixed_100000"]

sum_df$evpi_bias_abs <- sum_df$evpi_50k - ref_evpi50
sum_df$evpi_bias_pct <- 100.0 * (sum_df$evpi_50k - ref_evpi50) / ref_evpi50
sum_df$inmb_diff_vs_ref <- sum_df$mean_inmb_50k - ref_inmb50
sum_df$p_ce_diff_pp <- 100.0 * (sum_df$p_ce_50k - ref_pce50)
sum_df$speedup_vs_ref <- ref_time / sum_df$elapsed_sec

write.csv(sum_df, file.path(res_dir, "exp5_evpi_bias.csv"), row.names = FALSE)
write.csv(curve_df, file.path(res_dir, "exp5_evpi_curve.csv"), row.names = FALSE)
write.csv(draws_df, file.path(res_dir, "exp5_all_draws.csv"), row.names = FALSE)
write.csv(anova_df, file.path(res_dir, "exp5_anova_decomposition.csv"), row.names = FALSE)

cat("\n=== EXP 5 SUMMARY ===\n")
print(sum_df[, c("setting", "mean_n_sim", "elapsed_sec", "mean_inmb_50k", "mean_mcse_inmb_50k", "max_mcse_inmb_50k", "p_ce_50k", "evpi_50k", "evpi_bias_pct", "speedup_vs_ref")])
