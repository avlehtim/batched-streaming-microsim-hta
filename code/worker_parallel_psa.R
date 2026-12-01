# worker_parallel_psa.R (supports all 5 architectures including Rcpp_full; reports VmHWM & smaps_rollup Pss)
full_args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", full_args[grep("^--file=", full_args)])
code_dir <- if (length(file_arg) > 0L) normalizePath(dirname(file_arg[1])) else normalizePath("code")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6L) stop("Usage: worker_parallel_psa.R <arch> <n_workers> <n_psa> <n_i> <n_t> <batch_size>")

arch       <- args[1]
n_workers  <- as.integer(args[2])
n_psa      <- as.integer(args[3])
n_i        <- as.integer(args[4])
n_t        <- as.integer(args[5])
batch_size <- as.integer(args[6])

read_self_proc_kb <- function(path, key) {
  if (!file.exists(path)) return(NA_real_)
  lines <- readLines(path, warn = FALSE)
  hit <- grep(paste0("^", key, ":"), lines, value = TRUE)
  if (length(hit) == 0L) return(NA_real_)
  kb <- as.numeric(sub(paste0(".*", key, ":\\s*([0-9]+).*"), "\\1", hit[1]))
  kb / 1024.0
}

read_self_vmhwm_mib <- function() read_self_proc_kb("/proc/self/status", "VmHWM")
read_self_pss_mib   <- function() read_self_proc_kb("/proc/self/smaps_rollup", "Pss")

# Load scripts / compiled Rcpp ONCE in parent process BEFORE forking workers
source(file.path(code_dir, "model_params.R"))
if (startsWith(arch, "R_")) {
  source(file.path(code_dir, "microsim_r_architectures.R"))
} else {
  Rcpp::sourceCpp(file.path(code_dir, "microsim_rcpp.cpp"), cacheDir = file.path(code_dir, "rcpp_cache"))
}

psa_tbl <- generate_psa_params(max(n_psa, 1000L), seed = 202612L)[seq_len(n_psa), ]
base_p  <- get_base_params()
base_p$n.t <- n_t

run_one_psa <- function(k, arch, n_i, batch_size, base_p, psa_row) {
  pk <- base_p
  pk$hr.Trt <- psa_row$hr.Trt
  pk$r.HS1  <- psa_row$r.HS1
  pk$r.S1H  <- psa_row$r.S1H
  pk$r.S1S2 <- psa_row$r.S1S2
  pk$u.Trt  <- psa_row$u.Trt
  pk$u.S1   <- psa_row$u.S1
  pk$u.S2   <- psa_row$u.S2
  pk$c.Trt  <- psa_row$c.Trt
  pk$c.S2   <- psa_row$c.S2
  pk$rr.S1  <- psa_row$rr.S1
  pk$rr.S2  <- psa_row$rr.S2

  res <- switch(
    arch,
    "R_vec_full"       = run_R_vec_full(n_i, p = pk, seed = k, keep_trace = FALSE),
    "R_vec_time_step"  = run_R_vec_time_step(n_i, p = pk, seed = k, keep_trace = FALSE),
    "R_stream_batched" = run_R_stream_batched(n_i, batch_size = batch_size, p = pk, seed = k, keep_trace = FALSE),
    "Rcpp_full"        = run_rcpp_full(n_i, params = pk, seed = k, keep_trace = FALSE),
    "Rcpp_stream"      = run_rcpp_stream(n_i, params = pk, seed = k, keep_trace = FALSE),
    stop("Unsupported arch in parallel PSA: ", arch)
  )
  c(inmb = res$inmb, dC = res$delta_C, dE = res$delta_E, mcse = res$mcse_inmb)
}

if (n_workers == 1L) {
  t0 <- proc.time()[["elapsed"]]
  out_list <- lapply(seq_len(n_psa), function(k) {
    run_one_psa(k, arch, n_i, batch_size, base_p, psa_tbl[k, ])
  })
  t1 <- proc.time()[["elapsed"]]
  agg_hwm_mib <- read_self_vmhwm_mib()
  end_pss_mib <- read_self_pss_mib()
} else {
  cl <- if (.Platform$OS.type == "unix") {
    parallel::makeForkCluster(n_workers)
  } else {
    c0 <- parallel::makeCluster(n_workers)
    parallel::clusterExport(c0, c("arch", "code_dir", "run_one_psa", "read_self_proc_kb", "read_self_vmhwm_mib", "read_self_pss_mib"), envir = environment())
    parallel::clusterEvalQ(c0, {
      source(file.path(code_dir, "model_params.R"))
      if (startsWith(arch, "R_")) {
        source(file.path(code_dir, "microsim_r_architectures.R"))
      } else {
        Rcpp::sourceCpp(file.path(code_dir, "microsim_rcpp.cpp"), cacheDir = file.path(code_dir, "rcpp_cache"))
      }
      NULL
    })
    c0
  }
  on.exit(parallel::stopCluster(cl), add = TRUE)

  t0 <- proc.time()[["elapsed"]]
  out_list <- parallel::parLapply(cl, seq_len(n_psa), function(k) {
    run_one_psa(k, arch, n_i, batch_size, base_p, psa_tbl[k, ])
  })
  t1 <- proc.time()[["elapsed"]]

  worker_hwms <- unlist(parallel::clusterCall(cl, read_self_vmhwm_mib))
  parent_hwm  <- read_self_vmhwm_mib()
  agg_hwm_mib <- if (all(!is.na(worker_hwms)) && !is.na(parent_hwm)) sum(worker_hwms) + parent_hwm else NA_real_

  worker_pss <- unlist(parallel::clusterCall(cl, read_self_pss_mib))
  parent_pss <- read_self_pss_mib()
  end_pss_mib <- if (all(!is.na(worker_pss)) && !is.na(parent_pss)) sum(worker_pss) + parent_pss else NA_real_
}

mat <- do.call(rbind, out_list)
cat(sprintf(
  "PSA_RESULT|arch=%s|workers=%d|n_psa=%d|n_i=%d|n_t=%d|B=%d|psa_sec=%.6f|mean_inmb=%.2f|mean_mcse=%.2f|agg_hwm_mib=%.2f|end_pss_mib=%.2f\n",
  arch, n_workers, n_psa, n_i, n_t, batch_size, t1 - t0, mean(mat[, "inmb"]), mean(mat[, "mcse"]), agg_hwm_mib, end_pss_mib
))
