# worker_single.R (portable; tracks GC triggers and max R heap Vcells alongside timing)
full_args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", full_args[grep("^--file=", full_args)])
code_dir <- if (length(file_arg) > 0L) normalizePath(dirname(file_arg[1])) else normalizePath("code")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L) stop("Usage: worker_single.R <arch> <n_i> <n_t> <batch_size> [keep_trace]")

arch       <- args[1]
n_i        <- as.integer(args[2])
n_t        <- as.integer(args[3])
batch_size <- as.integer(args[4])
keep_trace <- if (length(args) >= 5L) as.logical(args[5]) else TRUE

source(file.path(code_dir, "model_params.R"))
if (startsWith(arch, "R_")) {
  source(file.path(code_dir, "microsim_r_architectures.R"))
} else {
  Rcpp::sourceCpp(file.path(code_dir, "microsim_rcpp.cpp"), cacheDir = file.path(code_dir, "rcpp_cache"))
}

p <- get_base_params()
p$n.t <- n_t

# Reset R heap high-water marks and count gc triggers during simulation
gc(reset = TRUE, full = TRUE)
gc_trig0 <- sum(gc.time())
t0 <- proc.time()[["elapsed"]]
res <- switch(
  arch,
  "R_vec_full"       = run_R_vec_full(n_i, p = p, seed = 42L, keep_trace = keep_trace),
  "R_vec_time_step"  = run_R_vec_time_step(n_i, p = p, seed = 42L, keep_trace = keep_trace),
  "R_stream_batched" = run_R_stream_batched(n_i, batch_size = batch_size, p = p, seed = 42L, keep_trace = keep_trace),
  "Rcpp_full"        = run_rcpp_full(n_i, params = p, seed = 42L, keep_trace = keep_trace),
  "Rcpp_stream"      = run_rcpp_stream(n_i, params = p, seed = 42L, keep_trace = keep_trace),
  stop("Unknown arch: ", arch)
)
t1 <- proc.time()[["elapsed"]]
gc_stats <- gc(full = FALSE)
gc_trig1 <- sum(gc.time())
ncells_max_mb <- gc_stats[1L, 6L]
vcells_max_mb <- gc_stats[2L, 6L]
gc_time_sec   <- max(0.0, gc_trig1 - gc_trig0)

cat(sprintf(
  "RESULT|arch=%s|n_i=%d|n_t=%d|B=%d|sim_sec=%.6f|inmb=%.4f|mcse=%.4f|icer=%.2f|ncells_max_mb=%.2f|vcells_max_mb=%.2f|gc_sec=%.4f\n",
  arch, res$n_sim, n_t, batch_size, t1 - t0, res$inmb, res$mcse_inmb, res$icer,
  ncells_max_mb, vcells_max_mb, gc_time_sec
))
