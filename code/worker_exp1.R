# worker_exp1.R (portable for Linux/Windows)
args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
code_dir <- if (length(file_arg) > 0L) normalizePath(dirname(file_arg[1])) else normalizePath("code")
root_dir <- normalizePath(file.path(code_dir, ".."))
res_dir  <- file.path(root_dir, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

source(file.path(code_dir, "model_params.R"))
source(file.path(code_dir, "microsim_r_architectures.R"))
Rcpp::sourceCpp(file.path(code_dir, "microsim_rcpp.cpp"), cacheDir = file.path(code_dir, "rcpp_cache"))

p <- get_base_params()
n_i <- 20000L
seed <- 42L

r_full   <- run_R_vec_full(n_i, p, seed = seed, keep_trace = TRUE)
r_ts     <- run_R_vec_time_step(n_i, p, seed = seed, keep_trace = TRUE)
r_stream <- run_R_stream_batched(n_i, batch_size = 2500L, p = p, seed = seed, keep_trace = TRUE)
c_full   <- run_rcpp_full(n_i, p, seed = seed, keep_trace = TRUE)
c_stream <- run_rcpp_stream(n_i, p, seed = seed, keep_trace = TRUE)

extract_row <- function(name, obj, ref_obj) {
  data.frame(
    architecture = name,
    n_i = obj$n_sim,
    n_t = p$n.t,
    tc_no_trt = obj$tc_no_trt,
    tc_trt = obj$tc_trt,
    te_no_trt = obj$te_no_trt,
    te_trt = obj$te_trt,
    delta_C = obj$delta_C,
    mcse_delta_C = obj$mcse_delta_C,
    delta_E = obj$delta_E,
    mcse_delta_E = obj$mcse_delta_E,
    icer = obj$icer,
    inmb = obj$inmb,
    mcse_inmb = obj$mcse_inmb,
    abs_diff_dC_vs_ref = abs(obj$delta_C - ref_obj$delta_C),
    abs_diff_dE_vs_ref = abs(obj$delta_E - ref_obj$delta_E),
    abs_diff_inmb_vs_ref = abs(obj$inmb - ref_obj$inmb),
    abs_diff_mcse_vs_ref = abs(obj$mcse_inmb - ref_obj$mcse_inmb),
    max_trace_diff_vs_ref = max(abs(obj$trace_trt - ref_obj$trace_trt), abs(obj$trace_no_trt - ref_obj$trace_no_trt)),
    max_subgroup_inmb_diff_vs_ref = max(abs(obj$subgroups$mean_inmb - ref_obj$subgroups$mean_inmb)),
    stringsAsFactors = FALSE
  )
}

df <- rbind(
  extract_row("R_vec_full", r_full, r_full),
  extract_row("R_vec_time_step", r_ts, r_full),
  extract_row("R_stream_batched", r_stream, r_full),
  extract_row("Rcpp_full", c_full, c_full),
  extract_row("Rcpp_stream", c_stream, c_full)
)

write.csv(df, file.path(res_dir, "exp1_verification.csv"), row.names = FALSE)
write.csv(r_stream$subgroups, file.path(res_dir, "exp1_dcea_subgroups_R.csv"), row.names = FALSE)
write.csv(c_stream$subgroups, file.path(res_dir, "exp1_dcea_subgroups_Rcpp.csv"), row.names = FALSE)

# RNG independence audit across 20,000 consecutive individuals
rng_s <- init_ind_rng(seq_len(n_i), seed = seed)
u_audit <- lcg_step(rng_s) / 2147483647.0
lag1_r <- cor(u_audit[-n_i], u_audit[-1L])
ks_p <- suppressWarnings(ks.test(u_audit, "punif")$p.value)
rng_audit_df <- data.frame(
  n_individuals = n_i,
  any_na = anyNA(rng_s) || anyNA(u_audit),
  lag1_autocorrelation = lag1_r,
  ks_uniform_pvalue = ks_p,
  stringsAsFactors = FALSE
)
write.csv(rng_audit_df, file.path(res_dir, "exp1_rng_audit.csv"), row.names = FALSE)
cat(sprintf("Saved exp1_verification.csv | RNG lag-1 r = %.6f (KS p = %.4f)\n", lag1_r, ks_p))
print(df[, c("architecture", "delta_C", "delta_E", "icer", "inmb", "mcse_inmb", "abs_diff_inmb_vs_ref", "max_trace_diff_vs_ref")])
