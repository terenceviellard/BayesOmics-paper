# Multivariate data: univariate vs multivariate analysis with BayesOmics.
# (formerly E18b)
#
# d correlated analytes at positions 0..d-1. Covariance = SE kernel (signal
# variance 1, length scale 2) + noise variance 0.1, N replicates per group, same
# covariance in both groups. Group 1 has mean 0, group 2 has mean 1 on every
# analyte. Both analyses use the same data, one kernel (or variance) per group,
# REML and a flat prior on the mean:
#   multi : SE kernel + noise fitted by group (3 random starts), joint posterior.
#   uni   : one closed-form variance per analyte and group, diagonal covariance.
#
# Output: results/multi_vs_uni.csv (one row per d, N, method).
#
# Usage:  Rscript experiments/multi_vs_uni.R              # 500 replicates
#         Rscript experiments/multi_vs_uni.R 2            # quick check, 2 replicates
# The number of parallel workers is read from the WORKERS variable (default 4).

suppressPackageStartupMessages({
  library(BayesOmics)
  library(keRnel)
})
source(file.path("R", "seeding.R"))
source(file.path("R", "multivariate.R"))

# ---- Configuration ----------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args)) as.integer(args[1]) else 500L
n_workers <- as.integer(Sys.getenv("WORKERS", "4"))
d_grid <- c(4, 16, 64)
n_grid <- c(5, 20, 50, 100)
# a quick check never overwrites the results of the full run
out_file <- if (n_rep == 500L) file.path("results", "multi_vs_uni.csv") else tempfile(fileext = ".csv")

# ---- One replicate ----------------------------------------------------------
uni_analysis <- function(sim, d) {
  su <- data.frame(Feature = paste0("p", sim$Input), Group = sim$Group, Sample = sim$Sample, Output = sim$Output)
  post <- suppressWarnings(suppressMessages(
    posterior_mean(su, kern = NULL, pooled = FALSE, reml = TRUE, lambda_0 = 1e-10)))
  g <- vapply(paste0("p", 0:(d - 1)), function(f) {
    p <- post[[f]]
    c(unname(p$groups[["1"]]$muk), unname(p$groups[["2"]]$muk),
      unname(diag(get_sigmak(p$groups[["1"]], p$kernels))),
      unname(diag(get_sigmak(p$groups[["2"]], p$kernels))))
  }, numeric(4))
  metrics(g[1, ], g[2, ], diag(g[3, ], nrow = d), diag(g[4, ], nrow = d))
}

one_replicate <- function(rep_id, d, N) {
  with_seed(seed_for("E18b", d, N, rep_id), function() {
    sim <- simulate_blocks(d, N)
    na_row <- data.frame(post_mean = NA_real_, rmse = NA_real_, ci_width = NA_real_,
                         covered = NA_real_, ovl = NA_real_, wass = NA_real_)
    safe <- function(f) tryCatch(f(sim, d), error = function(e) na_row)
    rbind(cbind(method = "multivariate", safe(multi_analysis)),
          cbind(method = "univariate",   safe(uni_analysis)))
  })
}

# ---- Run, aggregate on the fly, write ---------------------------------------
aggregate_cell <- function(raw, d, N) {
  do.call(rbind, lapply(split(raw, raw$method), function(x) {
    ok <- x[!is.na(x$post_mean), ]
    data.frame(
      d = d, N = N, method = x$method[1],
      post_mean = mean(ok$post_mean), post_mean_sd = stats::sd(ok$post_mean),
      ovl = mean(ok$ovl), ovl_sd = stats::sd(ok$ovl),
      wass = mean(ok$wass), wass_sd = stats::sd(ok$wass),
      ci_width = mean(ok$ci_width), ci_width_sd = stats::sd(ok$ci_width),
      cic95 = 100 * mean(ok$covered), cic95_sd = 100 * stats::sd(ok$covered),  # sd of the 0/1 indicator
      rmse = sqrt(mean(ok$rmse^2)), rmse_sd = stats::sd(ok$rmse),  # sd of the per-dataset RMSE
      n_rep = nrow(x), n_failed = nrow(x) - nrow(ok))
  }))
}

cl <- parallel::makeCluster(n_workers)
parallel::clusterExport(cl, c("sig_var", "ell", "noise", "shift", "seed_for", "with_seed", "simulate_blocks",
                              "fit_multi", "metrics", "multi_analysis", "uni_analysis", "one_replicate"))
invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages({ library(BayesOmics); library(keRnel) })))

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
cells <- expand.grid(N = n_grid, d = d_grid)
done <- NULL
for (i in seq_len(nrow(cells))) {
  d <- cells$d[i]; N <- cells$N[i]
  raw <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(n_rep), one_replicate, d = d, N = N))
  done <- rbind(done, aggregate_cell(raw, d, N))
  utils::write.csv(done, out_file, row.names = FALSE)  # written after each cell
  message(sprintf("[multi_vs_uni] d = %d, N = %d done (%d / %d)", d, N, i, nrow(cells)))
}
parallel::stopCluster(cl)
message("[multi_vs_uni] Done -> ", out_file)
