# Multivariate analysis: ProteoBayes vs BayesOmics on the same simulated datasets.
# (formerly E18b / E18b_pb)
#
# Simulation: see R/multivariate.R, with N replicates per group.
#   BayesOmics  : SE kernel + noise fitted by group (3 random starts), REML,
#                 lambda_0 = 1e-10, joint Gaussian posterior.
#   ProteoBayes : multivariate model, nu_0 = P, Sigma_0 = I, lambda_0 = 1e-10,
#                 joint Student posterior.
# The datasets are those of experiments/multi_vs_uni.R (same seeds).
#
# Output: results/proteobayes_multi.csv (one row per P, N, method).
#
# Usage:  Rscript experiments/proteobayes_multi.R         # 500 replicates
#         Rscript experiments/proteobayes_multi.R 2       # quick check, 2 replicates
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
d_grid <- c(4, 16, 32, 64)
n_grid <- c(5, 50, 100)
# a quick check never overwrites the results of the full run
out_file <- if (n_rep == 500L) file.path("results", "proteobayes_multi.csv") else tempfile(fileext = ".csv")

# ---- ProteoBayes ------------------------------------------------------------
# 95% quantile of delta' W^-1 delta for the difference of two multivariate t
# with df degrees of freedom (W = sum of their covariances). By Monte Carlo,
# with its own seed, once per (d, df) in each worker.
threshold_cache <- new.env()
student_threshold <- function(d, df, B = 2e5) {
  key <- paste(d, df)
  if (is.null(threshold_cache[[key]])) {
    threshold_cache[[key]] <- with_seed(seed_for("student_threshold", d, df), function() {
      draw <- function() matrix(stats::rnorm(B * d), nrow = B) * sqrt((df - 2) / stats::rchisq(B, df))
      delta <- draw() - draw()
      as.numeric(stats::quantile(rowSums(delta^2) / 2, 0.95))
    })
  }
  threshold_cache[[key]]
}

# Posterior of one group: mean, covariance and degrees of freedom of the Student.
pb_group <- function(post, ids) {
  d <- length(ids)
  diagonal <- post[post$Peptide == post$Peptide2, ]
  diagonal <- diagonal[match(ids, diagonal$Peptide), ]
  df <- diagonal$nu[1] - d + 1
  wide <- tidyr::pivot_wider(post[, c("Peptide", "Peptide2", "Sigma")], names_from = "Peptide2", values_from = "Sigma")
  S <- as.matrix(wide[, ids]); rownames(S) <- wide$Peptide
  list(mu = diagonal$mu, df = df, cov = S[ids, ids] / (diagonal$lambda[1] * (df - 2)))
}

pb_analysis <- function(sim, d) {
  ids <- sprintf("p%03d", 0:(d - 1))
  pb <- data.frame(Peptide = ids[sim$Input + 1], Group = sim$Group, Sample = sim$Sample, Output = sim$Output)
  post <- suppressWarnings(suppressMessages(
    ProteoBayes::multi_posterior_mean(pb, lambda_0 = 1e-10, nu_0 = d, Sigma_0 = diag(d))))
  g1 <- pb_group(post[post$Group == "1", ], ids)
  g2 <- pb_group(post[post$Group == "2", ], ids)
  df <- g1$df
  est <- as.numeric(g2$mu - g1$mu); err <- est - shift
  W <- g1$cov + g2$cov
  data.frame(
    post_mean = mean(est),
    rmse = sqrt(mean(err^2)),
    ci_width = mean(2 * stats::qt(0.975, df) * sqrt(diag(W) * (df - 2) / df)),  # t interval on the difference
    covered = as.numeric(sum(err * solve(W, err)) <= student_threshold(d, df)),
    wass = evaluate_metric(wasserstein_metric(), g1$mu, g2$mu, g1$cov, g2$cov) / sqrt(d))
}

# ---- One replicate ----------------------------------------------------------
one_replicate <- function(rep_id, d, N) {
  with_seed(seed_for("E18b", d, N, rep_id), function() {
    sim <- simulate_blocks(d, N)
    na_row <- data.frame(post_mean = NA_real_, rmse = NA_real_, ci_width = NA_real_,
                         covered = NA_real_, wass = NA_real_)
    safe <- function(f) tryCatch(f(sim, d)[, names(na_row)], error = function(e) na_row)
    rbind(cbind(method = "BayesOmics",  safe(multi_analysis)),
          cbind(method = "ProteoBayes", safe(pb_analysis)))
  })
}

# ---- Run, aggregate on the fly, write ---------------------------------------
aggregate_cell <- function(raw, d, N) {
  do.call(rbind, lapply(split(raw, raw$method), function(x) {
    ok <- x[!is.na(x$post_mean), ]
    data.frame(
      d = d, N = N, method = x$method[1],
      post_mean = mean(ok$post_mean), post_mean_sd = stats::sd(ok$post_mean),
      wass = mean(ok$wass), wass_sd = stats::sd(ok$wass),
      ci_width = mean(ok$ci_width), ci_width_sd = stats::sd(ok$ci_width),
      cic95 = 100 * mean(ok$covered), cic95_sd = 100 * stats::sd(ok$covered),  # sd of the 0/1 indicator
      rmse = sqrt(mean(ok$rmse^2)), rmse_sd = stats::sd(ok$rmse),  # sd of the per-dataset RMSE
      n_rep = nrow(x), n_failed = nrow(x) - nrow(ok))
  }))
}

cl <- parallel::makeCluster(n_workers)
parallel::clusterExport(cl, c("sig_var", "ell", "noise", "shift", "seed_for", "with_seed", "simulate_blocks",
                              "fit_multi", "metrics", "multi_analysis", "threshold_cache", "student_threshold",
                              "pb_group", "pb_analysis", "one_replicate"))
invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages({ library(BayesOmics); library(keRnel) })))

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
cells <- expand.grid(N = n_grid, d = d_grid)
done <- NULL
for (i in seq_len(nrow(cells))) {
  d <- cells$d[i]; N <- cells$N[i]
  raw <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(n_rep), one_replicate, d = d, N = N))
  done <- rbind(done, aggregate_cell(raw, d, N))
  utils::write.csv(done, out_file, row.names = FALSE)  # written after each cell
  message(sprintf("[proteobayes_multi] d = %d, N = %d done (%d / %d)", d, N, i, nrow(cells)))
}
parallel::stopCluster(cl)
message("[proteobayes_multi] Done -> ", out_file)
