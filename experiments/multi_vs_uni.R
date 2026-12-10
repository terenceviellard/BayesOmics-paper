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

# ---- Configuration ----------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args)) as.integer(args[1]) else 500L
n_workers <- as.integer(Sys.getenv("WORKERS", "4"))
d_grid <- c(4, 16, 64)
n_grid <- c(5, 20, 50, 100)
sig_var <- 1; ell <- 2; noise <- 0.1; shift <- 1
# a quick check never overwrites the results of the full run
out_file <- if (n_rep == 500L) file.path("results", "multi_vs_uni.csv") else tempfile(fileext = ".csv")

# ---- One replicate ----------------------------------------------------------
simulate_blocks <- function(d, N) {
  sigma <- sig_var * exp(-outer(0:(d - 1), 0:(d - 1), "-")^2 / (2 * ell^2)) + noise * diag(d)
  low <- t(chol(sigma))
  one_group <- function(g, mu) data.frame(
    Group = g, Sample = rep(seq_len(N), each = d), Input = rep(0:(d - 1), N),
    Output = as.vector(mu + low %*% matrix(stats::rnorm(d * N), d, N)))
  rbind(one_group("1", 0), one_group("2", shift))
}

# Kernel fit by group, best of the random starts that converged.
fit_multi <- function(sim, n_starts = 3, jitter_sd = 0.5) {
  template <- variance_kernel(variance = 1) * se_kernel(length_scale = 1) + white_noise_kernel(noise = 0.5)
  base_hp <- get_trainable_params(template)
  best <- NULL; best_value <- Inf
  for (i in seq_len(n_starts)) {
    init <- pmin(pmax(base_hp * exp(stats::rnorm(length(base_hp), 0, jitter_sd)), 1e-6), 1e6)
    names(init) <- names(base_hp)
    start <- do.call(keRnel::kupdate, c(list(template), as.list(init)))
    fit <- tryCatch(suppressWarnings(suppressMessages(fit_kernel(sim, start, reml = TRUE, pooled = FALSE))),
                    error = function(e) NULL)
    if (is.null(fit)) next
    converged <- vapply(fit, function(k) isTRUE(attr(k, "convergence") == 0), logical(1))
    value <- sum(vapply(fit, function(k) attr(k, "value"), numeric(1)))
    if (all(converged) && value < best_value) { best <- fit; best_value <- value }
  }
  if (is.null(best)) stop("no converged kernel fit")
  best
}

# Metrics from the posterior means and covariances of the two groups.
# The difference is group 2 - group 1 (true value: shift).
metrics <- function(mu1, mu2, S1, S2) {
  d <- length(mu1)
  est <- as.numeric(mu2 - mu1); err <- est - shift
  W <- S1 + S2
  data.frame(
    post_mean = mean(est),
    rmse = sqrt(mean(err^2)),
    ci_width = mean(2 * stats::qnorm(0.975) * sqrt(diag(W))),
    covered = as.numeric(sum(err * solve(W, err)) <= stats::qchisq(0.95, df = d)),
    ovl = mean(2 * stats::pnorm(-abs(est) / (2 * sqrt((diag(S1) + diag(S2)) / 2)))),
    wass = evaluate_metric(wasserstein_metric(), as.numeric(mu1), as.numeric(mu2), S1, S2) / sqrt(d))
}

multi_analysis <- function(sim, d) {
  post <- suppressWarnings(posterior_mean(sim, fit_multi(sim), lambda_0 = 1e-10))
  pos <- paste0("input=", 0:(d - 1))  # labels of the positions in the posterior
  g <- post$groups
  cov_of <- function(x) get_sigmak(x, post$kernels)[pos, pos, drop = FALSE]
  metrics(g[["1"]]$muk[pos], g[["2"]]$muk[pos], cov_of(g[["1"]]), cov_of(g[["2"]]))
}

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
