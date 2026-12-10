# Shared by the multivariate experiments: simulated blocks of correlated analytes,
# BayesOmics multivariate analysis and the metrics on a pair of posteriors.
#
# d analytes at positions 0..d-1. Covariance = SE kernel (signal variance 1,
# length scale 2) + noise variance 0.1, same in both groups. Group 1 has mean 0,
# group 2 has mean 1 on every analyte.

sig_var <- 1; ell <- 2; noise <- 0.1; shift <- 1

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
