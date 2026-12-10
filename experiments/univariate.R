# Univariate experiment: P = 1 feature, two groups.
#
# Group 1 ~ N(0, 1) (reference), group 2 ~ N(m, var).
# Three methods are compared:
#   - BayesOmics (univariate)
#   - ProteoBayes (univariate)
#   - limma
# Per replicate: estimate, 95% CI width, squared error,  95% CI of the true
# difference, within coverage, OVL between the two group posteriors and p-value.
# Internally every estimate is group 1 - group 2 (true value -m); the output
# reports the group 2 - group 1 difference (true value m), see mu_diff_mean.
#
# Output: results/univariate.csv (one row per m, var, nb_sample, method).
#
# Usage:  Rscript experiments/univariate.R  

suppressPackageStartupMessages({
  library(BayesOmics)
  library(dplyr)
})
get_sigmak <- utils::getFromNamespace("get_sigmak", "BayesOmics")  # internal helper
source(file.path("R", "seeding.R"))
source(file.path("R", "baselines_univariate.R"))

# ---- Configuration ----------------------------------------------------------
n_rep <- 500L
nb_sample_grid <- c(10L, 100L)
scenarios <- list(list(m = 0, var = 1), list(m = 1, var = 1), list(m = 10, var = 1),
                  list(m = 1, var = 10), list(m = 1, var = 20))
lambda_0 <- 1e-10  # reduce mu_0 effect
z975 <- stats::qnorm(0.975)
out_file <- file.path("results", "univariate.csv")

# ---- Simulation and metrics -------------------------------------------------
simulate_univariate <- function(m, var, ns) {
  data.frame(ID = "1", Group = rep(c("1", "2"), each = ns), Sample = rep(seq_len(ns), 2),
             Input = 1, Output = c(stats::rnorm(ns, 0, 1), stats::rnorm(ns, m, sqrt(var))),
             stringsAsFactors = FALSE)
}

row_metrics <- function(est, lo, hi, true_diff, within = NA_real_, ovl = NA_real_, pvalue = NA_real_) {
  data.frame(mu_diff = est, ci_width = hi - lo, sq_err = (est - true_diff)^2,
             cover_diff = as.numeric(true_diff >= lo & true_diff <= hi),
             cover_within = within, ovl = ovl, pvalue = pvalue)
}
na_row <- function() row_metrics(NA_real_, NA_real_, NA_real_, 0)

from_baseline <- function(res, true_diff) {
  row_metrics(res$estimate, res$ci_lower, res$ci_upper, true_diff, pvalue = res$pvalue)
}

bo_univariate <- function(sim, true_means, true_diff) {
  d <- sim[, c("Group", "Sample", "Output")]  
  post <- suppressWarnings(posterior_mean(d, lambda_0 = lambda_0, pooled = FALSE, reml = TRUE))
  labs <- names(post$groups)
  g <- lapply(post$groups, function(x) list(mu = unname(x$muk), var = unname(diag(get_sigmak(x, post$kernels)))))
  est <- g[[1]]$mu - g[[2]]$mu
  se <- sqrt(g[[1]]$var + g[[2]]$var)
  within <- mean(vapply(seq_along(labs), function(k)
    as.numeric(abs(g[[k]]$mu - true_means[[labs[k]]]) <= z975 * sqrt(g[[k]]$var)), numeric(1)))
  ovl <- compute_group_diff(post, ovl_metric())[1, 2]
  row_metrics(est, est - z975 * se, est + z975 * se, true_diff, within, ovl, 2 * stats::pnorm(-abs(est / se)))
}

pb_univariate <- function(sim, true_means, true_diff) {
  pb <- data.frame(Peptide = sim$ID, Group = sim$Group, Sample = sim$Sample, Output = sim$Output)
  post <- ProteoBayes::posterior_mean(pb, lambda_0 = lambda_0, alpha_0 = 0.01, beta_0 = 0.3)
  labs <- unique(post$Group)
  g <- lapply(labs, function(l) post[post$Group == l, ][1, ])
  sc <- vapply(g, function(x) x$beta / (x$alpha * x$lambda), numeric(1))
  est <- g[[1]]$mu - g[[2]]$mu
  se <- sqrt(sum(sc))
  df <- satterthwaite_df(sc[1], sc[2], 2 * g[[1]]$alpha, 2 * g[[2]]$alpha)
  moe <- stats::qt(0.975, df) * se
  within <- mean(vapply(seq_along(labs), function(k) {
    x <- g[[k]]
    as.numeric(abs(x$mu - true_means[[labs[k]]]) <= stats::qt(0.975, 2 * x$alpha) * sqrt(sc[k]))
  }, numeric(1)))
  ovl <- ovl_student(g[[1]]$mu, g[[2]]$mu, sc[1], sc[2], 2 * g[[1]]$alpha, 2 * g[[2]]$alpha)
  row_metrics(est, est - moe, est + moe, true_diff, within, ovl, 2 * stats::pt(-abs(est / se), df))
}

one_replicate <- function(m, var, ns, rep_id) {
  sim <- with_seed(seed_for("E11U", m, var, ns, rep_id), function() simulate_univariate(m, var, ns))
  true_means <- list(`1` = 0, `2` = m)
  true_diff <- -m
  safe <- function(f) tryCatch(f(), error = function(e) na_row())
  x1 <- sim$Output[sim$Group == "1"]; x2 <- sim$Output[sim$Group == "2"]
  cbind(m = m, var = var, nb_sample = ns, rep = rep_id, rbind(
    cbind(method = "BayesOmics",             safe(function() bo_univariate(sim, true_means, true_diff))),
    cbind(method = "ProteoBayes_univariate", safe(function() pb_univariate(sim, true_means, true_diff))),
    cbind(method = "limma",                  safe(function() from_baseline(baseline_limma(x1, x2), true_diff)))
  ))
}

# ---- Run, aggregate on the fly, write ---------------------------------------
grid <- expand.grid(scenario = seq_along(scenarios), ns = nb_sample_grid, rep = seq_len(n_rep))
raw <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]; sc <- scenarios[[g$scenario]]
  if (i %% 100 == 0) message(sprintf("[univariate] %d / %d", i, nrow(grid)))
  one_replicate(sc$m, sc$var, g$ns, g$rep)
}))

summ <- raw %>%
  group_by(m, var, nb_sample, method) %>%
  summarise(
    mu_diff_mean = mean(-mu_diff, na.rm = TRUE), mu_diff_sd = sd(mu_diff, na.rm = TRUE),  # group 2 - group 1 (true value m)
    rmse = sqrt(mean(sq_err, na.rm = TRUE)),  # RMSE of the estimated difference over all replicates
    ci_width_mean = mean(ci_width, na.rm = TRUE), ci_width_sd = sd(ci_width, na.rm = TRUE),
    cic95_diff = 100 * mean(cover_diff, na.rm = TRUE),
    cic95_sd = 100 * sd(cover_diff, na.rm = TRUE),  # sd over replicates of the 0/1 coverage indicator, in points
    rmse_sd = sd(sqrt(sq_err), na.rm = TRUE),  # sd over replicates of the absolute error
    cic95_within = 100 * mean(cover_within, na.rm = TRUE),
    ovl_mean = mean(ovl, na.rm = TRUE), ovl_sd = sd(ovl, na.rm = TRUE),
    pvalue_mean = mean(pvalue, na.rm = TRUE), pvalue_sd = sd(pvalue, na.rm = TRUE),
    n_rep = n(), n_na = sum(is.na(mu_diff)), .groups = "drop")

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
write.csv(summ, out_file, row.names = FALSE)
message("[univariate] Done -> ", out_file)
