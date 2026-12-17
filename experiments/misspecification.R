# Block misspecification: wrong number of blocks in the covariance.
# (formerly E19b)
#
# P = 64 positions, two groups with N replicates each, same covariance in both
# groups. Group 1 has mean 0, group 2 has mean 1 on every position.
# True covariance: K_true independent contiguous blocks of P / K_true positions,
# SE kernel (signal variance 1, length scale ell) inside a block, noise variance
# 0.1 on the diagonal.
# Model: K_model contiguous blocks (Block column), one SE + noise kernel per
# block and per group, REML, flat prior on the mean.
# The data depend on (N, ell, K_true, replicate) only, so every K_model is
# fitted on the same datasets.
#
# Metrics per dataset:
#   frob  : relative Frobenius distance ||K_hat - K||_F / ||K||_F (mean of the two groups)
#   joint : 95% joint coverage of the group difference, (err' (S1 + S2)^-1 err <= qchisq(0.95, P))
#
# Output: results/misspecification.csv (one row per N, ell, K_true, K_model).
#
# Usage:  Rscript experiments/misspecification.R              # 500 replicates
#         Rscript experiments/misspecification.R 2            # quick check, 2 replicates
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
P <- 64; noise <- 0.1; shift <- 1
n_grid <- c(30, 100)
ell_grid <- c(10, 2)          # 10: main text, 2: appendix
k_grid <- c(1, 2, 4, 8)       # grid for both K_true and K_model
# a quick check never overwrites the results of the full run
out_file <- if (n_rep == 500L) file.path("results", "misspecification.csv") else tempfile(fileext = ".csv")

# ---- Simulation and one fit -------------------------------------------------
true_cov <- function(ell, kt) {
  K <- matrix(0, P, P); sz <- P / kt
  for (b in seq_len(kt)) {
    i <- ((b - 1) * sz + 1):(b * sz)
    K[i, i] <- exp(-outer(i, i, "-")^2 / (2 * ell^2))
  }
  K + noise * diag(P)
}

simulate_two_groups <- function(K, N) {
  L <- t(chol(K))
  grp <- function(g, mu) data.frame(
    Feature = "f", Group = g, Sample = rep(seq_len(N), each = P), Input = rep(0:(P - 1), N),
    Output = as.vector(mu + L %*% matrix(stats::rnorm(P * N), P, N)))
  rbind(grp("1", 0), grp("2", shift))
}

fit_one <- function(sim, K, km) {
  na_row <- c(frob = NA_real_, joint = NA_real_)
  tryCatch({
    sim$Block <- paste0("b", sprintf("%02d", floor(sim$Input / (P / km))))
    k0 <- variance_kernel(variance = 1) * se_kernel(length_scale = 1) + white_noise_kernel(noise = 0.5)
    fit <- suppressWarnings(suppressMessages(fit_kernel(sim, k0, reml = TRUE, pooled = FALSE)))
    post <- suppressWarnings(suppressMessages(
      posterior_mean(sim, fit, lambda_0 = 1e-10, pooled = FALSE)))$f
    ord <- function(g) {
      S <- get_sigmak(g, post$kernels)
      inp <- post$positions$input[match(rownames(S), post$positions$.id)]
      o <- order(inp)
      list(S = S[o, o], mu = g$muk[match(rownames(S), names(g$muk))][o], scale = g$scale[[1]])
    }
    a <- ord(post$groups[["1"]]); b <- ord(post$groups[["2"]])
    err <- as.numeric(b$mu - a$mu) - shift
    W <- a$S + b$S
    rel_frob <- function(x) sqrt(sum((x$S * x$scale - K)^2)) / sqrt(sum(K^2))
    c(frob = (rel_frob(a) + rel_frob(b)) / 2,
      joint = as.numeric(drop(t(err) %*% solve(W) %*% err) <= stats::qchisq(0.95, P)))
  }, error = function(e) na_row)
}

# One replicate: one dataset, fitted with every K_model.
one_replicate <- function(rep_id, N, ell, kt) {
  K <- true_cov(ell, kt)
  sim <- with_seed(seed_for("misspecification", N, ell, kt, rep_id),
                   function() simulate_two_groups(K, N))
  do.call(rbind, lapply(k_grid, function(km)
    data.frame(K_model = km, t(fit_one(sim, K, km)))))
}

# ---- Run, aggregate on the fly, write ---------------------------------------
aggregate_cell <- function(raw, N, ell, kt) {
  do.call(rbind, lapply(split(raw, raw$K_model), function(x) {
    ok <- x[!is.na(x$frob), ]
    data.frame(
      N = N, ell = ell, K_true = kt, K_model = x$K_model[1],
      frob = mean(ok$frob), frob_sd = stats::sd(ok$frob),
      joint = 100 * mean(ok$joint), joint_sd = 100 * stats::sd(ok$joint),  # sd of the 0/1 indicator
      n_rep = nrow(x), n_failed = nrow(x) - nrow(ok))
  }))
}

cl <- parallel::makeCluster(n_workers)
parallel::clusterExport(cl, c("P", "noise", "shift", "k_grid", "seed_for", "with_seed",
                              "true_cov", "simulate_two_groups", "fit_one", "one_replicate"))
invisible(parallel::clusterEvalQ(cl, {
  suppressPackageStartupMessages({ library(BayesOmics); library(keRnel) })
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
}))

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
cells <- expand.grid(K_true = k_grid, ell = ell_grid, N = n_grid)
done <- NULL
for (i in seq_len(nrow(cells))) {
  N <- cells$N[i]; ell <- cells$ell[i]; kt <- cells$K_true[i]
  raw <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(n_rep), one_replicate, N = N, ell = ell, kt = kt))
  done <- rbind(done, aggregate_cell(raw, N, ell, kt))
  utils::write.csv(done, out_file, row.names = FALSE)  # written after each cell
  message(sprintf("[misspecification] N = %d, ell = %d, K_true = %d done (%d / %d)", N, ell, kt, i, nrow(cells)))
}
parallel::stopCluster(cl)
message("[misspecification] Done -> ", out_file)
