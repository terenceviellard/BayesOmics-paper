# Computation time: wall-clock time against the number of analytes P.
#
# Two groups, N = 5 replicates, P analytes on a regular grid (SE kernel, signal
# variance 2, length scale 1.5, noise variance 1). All methods are timed on the
# same simulated dataset, sequentially. Timed quantity: model fit (including the
# kernel optimisation for BayesOmics) and posterior; no sampling, no metric.
#
# Output: results/computation_time.csv (one row per method and P).
#
# Usage:  Rscript experiments/computation_time.R               # full grid
#         Rscript experiments/computation_time.R 5 20 80       # some values of P
#         METHODS="uni|limma" Rscript experiments/computation_time.R   # only the methods matching the regular expression
# Rows of the P values and methods being run are replaced, the others are kept.
# Calls shorter than 0.1 s are repeated and the time per call is reported.

suppressPackageStartupMessages(library(BayesOmics))
source(file.path("R", "seeding.R"))

# ---- Configuration ----------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
p_grid <- if (length(args)) as.integer(args) else c(5L, 20L, 80L, 320L, 1000L, 5000L)
n_rep <- 10L
n_sample <- 5L
min_time <- 0.1  # seconds; shorter calls are repeated (see time_one)
only_methods <- Sys.getenv("METHODS", "")  # regular expression, default: all methods
block_sizes <- c(20L, 100L, 500L)  # only run when smaller than P
out_file <- file.path("results", "computation_time.csv")

se_noise <- function(variance, length_scale) {
  keRnel::variance_kernel(variance = variance) * keRnel::se_kernel(length_scale = length_scale)
}
true_kernel <- se_noise(2, 1.5)
start_kernel <- se_noise(1, 1) + keRnel::white_noise_kernel(noise = 1)

# ---- Methods ----------------------------------------------------------------
bo_multivariate <- function(d) {
  posterior_mean(d, kern = fit_kernel(d, start_kernel, mu_0 = 0), mu_0 = 0)
}

bo_univariate <- function(d) {  # one closed-form analysis per analyte
  d <- data.frame(Feature = d$Input, Group = d$Group, Sample = d$Sample, Output = d$Output)
  suppressWarnings(posterior_mean(d, mu_0 = 0, df_warn = 0))
}

bo_blocks <- function(d, size) {  # contiguous blocks, one kernel per block
  d$Feature <- paste0("block_", (match(d$Input, sort(unique(d$Input))) - 1L) %/% size)
  bo_multivariate(d)
}

to_proteobayes <- function(d) {
  data.frame(Peptide = as.character(d$Input), Group = d$Group, Sample = d$Sample, Output = d$Output)
}

pb_multivariate <- function(d, p) {
  # nu_0 as low as the dimension allows (ProteoBayes paper, section 3.4)
  ProteoBayes::multi_posterior_mean(to_proteobayes(d), lambda_0 = 1e-10, nu_0 = max(p - n_sample + 2, 1))
}

pb_univariate <- function(d) {
  ProteoBayes::posterior_mean(to_proteobayes(d), lambda_0 = 1e-10, alpha_0 = 0.01, beta_0 = 0.3)
}

run_limma <- function(d) {
  d <- d[order(d$Group, d$Sample, d$Input), ]
  mat <- matrix(d$Output, nrow = length(unique(d$Input)))
  group <- factor(d$Group[seq(1L, nrow(d), by = nrow(mat))])
  fit <- limma::eBayes(limma::lmFit(mat, stats::model.matrix(~ group)))
  limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
}

methods_for <- function(d, p) {
  m <- list(
    BayesOmics_multivariate  = function() bo_multivariate(d),
    BayesOmics_univariate    = function() bo_univariate(d),
    ProteoBayes_multivariate = function() pb_multivariate(d, p),
    ProteoBayes_univariate   = function() pb_univariate(d),
    limma                    = function() run_limma(d)
  )
  for (size in block_sizes[block_sizes < p]) {
    m[[paste0("BayesOmics_blocks_B", size)]] <- local({ s <- size; function() bo_blocks(d, s) })
  }
  if (nzchar(only_methods)) m <- m[grepl(only_methods, names(m))]
  m
}

# ---- Simulation and timing --------------------------------------------------
simulate_data <- function(p) {
  simu_db_kernel(nb_position = p, nb_group = 2, nb_sample = n_sample, kernel = true_kernel,
                 diff_group = 0, var_sample = 1, mu_0 = 0, integer_input = TRUE,
                 input_grid = TRUE, range_input = c(0, 3 * p))
}

# NA when the method fails, so that a time-to-error is never reported.
# BayesOmics logs the errors of its loop over features instead of raising them.
# system.time() resolves about 1 ms: a call shorter than min_time is repeated
# until the total exceeds min_time and the time per call is reported.
time_one <- function(fn) {
  invisible(gc())
  res <- NULL
  seconds <- system.time(res <- tryCatch(fn(), error = function(e) {
    message("    failed: ", conditionMessage(e)); NULL
  }))[["elapsed"]]
  failed <- is.null(res) ||
    (inherits(res, "bayesomics_posterior_set") && any(res$log$type == "error"))
  if (failed) return(NA_real_)
  if (seconds >= min_time) return(seconds)
  k <- 4L
  repeat {
    total <- system.time(for (i in seq_len(k)) fn())[["elapsed"]]
    if (total >= min_time || k >= 4096L) break
    k <- k * 4L
  }
  total / k
}

one_replicate <- function(p, rep_id) {
  d <- with_seed(seed_for("computation_time", p, rep_id), function() simulate_data(p))
  seconds <- vapply(methods_for(d, p), time_one, numeric(1))
  data.frame(nb_analyte = p, method = names(seconds), seconds = unname(seconds))
}

# ---- Run, aggregate on the fly, write ---------------------------------------
invisible(one_replicate(5L, 0L))  # warm-up: loads the packages, not recorded
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)

for (p in p_grid) {
  raw <- do.call(rbind, lapply(seq_len(n_rep), function(r) {
    message(sprintf("[computation_time] P = %d, replicate %d / %d", p, r, n_rep))
    one_replicate(p, r)
  }))
  summ <- do.call(rbind, lapply(split(raw, raw$method), function(x) data.frame(
    nb_analyte = p, method = x$method[1],
    seconds_mean = mean(x$seconds, na.rm = TRUE), seconds_sd = stats::sd(x$seconds, na.rm = TRUE),
    n_rep = nrow(x), n_failed = sum(is.na(x$seconds)))))
  if (file.exists(out_file)) {
    old <- utils::read.csv(out_file)
    summ <- rbind(old[!(old$nb_analyte == p & old$method %in% summ$method), ], summ)
  }
  summ <- summ[order(summ$method, summ$nb_analyte), ]
  utils::write.csv(summ, out_file, row.names = FALSE)  # written after each P
}
message("[computation_time] Done -> ", out_file)
