# Two-group baseline (limma) for a single feature. Every estimate follows the
# convention group1 - group2. Each function returns
# list(estimate, ci_lower, ci_upper, pvalue).

#' limma moderated t-test (lmFit + eBayes) on one feature.
baseline_limma <- function(x1, x2) {
  mat <- matrix(c(x1, x2), nrow = 1)
  grp <- factor(rep(c("1", "2"), c(length(x1), length(x2))))
  fit <- limma::eBayes(limma::lmFit(mat, stats::model.matrix(~ grp)))
  tt <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
  moe <- stats::qt(0.975, fit$df.total) * fit$stdev.unscaled[, 2] * sqrt(fit$s2.post)
  est <- -tt$logFC  # limma gives group2 - group1
  list(estimate = est, ci_lower = est - moe, ci_upper = est + moe, pvalue = tt$P.Value)
}

#' Welch-Satterthwaite degrees of freedom for the sum of two Student-t scales.
satterthwaite_df <- function(scale1, scale2, df1, df2) {
  (scale1 + scale2)^2 / (scale1^2 / df1 + scale2^2 / df2)
}

#' Overlapping coefficient int min(f1, f2) of two location-scale Student-t
#' densities (location mu, squared scale sc, degrees of freedom df), computed
#' by numerical integration.
ovl_student <- function(mu1, mu2, sc1, sc2, df1, df2) {
  s1 <- sqrt(sc1); s2 <- sqrt(sc2)
  f <- function(x) pmin(stats::dt((x - mu1) / s1, df1) / s1, stats::dt((x - mu2) / s2, df2) / s2)
  pts <- c(min(mu1 - 60 * s1, mu2 - 60 * s2), sort(c(mu1, mu2)), max(mu1 + 60 * s1, mu2 + 60 * s2))
  sum(vapply(seq_len(length(pts) - 1), function(i)
    stats::integrate(f, pts[i], pts[i + 1], subdivisions = 500L, rel.tol = 1e-8)$value, numeric(1)))
}
