# Table of the univariate vs multivariate experiment.
#
# Input:  results/multi_vs_uni.csv  (experiments/multi_vs_uni.R)
# Output: figures/multi_vs_uni.tex  LaTeX tabular of the paper
#
# Usage:  Rscript figures/multi_vs_uni.R

d <- utils::read.csv(file.path("results", "multi_vs_uni.csv"))
ms <- function(m, s) sprintf("%.2f (%.2f)", m, s)

one_arm <- function(r, score) c(ms(r$post_mean, r$post_mean_sd), ms(r[[score]], r[[paste0(score, "_sd")]]),
                                ms(r$ci_width, r$ci_width_sd), sprintf("%.0f (%.0f)", r$cic95, r$cic95_sd),
                                ms(r$rmse, r$rmse_sd))

rows <- unlist(lapply(unique(d$d), function(p) {
  n_values <- sort(unique(d$N[d$d == p]))
  block <- vapply(seq_along(n_values), function(i) {
    get <- function(m) d[d$d == p & d$N == n_values[i] & d$method == m, ]
    first <- if (i == 1) sprintf("\\multirow{%d}{*}{%d}", length(n_values), p) else ""
    paste0(paste(c(first, n_values[i], one_arm(get("univariate"), "ovl"), one_arm(get("multivariate"), "wass")),
                 collapse = " & "), " \\\\")
  }, character(1))
  c("\\midrule", block)
}))

writeLines(c(
  "\\begin{tabular}{@{}cc ccc cc ccc cc@{}}",
  "\\toprule",
  " & & \\multicolumn{3}{c}{BayesOmics univariate} & \\multicolumn{2}{c}{\\textit{Quality of estimation}} & \\multicolumn{3}{c}{BayesOmics multivariate} & \\multicolumn{2}{c}{\\textit{Quality of estimation}} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-12}",
  "$d$ & $N$ & Post. mean & OVL & CI 95 width & CIC 95 & RMSE & Post. mean & Wass & CI 95 width & CIC 95 & RMSE \\\\",
  rows,
  "\\bottomrule",
  "\\end{tabular}"
), file.path("figures", "multi_vs_uni.tex"))
