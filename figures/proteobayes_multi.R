# Table of the ProteoBayes vs BayesOmics multivariate experiment.
#
# Input:  results/proteobayes_multi.csv  (experiments/proteobayes_multi.R)
# Output: figures/proteobayes_multi.tex  LaTeX tabular of the paper
#
# Usage:  Rscript figures/proteobayes_multi.R

d <- utils::read.csv(file.path("results", "proteobayes_multi.csv"))
ms <- function(m, s) sprintf("%.2f (%.2f)", m, s)

one_arm <- function(r) c(ms(r$post_mean, r$post_mean_sd), ms(r$wass, r$wass_sd), ms(r$ci_width, r$ci_width_sd),
                         sprintf("%.0f (%.0f)", r$cic95, r$cic95_sd), ms(r$rmse, r$rmse_sd))

rows <- unlist(lapply(unique(d$d), function(p) {
  n_values <- sort(unique(d$N[d$d == p]))
  block <- vapply(seq_along(n_values), function(i) {
    get <- function(m) d[d$d == p & d$N == n_values[i] & d$method == m, ]
    first <- if (i == 1) sprintf("\\multirow{%d}{*}{%d}", length(n_values), p) else ""
    paste0(paste(c(first, n_values[i], one_arm(get("ProteoBayes")), one_arm(get("BayesOmics"))),
                 collapse = " & "), " \\\\")
  }, character(1))
  c("\\midrule", block)
}))

writeLines(c(
  "\\begin{tabular}{rr rrrrr rrrrr}",
  "\\toprule",
  "& & \\multicolumn{5}{c}{\\textbf{ProteoBayes}} & \\multicolumn{5}{c}{\\textbf{BayesOmics}} \\\\",
  "\\cmidrule(lr){3-7}\\cmidrule(lr){8-12}",
  "& & & & & \\multicolumn{2}{c}{\\textit{Quality of estimation}} & & & & \\multicolumn{2}{c}{\\textit{Quality of estimation}} \\\\",
  "\\cmidrule(lr){6-7}\\cmidrule(lr){11-12}",
  "$P$ & $N$ & Post. mean & Wass & CI 95 width & CIC 95 & RMSE & Post. mean & Wass & CI 95 width & CIC 95 & RMSE \\\\",
  rows,
  "\\bottomrule",
  "\\end{tabular}"
), file.path("figures", "proteobayes_multi.tex"))
