# Figures and LaTeX tables of the paper, from the aggregated results.
#
# Input:  results/*.csv        (written by the scripts in experiments/)
# Output: figures/*.png        figures
#         tables/*.tex         LaTeX tables
# A part is skipped when its result file does not exist yet.
#
# Usage:  Rscript R/reproduce_figures.R

suppressPackageStartupMessages(library(ggplot2))
dir.create("figures", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

# ---- Multivariate vs univariate ----------------------------------------------
if (file.exists(file.path("results", "multi_vs_uni.csv"))) local({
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
  ), file.path("tables", "multi_vs_uni.tex"))
})

# ---- ProteoBayes vs BayesOmics -----------------------------------------------
if (file.exists(file.path("results", "proteobayes_multi.csv"))) local({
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
  ), file.path("tables", "proteobayes_multi.tex"))
})

# ---- Computation time --------------------------------------------------------
if (file.exists(file.path("results", "computation_time.csv"))) local({
  d <- utils::read.csv(file.path("results", "computation_time.csv"))
  lab <- c(BayesOmics_multivariate  = "BayesOmics (multivariate)",
           BayesOmics_univariate    = "BayesOmics (univariate)",
           BayesOmics_blocks_B20    = "BayesOmics blocks (B = 20)",
           BayesOmics_blocks_B100   = "BayesOmics blocks (B = 100)",
           BayesOmics_blocks_B500   = "BayesOmics blocks (B = 500)",
           ProteoBayes_multivariate = "ProteoBayes (multivariate)",
           ProteoBayes_univariate   = "ProteoBayes (univariate)",
           limma                    = "limma")

  # ---- Figure -----------------------------------------------------------------
  cols <- stats::setNames(c("#000000", "#d62728", "#ff7f0e", "#e377c2", "#bcbd22", "#1f77b4",
                            "#7fb2e5", "#8c564b"), lab)
  types <- stats::setNames(c("solid", "solid", "dashed", "dashed", "dashed", "solid", "solid", "solid"), lab)
  dp <- d
  dp$method <- factor(lab[dp$method], lab)

  p <- ggplot(dp, aes(nb_analyte, seconds_mean, colour = method, linetype = method, group = method)) +
    geom_line(linewidth = 0.9) + geom_point(size = 1.8) +
    scale_x_log10(breaks = sort(unique(dp$nb_analyte)), labels = scales::label_comma()) +
    scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
    scale_colour_manual(values = cols) + scale_linetype_manual(values = types) +
    annotation_logticks(sides = "l", linewidth = 0.2) +
    labs(x = "number of analytes P", y = "wall-clock time (s)", colour = NULL, linetype = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "right", legend.key.width = grid::unit(1.8, "cm"))
  ggsave(file.path("figures", "computation_time.png"), p, width = 8, height = 4.8, dpi = 200, bg = "white")

  # ---- Table ------------------------------------------------------------------
  grid <- sort(unique(d$nb_analyte))
  num <- function(x) ifelse(x >= 100, sprintf("%.0f", x), ifelse(x >= 10, sprintf("%.1f", x),
                     ifelse(x >= 1, sprintf("%.2f", x), sprintf("%.3f", x))))
  cell <- function(m, p) {
    r <- d[d$method == m & d$nb_analyte == p, ]
    if (!nrow(r)) "--" else sprintf("%s (%s)", num(r$seconds_mean), num(r$seconds_sd))
  }
  rows <- vapply(names(lab), function(m)
    paste0(paste(c(lab[[m]], vapply(grid, function(p) cell(m, p), character(1))), collapse = " & "), " \\\\"),
    character(1))

  writeLines(c(
    "\\begin{table}[h]",
    "\\centering\\footnotesize\\setlength{\\tabcolsep}{4pt}",
    paste0("\\caption{Wall-clock time in seconds against the number of analytes $P$, mean (sd) over ",
           max(d$n_rep), " repetitions (two groups, $N_k = 5$). -- : block size not smaller than $P$.}"),
    "\\label{tab:computation-time}",
    paste0("\\begin{tabular}{@{}l", strrep("c", length(grid)), "@{}}"),
    "\\toprule",
    paste0("Method & ", paste0("$P = ", grid, "$", collapse = " & "), " \\\\"),
    "\\midrule",
    rows,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  ), file.path("tables", "computation_time.tex"))
})
