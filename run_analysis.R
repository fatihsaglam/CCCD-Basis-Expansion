# Tables and figures of the benchmark for the manuscript, from results/full/metrics_per_repeat.csv.
# Writes LaTeX tables to <manuscript>/tables, figures to <manuscript>/figures, and supplementary
# CSV files to results/full/analysis.

library(ggplot2)
for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f)

manuscript <- file.path("submissions", "Journal of Machine Learning Research", "manuscript")
res_dir    <- file.path("results", "full")
out_csv    <- file.path(res_dir, "analysis")
tab_dir    <- file.path(manuscript, "tables")
fig_dir    <- file.path(manuscript, "figures")
for (d in c(out_csv, tab_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

per_repeat <- read.csv(file.path(res_dir, "metrics_per_repeat.csv"), check.names = FALSE)

# Main comparison: unweighted methods (ModernNCA was removed from the design on 1 Dec 2026).
main_methods <- c("cccd_rbf_p", "cccd_rbf_rw", "cccd_hinge_p", "cccd_hinge_rw", "pcccd", "rwcccd",
                  "glvq", "gmlvq", "protonam", "mars", "polyclass", "kan", "rbf_mars")
# Class-balanced methods (Fatih, 5 Dec 2026: balanced RW-CCCD belongs here, not in the main table).
weighted_methods <- c("cccd_rbf_p", "cccd_rbf_p_w", "rbf_mars", "rbf_mars_w", "rwcccd_bal")
main_metric_cols <- c("AUC", "Brier", "BalancedBrier", "MCC", "Gmean", "BACC", "F1macro")
pair_metrics <- c("AUC", "Brier", "BalancedBrier", "MCC", "Gmean", "BACC")

m <- average_repeats(per_repeat, main_methods)
N <- length(unique(m$dataset)); k <- length(main_methods)
stopifnot(all(table(m$dataset) == k))
cat(sprintf("Data sets: %d | methods: %d\n", N, k))

# 1. Average ranks (main table) ------------------------------------------------------------
ar <- average_ranks(m)
write.csv(data.frame(method = rownames(ar), round(ar, 3)), file.path(out_csv, "average_ranks.csv"),
          row.names = FALSE)
tab <- data.frame(Method = label_of(rownames(ar)),
                  Overall = sprintf("%.2f", ar[, "Overall"]),
                  as.data.frame(lapply(as.data.frame(ar[, main_metric_cols]), sprintf, fmt = "%.2f")),
                  check.names = FALSE)
names(tab)[names(tab) == "BalancedBrier"] <- "Bal.\\ Brier"
names(tab)[names(tab) == "F1macro"] <- "F1"
write_latex_table(tab, file.path(tab_dir, "average_ranks.tex"),
  caption = sprintf(paste("Average ranks over %d data sets (1 = best). Overall is the mean rank over",
                          "the 11 metrics. Differences from CCCD-RBF (P): Conover test after the Friedman test,",
                          "Holm-adjusted over the 12 comparisons (Figure~\\ref{fig:cd_overall} and Section~\\ref{sec:ranking})."), N),
  label = "tab:average_ranks")

# 2. Friedman tests and CD diagrams ----------------------------------------------------------
fr <- do.call(rbind, lapply(metric_names, function(x) {
  rm <- rank_matrix(m, x)$values
  rm[!is.finite(rm)] <- if (x %in% lower_better) Inf else -Inf
  ft <- friedman.test(rm)
  data.frame(metric = x, statistic = unname(ft$statistic), df = unname(ft$parameter), p = ft$p.value)
}))
write.csv(fr, file.path(out_csv, "friedman.csv"), row.names = FALSE)
# Conover post-hoc test of the main method against each of the 12 others, Holm over these 12
# comparisons separately for every metric (Fatih, 6 Dec 2026; replaces Holm over all 78 pairs).
# For "Overall" the block scores are the per-data-set mean ranks over the 11 metrics.
con <- lapply(stats::setNames(nm = c("Overall", metric_names)), function(x)
  conover_vs_control(block_ranks(m, x), "cccd_rbf_p"))
con_main <- do.call(rbind, lapply(names(con), function(x) cbind(metric = x, con[[x]])))
write.csv(con_main, file.path(out_csv, "conover_cccd_rbf_p.csv"), row.names = FALSE)
print(con_main[con_main$metric %in% c("Overall", "AUC", "MCC", "BalancedBrier"), ])
# Polygon diagram (Fatih, 5 Dec 2026; replaces the CD diagrams): 13-gon, red edge = no significant
# difference from the main method.
gp <- lapply(c("Overall", "AUC", "MCC", "BalancedBrier"), function(x)
  polygon_diagram(ar[, x], con[[x]],
                  title = if (x == "Overall") "Mean rank over all metrics" else metric_label_of(x)))
ggsave(file.path(fig_dir, "posthoc_polygon.pdf"), patchwork::wrap_plots(gp, ncol = 2), width = 7.5, height = 5.6)

# 3. Pairwise comparisons of the main method -------------------------------------------------
# Wins/ties/losses (Wilcoxon and Bayesian signed-rank kept in the CSV only, not reported; Fatih 6 Dec);
# Bayesian Bradley-Terry model (bbtcomp) on the repeats, ROPE [0.45, 0.55] on the win probability,
# decision by the posterior median (Fatih, 5 Dec 2026; as in his BiSMOTE paper).
pw <- pairwise_table(m, "cccd_rbf_p", setdiff(main_methods, "cccd_rbf_p"), pair_metrics)
write.csv(pw, file.path(out_csv, "pairwise_cccd_rbf_p.csv"), row.names = FALSE)
bt_metrics <- c("AUC", "Brier", "BalancedBrier", "MCC")
bt <- bbt_table(per_repeat, main_methods, "cccd_rbf_p", bt_metrics, seed = 20261205)
write.csv(bt, file.path(out_csv, "bradley_terry_cccd_rbf_p.csv"), row.names = FALSE)
ggsave(file.path(fig_dir, "bradley_terry.pdf"), bbt_plot(bt), width = 9, height = 4.6)
fmt_pair <- function(d, bt) {
  d$.ord <- seq_len(nrow(d))
  d <- merge(d, bt[c("versus", "metric", "pwin_median", "pwin_lo", "pwin_hi", "decision")],
             by = c("versus", "metric"), all.x = TRUE)
  d <- d[order(d$.ord), ]
  data.frame(
    Competitor = label_of(d$versus), Metric = metric_label_of(d$metric),
    `W/T/L` = sprintf("%d/%d/%d", d$wins, d$ties, d$losses),
    `$P$(win)` = sprintf("%.2f", d$pwin_median),
    `95\\% interval` = sprintf("%.2f--%.2f", d$pwin_lo, d$pwin_hi),
    `BT` = c(win = "win", loss = "loss", equivalent = "equiv.")[d$decision], check.names = FALSE)
}
key <- pw[pw$versus %in% c("pcccd", "mars", "polyclass", "kan", "rbf_mars") &
            pw$metric %in% c("AUC", "BalancedBrier", "MCC"), ]
write_latex_table(fmt_pair(key, bt), file.path(tab_dir, "pairwise_main.tex"),
  caption = paste("CCCD-RBF (P) against selected competitors: wins/ties/losses over data sets,",
                  "and the Bayesian Bradley--Terry model: posterior median and 95\\% interval of the",
                  "probability that CCCD-RBF (P) wins on a data set, and the decision with a region of",
                  "practical equivalence of $[0.45, 0.55]$ (BT)."),
  label = "tab:pairwise_main", align = "llrrrl", size = "small")

# 4. Class-weighted variant against weighted RBF-MARS ----------------------------------------
mw <- average_repeats(per_repeat, weighted_methods)
stopifnot(!anyNA(mw[metric_names]))
pww <- rbind(pairwise_table(mw, "cccd_rbf_p_w", c("cccd_rbf_p", "rbf_mars_w", "rwcccd_bal"), pair_metrics))
write.csv(pww, file.path(out_csv, "pairwise_weighted.csv"), row.names = FALSE)
btw <- bbt_table(per_repeat, weighted_methods, "cccd_rbf_p_w", pair_metrics, seed = 20261205)
btw <- btw[btw$versus %in% c("cccd_rbf_p", "rbf_mars_w", "rwcccd_bal"), ]
write.csv(btw, file.path(out_csv, "bradley_terry_weighted.csv"), row.names = FALSE)
arw <- average_ranks(mw)
write.csv(data.frame(method = rownames(arw), round(arw, 3)), file.path(out_csv, "average_ranks_weighted.csv"),
          row.names = FALSE)
# shorter labels so that the table fits the text width
fpw <- fmt_pair(pww, btw)
fpw$Competitor <- sub(" (weighted)", " (w.)", sub(" (balanced)", " (bal.)", fpw$Competitor, fixed = TRUE), fixed = TRUE)
fpw$Metric <- sub("Balanced ", "Bal. ", fpw$Metric, fixed = TRUE)
write_latex_table(fpw, file.path(tab_dir, "pairwise_weighted.tex"),
  caption = paste("Class-weighted CCCD-RBF (P) against its unweighted version, class-weighted",
                  "RBF-MARS (w.) and balanced RW-CCCD (bal.): wins/ties/losses over data sets, and",
                  "the Bayesian Bradley--Terry model: posterior median and 95\\% interval of the",
                  "probability that the class-weighted method wins on a data set, and the decision",
                  "with a region of practical equivalence of $[0.45, 0.55]$ (BT)."),
  label = "tab:pairwise_weighted", align = "llrrrl", size = "small")

# 5. Model size and run time ------------------------------------------------------------------
st <- aggregate(m[c("size", "seconds")], list(method = m$method), median, na.rm = TRUE)
st <- st[order(st$seconds), ]
write.csv(st, file.path(out_csv, "size_time.csv"), row.names = FALSE)
write_latex_table(data.frame(Method = label_of(st$method),
                             `Median size` = ifelse(is.na(st$size), "--", sprintf("%.0f", st$size)),
                             `Median seconds` = sprintf("%.2f", st$seconds), check.names = FALSE),
  file.path(tab_dir, "size_time.tex"),
  caption = paste("Median model size (selected bases, prototypes or balls; -- if not defined)",
                  "and median fitting time per repeat over the data sets."),
  label = "tab:size_time")

# 5b. How often the main method's model reaches the 40-term cap of the forward pass ----------
cap_sizes <- unlist(lapply(list.files(file.path(res_dir, "predictions"), "__cccd_rbf_p[.]rds$",
                                      full.names = TRUE), function(f) as.numeric(readRDS(f)$log$size)))
cap <- data.frame(fits = sum(!is.na(cap_sizes)), share_at_cap_40 = mean(cap_sizes == 40, na.rm = TRUE),
                  share_ge_35 = mean(cap_sizes >= 35, na.rm = TRUE),
                  q75 = unname(stats::quantile(cap_sizes, 0.75, na.rm = TRUE)),
                  q90 = unname(stats::quantile(cap_sizes, 0.90, na.rm = TRUE)))
write.csv(cap, file.path(out_csv, "term_cap_cccd_rbf_p.csv"), row.names = FALSE)
print(cap)

# 6. Data sets: filter counts and characteristics --------------------------------------------
used <- read.csv(file.path(res_dir, "datasets_used.csv"))
stopifnot(nrow(used) == N)
qs <- function(v, fmt) sprintf(fmt, stats::quantile(v, c(0, 0.25, 0.5, 0.75, 1)))
dtab <- data.frame(
  Statistic = c("Minimum", "1st quartile", "Median", "3rd quartile", "Maximum"),
  `$n$` = qs(used$n, "%.0f"), `$p$` = qs(used$p, "%.0f"), Minority = qs(used$n_minority, "%.0f"),
  IR = qs(used$IR, "%.1f"), `LR BACC` = qs(used$lr_bacc, "%.2f"), check.names = FALSE)
# Only the data sets used are described in the paper (Fatih, 4 Dec 2026: no pool or filter counts).
write_latex_table(dtab, file.path(tab_dir, "datasets_summary.tex"),
  caption = sprintf(paste(
    "The %d data sets. $n$: observations; $p$: inputs; Minority: size of the minority class;",
    "IR: imbalance ratio; LR BACC: balanced accuracy of plain logistic regression",
    "(stratified 5-fold cross-validation)."), N),
  label = "tab:datasets")

# 7. Supplementary: every data set x method x metric ------------------------------------------
all_m <- average_repeats(per_repeat, union(main_methods, weighted_methods))
write.csv(all_m, file.path(out_csv, "supplement_per_dataset.csv"), row.names = FALSE)

print(round(ar[, c("Overall", main_metric_cols)], 2))
# (Nemenyi CD no longer used)
print(fr, digits = 3, row.names = FALSE)
