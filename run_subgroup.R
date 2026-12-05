# Subgroup analysis of the benchmark (pre-specified in NOTES.md, 5 Dec 2026; reported in addition to
# the full results). Outcomes per data set: O1 = overall rank of cccd_rbf_p among the 13 main methods;
# O2 = overall rank of cccd_rbf_p minus that of rbf_mars. Measures: n, p, IR, p/n, N1, N3, unsafe
# minority share, F1. Writes results/subgroup/ and manuscript figures subgroup_*.pdf.

library(ggplot2)
for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f)

out_dir <- file.path("results", "subgroup")
fig_dir <- file.path("submissions", "Journal of Machine Learning Research", "manuscript", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

main_methods <- c("cccd_rbf_p", "cccd_rbf_rw", "cccd_hinge_p", "cccd_hinge_rw", "pcccd", "rwcccd",
                  "glvq", "gmlvq", "protonam", "mars", "polyclass", "kan", "rbf_mars")
per_repeat <- read.csv(file.path("results", "full", "metrics_per_repeat.csv"), check.names = FALSE)
m <- average_repeats(per_repeat, main_methods)
R <- per_dataset_overall_rank(m)
method_order <- names(sort(colMeans(R)))

# 1. Measures (cached) ---------------------------------------------------------------------------
meas_file <- file.path(out_dir, "measures.csv")
if (file.exists(meas_file)) {
  meas <- read.csv(meas_file)
} else {
  sets <- load_benchmark()[rownames(R)]
  t0 <- Sys.time()
  meas <- do.call(rbind, lapply(seq_along(sets), function(i) {
    v <- data_measures(sets[[i]])
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("[%s] %3d/%d (%.0f%%) %-32s elapsed %.1f min, ETA %.1f min\n", format(Sys.time(), "%H:%M:%S"),
                i, length(sets), 100 * i / length(sets), names(sets)[i], el, el / i * (length(sets) - i)))
    data.frame(dataset = names(sets)[i], t(v))
  }))
  write.csv(meas, meas_file, row.names = FALSE)
}
meas <- meas[match(rownames(R), meas$dataset), ]
stopifnot(identical(meas$dataset, rownames(R)))

# 2. Outcomes and tests ----------------------------------------------------------------------------
outcomes <- list(O1 = R[, "cccd_rbf_p"], O2 = R[, "cccd_rbf_p"] - R[, "rbf_mars"])
measure_names <- c("n", "p", "IR", "p_over_n", "N1", "N3", "unsafe", "F1")
measure_labels <- list(n = "n", p = "p", IR = "IR", p_over_n = "p/n", N1 = "N1", N3 = "N3",
                       unsafe = "Unsafe minority share", F1 = "F1")
# Pre-specified directions ("+" = outcome gets larger, i.e. worse; "none" = exploratory).
hyp <- list(O1 = list(n = "none", p = "+", IR = "none", p_over_n = "+", N1 = "+", N3 = "+", unsafe = "+", F1 = "none"),
            O2 = list(n = "none", p = "+", IR = "-", p_over_n = "+", N1 = "+", N3 = "+", unsafe = "+", F1 = "none"))
tests <- subgroup_tests(meas, outcomes, measure_names, hyp)
write.csv(tests, file.path(out_dir, "spearman_tests.csv"), row.names = FALSE)
print(tests, digits = 3)

fmt_p <- function(p) ifelse(p < 0.001, "$<0.001$", sprintf("%.3f", p))
hyp_txt <- function(h) c("+" = "worse", "-" = "better", none = "none")[h]
tt <- data.frame(Measure = unname(unlist(measure_labels[measure_names])),
                 `H (rank)` = hyp_txt(unlist(hyp$O1[measure_names])),
                 `rho (rank)` = sprintf("%.2f", tests$rho[tests$outcome == "O1"]),
                 `Holm p (rank)` = fmt_p(tests$p_holm[tests$outcome == "O1"]),
                 `H (vs RBF-MARS)` = hyp_txt(unlist(hyp$O2[measure_names])),
                 `rho (vs RBF-MARS)` = sprintf("%.2f", tests$rho[tests$outcome == "O2"]),
                 `Holm p (vs RBF-MARS)` = fmt_p(tests$p_holm[tests$outcome == "O2"]), check.names = FALSE)
names(tt) <- c("Measure", "Hyp.", "$\\rho$", "Holm $p$", "Hyp.", "$\\rho$", "Holm $p$")
tt$Measure <- sub("Unsafe minority share", "Unsafe minority", tt$Measure)
write_latex_table(tt, file.path("submissions", "Journal of Machine Learning Research", "manuscript", "tables",
                                "subgroup_tests.tex"),
  caption = paste("Pre-specified subgroup analysis: Spearman correlation over the 134 data sets between each",
                  "data characteristic and (left) the overall rank of CCCD-RBF (P) on the data set, (right)",
                  "its overall rank minus that of RBF-MARS. Positive $\\rho$ means the method does worse as",
                  "the measure grows. Hyp.: direction stated before the analysis (worse, better, or none for",
                  "exploratory measures). Holm's correction over all 16 tests."),
  label = "tab:subgroup_tests", align = "lcrrcrr", source = "run_subgroup.R from results/full",
  header = "& \\multicolumn{3}{c}{Overall rank} & \\multicolumn{3}{c}{Rank minus RBF-MARS} \\\\ \\cmidrule(lr){2-4} \\cmidrule(lr){5-7}")

# 3. Tertile groups: average ranks of all methods and Friedman test per group -----------------------
grp <- do.call(rbind, lapply(measure_names, function(v) {
  g <- tertile_group(meas[[v]])
  do.call(rbind, lapply(levels(g), function(l) {
    Rg <- R[g == l, , drop = FALSE]
    data.frame(measure = v, group = l, n_sets = nrow(Rg), lower = min(meas[[v]][g == l]),
               upper = max(meas[[v]][g == l]), friedman_p = stats::friedman.test(Rg)$p.value,
               t(round(colMeans(Rg), 3)), check.names = FALSE)
  }))
}))
write.csv(grp, file.path(out_dir, "group_average_ranks.csv"), row.names = FALSE)
print(grp[, c("measure", "group", "n_sets", "cccd_rbf_p", "mars", "polyclass", "rbf_mars", "kan")], digits = 3)
# rank of the main method within each group (1 = best average among the 13)
grp$main_position <- apply(grp[, main_methods], 1, function(r) rank(r)[["cccd_rbf_p"]])
write.csv(grp, file.path(out_dir, "group_average_ranks.csv"), row.names = FALSE)

# 4. Figures -----------------------------------------------------------------------------------------
# Main text: the main method, the four strongest competitors (overall ranks 2-5) and the P-CCCD
# classifier (same balls); ranks still among all 13 methods. All methods: supplementary figures.
show <- c("cccd_rbf_p", "mars", "polyclass", "rbf_mars", "kan", "pcccd")
show_cols <- c("#C0392B", "#0072B2", "#009E73", "#E69F00", "#CC79A7", "#7F7F7F")
g0 <- plot_subgroup_trend(R, meas, c("N1", "N3", "unsafe", "F1", "n", "p", "IR", "p_over_n"),
                          measure_labels, show, show_cols)
ggsave(file.path(fig_dir, "subgroup_trend.pdf"), g0, width = 8.5, height = 5.8)

# Supplementary: all 13 methods per group, and the continuous view.
supp_dir <- file.path("submissions", "Journal of Machine Learning Research", "manuscript", "supplementary")
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
g1 <- plot_subgroup_boxes(R, meas, c("n", "p", "IR", "p_over_n"), measure_labels, method_order)
ggsave(file.path(supp_dir, "subgroup_size_all_methods.pdf"), g1, width = 10, height = 11)
g2 <- plot_subgroup_boxes(R, meas, c("N1", "N3", "unsafe", "F1"), measure_labels, method_order)
ggsave(file.path(supp_dir, "subgroup_overlap_all_methods.pdf"), g2, width = 10, height = 11)
g3 <- plot_subgroup_scatter(meas, outcomes$O1, measure_names, measure_labels, tests, "O1",
                            "Overall rank of CCCD-RBF (P) on the data set")
ggsave(file.path(supp_dir, "subgroup_scatter_rank.pdf"), g3, width = 10, height = 5)
g4 <- plot_subgroup_scatter(meas, outcomes$O2, measure_names, measure_labels, tests, "O2",
                            "Rank of CCCD-RBF (P) minus rank of RBF-MARS")
ggsave(file.path(supp_dir, "subgroup_scatter_vs_rbfmars.pdf"), g4, width = 10, height = 5)
cat("Done.\n")
