# Case study (Section 8): split-sample inference of the main method (CCCD-RBF, P-CCCD balls,
# information rule m = 10 on part A) on two benchmark data sets chosen by domain criteria before
# looking at their per-data-set results (NOTES.md, 5 Dec 2026): SAheart (coronary heart disease)
# and pulsar_stars (pulsar candidates). Writes results/case_study/, manuscript tables case_*.tex and
# figure case_profiles.pdf. Fits are cached in results/case_study/*_inference.rds (delete to refit).

library(rcccd)
library(ggplot2)
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)

out_dir <- file.path("results", "case_study")
manuscript <- file.path("submissions", "Journal of Machine Learning Research", "manuscript")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sets <- load_benchmark()
cases <- c("SAheart", "pulsar_stars")
var_labels <- list(
  SAheart = c(sbp = "Systolic blood pressure", tobacco = "Tobacco (kg, cumulative)", ldl = "LDL cholesterol",
              adiposity = "Adiposity", famhist = "Family history (1 = yes)", typea = "Type-A behaviour score",
              obesity = "Obesity (BMI)", alcohol = "Alcohol (current)", age = "Age (years)"),
  pulsar_stars = c(Mean.of.the.integrated.profile = "IP mean",
                   Standard.deviation.of.the.integrated.profile = "IP SD",
                   Excess.kurtosis.of.the.integrated.profile = "IP excess kurtosis",
                   Skewness.of.the.integrated.profile = "IP skewness",
                   Mean.of.the.DM.SNR.curve = "DM-SNR mean", Standard.deviation.of.the.DM.SNR.curve = "DM-SNR SD",
                   Excess.kurtosis.of.the.DM.SNR.curve = "DM-SNR excess kurtosis",
                   Skewness.of.the.DM.SNR.curve = "DM-SNR skewness"))
case_titles <- c(SAheart = "SAheart (coronary heart disease)", pulsar_stars = "pulsar_stars (HTRU2)")

summ <- list(); prof <- list(); faith <- list()
for (nm in cases) {
  s <- sets[[nm]]
  rds <- file.path(out_dir, paste0(nm, "_inference.rds"))
  if (file.exists(rds)) {
    inf <- readRDS(rds)
  } else {
    t0 <- Sys.time()
    cat(sprintf("[%s] %s: n = %d, p = %d, fitting...\n", format(t0, "%H:%M:%S"), nm, nrow(s$x), ncol(s$x)))
    inf <- cccd_split_inference(s$x, s$y, "pcccd", "rbf", minority = s$minority, seed = 2026)
    saveRDS(inf, rds)
    cat(sprintf("[%s] %s done in %.1f min\n", format(Sys.time(), "%H:%M:%S"), nm,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  print(inf)
  terms <- case_study_terms(inf, s$x, s$y)
  write.csv(terms, file.path(out_dir, paste0(nm, "_terms.csv")), row.names = FALSE)
  sig <- case_significant_terms(terms)
  write.csv(sig, file.path(out_dir, paste0(nm, "_significant.csv")), row.names = FALSE)
  summ[[nm]] <- case_study_summary(inf, nm, s$x, s$y)
  faith[[nm]] <- cbind(dataset = nm, case_faithfulness(inf, s$x))
  prof[[case_titles[[nm]]]] <- list(sig = sig, x = s$x, var_labels = var_labels[[nm]])

  # Few balls: transposed table with the centres; many balls: one row per ball (centres in the figure).
  wide <- nrow(sig) > 4
  tab <- if (wide) case_ball_rows(sig) else case_ball_table(sig, s$x, var_labels[[nm]])
  write_latex_table(tab, file.path(manuscript, "tables", sprintf("case_%s.tex", nm)),
    caption = sprintf(paste("Case study, %s: the %d terms of the selected model that are significant",
                            "after Holm's correction on part B (of %d selected on part A). %s",
                            "B1, B2, \\dots\\ are ordered by class and by the fitted minority probability",
                            "at the centre."),
                      gsub("_", "\\\\_", nm), nrow(sig), nrow(terms),
                      if (wide) paste("Centres in Figure~\\ref{fig:case_profiles}. In ball on A: minority / majority",
                                      "observations of part A inside the radius.") else "Centres on the original scale."),
    label = sprintf("tab:case_%s", nm), align = if (wide) "llrrlrr" else paste0("l", strrep("r", ncol(tab) - 1)),
    size = "footnotesize", source = "run_case_study.R from results/case_study")
}
summ <- do.call(rbind, summ)
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
print(summ)
faith <- do.call(rbind, faith)
write.csv(faith, file.path(out_dir, "faithfulness.csv"), row.names = FALSE)
print(faith, digits = 3)
g <- plot_case_profiles(prof)
ggsave(file.path(manuscript, "figures", "case_profiles.pdf"), g, width = 8, height = 4.4)
cat("Done.\n")
