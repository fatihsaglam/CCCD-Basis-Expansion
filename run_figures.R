# Illustrative figures of the manuscript (not the benchmark; see run_analysis.R for those).
# Writes to <manuscript>/figures.

library(ggplot2)
library(rcccd)
for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f)

fig_dir <- file.path("submissions", "Journal of Machine Learning Research", "manuscript", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Cover balls of P-CCCD and RW-CCCD on a simulated 2-D sample (Figure 1, Section 3.2).
dc <- cover_toy_data()
ggsave(file.path(fig_dir, "cover_balls.pdf"), plot_cover_balls(dc$x, dc$y, xlim = c(-3.1, 3.5), ylim = c(-3, 3.6)),
       width = 6.5, height = 3.3)

# Banana data: split-sample inference of the selected model (CCCD-RBF bases) with P-CCCD balls
# (main method, left) and RW-CCCD balls (right), same split. Figure: for P-CCCD, candidates with
# information count sum_A psi^2 below min_eff_a = 10 are not offered to the selection (Section 5.2); balls
# coloured by the fitted minority probability at their centre. The summary also reports the fits
# without the rule (min_eff_a = 0) for the text.
d <- load_banana()
srcs <- c(pcccd = "P-CCCD", rwcccd = "RW-CCCD")
fits <- expand.grid(source = names(srcs), min_eff_a = c(0, 10), stringsAsFactors = FALSE)
infs_all <- lapply(seq_len(nrow(fits)), function(i)
  cccd_split_inference(d$x, d$y, fits$source[i], "rbf", minority = d$minority, seed = 2026,
                       min_eff_a = fits$min_eff_a[i]))

# Figure: the recommended setting for each source (rule for P-CCCD only; Section 5.5 shows that it
# costs power with RW-CCCD balls).
fig_rows <- which((fits$source == "pcccd" & fits$min_eff_a == 10) | (fits$source == "rwcccd" & fits$min_eff_a == 0))
infs <- infs_all[fig_rows]
names(infs) <- fits$source[fig_rows]
infs <- infs[names(srcs)]                     # P-CCCD left, RW-CCCD right
for (inf in infs) print(inf)
g <- plot_split_inference_panels(infs, srcs[names(infs)], d$x, d$y, colour_by = "prob")
ggsave(file.path(fig_dir, "banana_inference.pdf"), g, width = 11, height = 4.6)

tab <- do.call(rbind, lapply(seq_len(nrow(fits)), function(i)
  cbind(source = fits$source[i], min_eff_a = fits$min_eff_a[i], infs_all[[i]]$table)))
write.csv(tab, file.path("results", "banana_inference_terms.csv"), row.names = FALSE)
summ <- do.call(rbind, lapply(seq_len(nrow(fits)), function(i) {
  inf <- infs_all[[i]]; tb <- inf$table
  sig <- which(tb$p_adj < 0.05)
  data.frame(source = fits$source[i], min_eff_a = fits$min_eff_a[i],
             n_candidates = inf$fit_a$n_candidates, n_excluded_a = inf$fit_a$n_excluded,
             n = nrow(d$x), n_minority = sum(d$y == d$minority),
             n_a = length(inf$idx_a), n_b = length(inf$idx_b), selected = nrow(tb),
             not_estimable = sum(is.na(tb$p_adj)), significant = length(sig),
             significant_minority_balls = sum(tb$ball_class[sig] == "minority"),
             median_radius_sd = stats::median(tb$radius_std),
             intercept_b = inf$coef_b[1], p_far = stats::plogis(inf$coef_b[1]),
             sig_prob_centre_min = min(tb$prob_centre[sig]), sig_prob_centre_max = max(tb$prob_centre[sig]),
             sig_majority_prob_below_001 = sum(tb$ball_class[sig] == "majority" & tb$prob_centre[sig] < 0.01),
             support_eps = inf$support$eps, support_n_outside = inf$support$n_outside,
             support_upper95 = inf$support$upper,
             heldout_ber = inf$heldout$ber, heldout_ber_upper95 = inf$heldout$ber_upper,
             heldout_err_minority = inf$heldout$err_minority, heldout_err_majority = inf$heldout$err_majority)
}))
write.csv(summ, file.path("results", "banana_inference_summary.csv"), row.names = FALSE)
print(summ)
