# Subgroup analysis: data complexity measures, per-data-set overall ranks, tertile groups,
# Spearman tests and figures (pre-specified in NOTES.md, 5 Dec 2026).

# Fisher ratio F1 in the form 1 / (1 + max_j r_j), r_j = (mu1 - mu0)^2 / (s1^2 + s0^2) (Ho and Basu;
# ECoL form): high = no single input separates the classes.
complexity_f1 <- function(z, y01) {
  r <- apply(z, 2, function(v) {
    a <- v[y01 == 1]; b <- v[y01 == 0]
    num <- (mean(a) - mean(b))^2; den <- stats::var(a) + stats::var(b)
    if (!is.finite(den) || den <= 0) if (num > 0) Inf else 0 else num / den
  })
  1 / (1 + max(r))
}

# N1: share of points incident to an edge of the Euclidean minimum spanning tree that joins the
# two classes (Prim's algorithm, O(n^2) memory-free; n <= max_n by stratified subsampling).
complexity_n1 <- function(z, y01, max_n = 3000, seed = 1) {
  if (nrow(z) > max_n) {
    set.seed(seed)
    idx <- unlist(lapply(split(seq_along(y01), y01), function(i)
      i[sample.int(length(i), max(2, round(length(i) * max_n / nrow(z))))]))
    z <- z[idx, , drop = FALSE]; y01 <- y01[idx]
  }
  n <- nrow(z)
  in_tree <- rep(FALSE, n); in_tree[1] <- TRUE
  best <- sqrt(colSums((t(z) - z[1, ])^2)); parent <- rep(1L, n)
  border <- rep(FALSE, n)
  for (step in seq_len(n - 1)) {
    best[in_tree] <- Inf
    j <- which.min(best)
    if (y01[j] != y01[parent[j]]) border[c(j, parent[j])] <- TRUE
    in_tree[j] <- TRUE
    d <- sqrt(colSums((t(z) - z[j, ])^2))
    upd <- !in_tree & d < best
    best[upd] <- d[upd]; parent[upd] <- j
  }
  mean(border)
}

# N3 (leave-one-out 1-NN error) and the unsafe minority share of Napierala and Stefanowski
# (k = 5: minority points with at most 3 minority neighbours = borderline, rare or outlier).
complexity_knn <- function(z, y01, k = 5) {
  nn <- FNN::get.knn(z, k = k)$nn.index
  n3 <- mean(y01[nn[, 1]] != y01)
  same <- rowSums(matrix(y01[nn], nrow(nn)) == 1)
  unsafe <- mean(same[y01 == 1] <= 3)
  c(N3 = n3, unsafe = unsafe)
}

# All measures of one benchmark data set (inputs standardised; constant inputs dropped).
data_measures <- function(s) {
  x <- s$x
  x <- x[, apply(x, 2, function(v) stats::sd(v) > 0), drop = FALSE]
  z <- scale(x)
  y01 <- as.integer(s$y == s$minority)
  tb <- table(y01)
  c(n = nrow(x), p = ncol(s$x), IR = unname(tb[["0"]] / tb[["1"]]), p_over_n = ncol(s$x) / nrow(x),
    N1 = complexity_n1(z, y01), complexity_knn(z, y01), F1 = complexity_f1(z, y01))
}

# Per-data-set overall rank (mean over the metrics of the within-data-set ranks).
per_dataset_overall_rank <- function(m, metrics = metric_names) {
  R <- Reduce(`+`, lapply(metrics, function(k) rank_matrix(m, k)$ranks)) / length(metrics)
  R
}

# Tertile group of a measure (quantiles 1/3 and 2/3 over the data sets).
tertile_group <- function(v) {
  q <- stats::quantile(v, c(1, 2) / 3, names = FALSE)
  factor(ifelse(v <= q[1], "Low", ifelse(v <= q[2], "Medium", "High")), c("Low", "Medium", "High"))
}

# Spearman tests of each measure against each outcome, Holm over all tests.
subgroup_tests <- function(meas, outcomes, measure_names, hypothesis) {
  out <- do.call(rbind, lapply(names(outcomes), function(o) do.call(rbind, lapply(measure_names, function(v) {
    ct <- suppressWarnings(stats::cor.test(meas[[v]], outcomes[[o]], method = "spearman", exact = FALSE))
    data.frame(outcome = o, measure = v, rho = unname(ct$estimate), p = ct$p.value,
               hypothesis = hypothesis[[o]][[v]])
  }))))
  out$p_holm <- stats::p.adjust(out$p, "holm")
  out$agrees <- ifelse(out$hypothesis == "none", NA,
                       (out$hypothesis == "+" & out$rho > 0) | (out$hypothesis == "-" & out$rho < 0))
  out
}

# Fatih's figure: per tertile group, boxplots of the per-data-set overall ranks of all methods
# (ordered by the full-benchmark average rank), with a line through the group means.
plot_subgroup_boxes <- function(R, meas, measure_names, measure_labels, method_order) {
  long <- do.call(rbind, lapply(measure_names, function(v) {
    g <- tertile_group(meas[[v]])
    rng <- tapply(meas[[v]], g, function(u) sprintf("%s-%s", signif(min(u), 3), signif(max(u), 3)))
    lab <- sprintf("%s (%s, N = %d)", levels(g), rng[levels(g)], as.integer(table(g)))
    data.frame(measure = measure_labels[[v]],
               group = factor(rep(lab[as.integer(g)], ncol(R)), lab),
               group_id = rep(as.integer(g), ncol(R)),
               method = factor(rep(label_of(colnames(R)), each = nrow(R)), label_of(method_order)),
               rank = as.vector(R))
  }))
  long$measure <- factor(long$measure, unname(unlist(measure_labels[measure_names])))
  means <- stats::aggregate(rank ~ measure + group + group_id + method, long, mean)
  ggplot2::ggplot(long, ggplot2::aes(method, rank)) +
    ggplot2::geom_boxplot(outlier.size = 0.4, fill = "grey92", linewidth = 0.3) +
    ggplot2::geom_line(data = means, ggplot2::aes(group = 1), colour = "firebrick", linewidth = 0.5) +
    ggplot2::geom_point(data = means, colour = "firebrick", size = 1) +
    ggplot2::facet_wrap(~ measure + group, ncol = 3, labeller = ggplot2::label_wrap_gen(multi_line = FALSE)) +
    ggplot2::labs(x = NULL, y = "Overall rank on the data set (1 = best)") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 6.5),
                   strip.text = ggplot2::element_text(size = 7.5))
}

# Main-text figure: one panel per measure, x = tertile group, boxes of the per-data-set overall ranks
# (ranks among all methods of R) for a few methods side by side, mean ranks as diamonds joined across
# the groups; the main method drawn with a thicker line.
plot_subgroup_trend <- function(R, meas, measure_names, measure_labels, methods_show, colours,
                                main = "cccd_rbf_p", dodge = 0.8) {
  strip <- vapply(measure_names, function(v) {
    q <- stats::quantile(meas[[v]], c(1, 2) / 3, names = FALSE)
    sprintf("%s (cuts %s, %s)", measure_labels[[v]], signif(q[1], 2), signif(q[2], 2))
  }, character(1))
  long <- do.call(rbind, lapply(measure_names, function(v) {
    g <- tertile_group(meas[[v]])
    data.frame(measure = strip[[v]], group = rep(g, length(methods_show)),
               method = factor(rep(label_of(methods_show), each = nrow(R)), label_of(methods_show)),
               rank = as.vector(R[, methods_show]))
  }))
  long$measure <- factor(long$measure, unname(strip))
  means <- stats::aggregate(rank ~ measure + group + method, long, mean)
  means$is_main <- means$method == label_of(main)
  pd <- ggplot2::position_dodge(width = dodge)
  cols <- stats::setNames(colours, label_of(methods_show))
  ggplot2::ggplot(long, ggplot2::aes(group, rank, colour = method, fill = method)) +
    ggplot2::geom_boxplot(position = pd, width = 0.7, alpha = 0.25, outlier.size = 0.3, linewidth = 0.3) +
    ggplot2::geom_line(data = means, ggplot2::aes(group = method, linewidth = is_main), position = pd) +
    ggplot2::geom_point(data = means, shape = 23, size = 1.9, colour = "black", position = pd) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) +
    ggplot2::scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.45), guide = "none") +
    ggplot2::facet_wrap(~ measure, ncol = 4) +
    ggplot2::labs(x = "Third of the data sets", y = "Overall rank on the data set (1 = best, 13 methods)") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "top", strip.text = ggplot2::element_text(size = 7.5)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1), fill = ggplot2::guide_legend(nrow = 1))
}

# Continuous view: outcome against a measure with a loess smoother, one panel per measure.
plot_subgroup_scatter <- function(meas, outcome, measure_names, measure_labels, tests, outcome_name, ylab,
                                  log_measures = c("n", "p", "IR", "p_over_n")) {
  long <- do.call(rbind, lapply(measure_names, function(v) {
    tt <- tests[tests$outcome == outcome_name & tests$measure == v, ]
    data.frame(panel = sprintf("%s: rho = %.2f, Holm p = %.3g", measure_labels[[v]], tt$rho, tt$p_holm),
               x = if (v %in% log_measures) log10(meas[[v]]) else meas[[v]], y = outcome)
  }))
  ggplot2::ggplot(long, ggplot2::aes(x, y)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3,
                        linetype = if (grepl("minus", ylab)) "dashed" else "blank") +
    ggplot2::geom_point(size = 0.8, alpha = 0.6) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = TRUE, colour = "firebrick", linewidth = 0.6) +
    ggplot2::facet_wrap(~ panel, scales = "free_x", ncol = 4) +
    ggplot2::labs(x = "Measure (log10 for n, p, IR, p/n)", y = ylab) +
    ggplot2::theme_bw(base_size = 9) + ggplot2::theme(strip.text = ggplot2::element_text(size = 7))
}
