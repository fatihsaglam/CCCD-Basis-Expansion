# Analysis of the benchmark: average ranks, Friedman / Nemenyi critical difference, pairwise
# comparisons (win/loss, Wilcoxon signed-rank, Bayesian signed-rank test, Bayesian Bradley-Terry) and LaTeX tables.

metric_names <- c("AUC", "Brier", "BalancedBrier", "Gmean", "F1macro", "MCC", "P4", "ACC", "BACC",
                  "ECE", "BalancedECE")
lower_better <- c("Brier", "BalancedBrier", "ECE", "BalancedECE")

# Display names of the methods (used in tables and figures).
method_labels <- c(
  cccd_rbf_p = "CCCD-RBF (P)", cccd_rbf_rw = "CCCD-RBF (RW)", cccd_hinge_p = "CCCD-hinge (P)",
  cccd_hinge_rw = "CCCD-hinge (RW)", cccd_rbf_p_w = "CCCD-RBF (P, weighted)",
  pcccd = "P-CCCD", rwcccd = "RW-CCCD", rwcccd_bal = "RW-CCCD (balanced)", glvq = "GLVQ", gmlvq = "GMLVQ", protonam = "ProtoNAM",
  mars = "MARS", polyclass = "POLYCLASS", kan = "KAN", rbf_mars = "RBF-MARS",
  rbf_mars_w = "RBF-MARS (weighted)"
)
label_of <- function(m) ifelse(m %in% names(method_labels), method_labels[m], m)
metric_labels <- c(AUC = "AUC", Brier = "Brier", BalancedBrier = "Balanced Brier", Gmean = "G-mean",
                   F1macro = "F1 (macro)", MCC = "MCC", P4 = "P4", ACC = "Accuracy",
                   BACC = "Balanced accuracy", ECE = "ECE", BalancedECE = "Balanced ECE")
metric_label_of <- function(x) ifelse(x %in% names(metric_labels), metric_labels[x], x)

# Mean over repeats: one row per data set x method.
average_repeats <- function(per_repeat, methods) {
  d <- per_repeat[per_repeat$method %in% methods, ]
  num <- intersect(c(metric_names, "seconds", "size", "n_errors"), names(d))
  stats::aggregate(d[num], d[c("dataset", "method")], mean)
}

# Ranks within each data set (1 = best; ties get average ranks; a missing value ranks last).
rank_matrix <- function(m, metric) {
  w <- stats::reshape(m[c("dataset", "method", metric)], idvar = "dataset", timevar = "method",
                      direction = "wide")
  X <- as.matrix(w[-1]); colnames(X) <- sub(paste0(metric, "."), "", colnames(X), fixed = TRUE)
  rownames(X) <- w$dataset
  s <- if (metric %in% lower_better) X else -X
  s[is.na(s)] <- Inf
  list(values = X, ranks = t(apply(s, 1, rank)))
}

average_ranks <- function(m, metrics = metric_names) {
  r <- sapply(metrics, function(k) colMeans(rank_matrix(m, k)$ranks))
  r <- cbind(r, Overall = rowMeans(r))
  r[order(r[, "Overall"]), , drop = FALSE]
}

# Nemenyi critical difference (Demsar 2006): q_alpha / sqrt(2) from the studentized range.
nemenyi_cd <- function(k, N, alpha = 0.05)
  stats::qtukey(1 - alpha, k, Inf) / sqrt(2) * sqrt(k * (k + 1) / (6 * N))

# Conover all-pairs post-hoc test after the Friedman test (PMCMRplus), Holm-adjusted over all pairs.
# y: data sets x methods matrix of scores where a LOWER value is better (e.g. ranks); the test
# ranks within each data set. Returns a symmetric k x k matrix of adjusted p-values.
conover_holm <- function(y) {
  ct <- PMCMRplus::frdAllPairsConoverTest(y = y, p.adjust.method = "holm")
  p <- ct$p.value; k <- ncol(y)
  P <- matrix(1, k, k, dimnames = list(colnames(y), colnames(y)))
  for (a in rownames(p)) for (b in colnames(p)) if (!is.na(p[a, b])) P[a, b] <- P[b, a] <- p[a, b]
  P
}

# Conover post-hoc test of one control method against each other method (many-to-one): unadjusted
# Conover p-values of the k - 1 control pairs, Holm-adjusted over these k - 1 comparisons only
# (Fatih, 6 Dec 2026: the hypotheses of the paper concern the main method, not the competitors
# among themselves). Returns a data frame: versus, p_raw, p_holm.
conover_vs_control <- function(y, control = "cccd_rbf_p") {
  ct <- PMCMRplus::frdAllPairsConoverTest(y = y, p.adjust.method = "none")
  p <- ct$p.value
  others <- setdiff(colnames(y), control)
  raw <- vapply(others, function(b) {
    v <- c(if (control %in% rownames(p) && b %in% colnames(p)) p[control, b],
           if (b %in% rownames(p) && control %in% colnames(p)) p[b, control])
    v[!is.na(v)][1]
  }, numeric(1))
  data.frame(versus = others, p_raw = unname(raw), p_holm = stats::p.adjust(unname(raw), "holm"))
}

# Per-data-set ranks for one metric, or (metric = "Overall") the mean rank over all metrics.
block_ranks <- function(m, metric, metrics = metric_names) {
  if (metric != "Overall") return(rank_matrix(m, metric)$ranks)
  Reduce(`+`, lapply(metrics, function(k) rank_matrix(m, k)$ranks)) / length(metrics)
}

# Bayesian signed-rank test with ROPE (Benavoli et al. 2017): Dirichlet process with a pseudo
# observation at 0 (prior strength s). Returns posterior P(left), P(rope), P(right), where
# "right" means x is better than y by more than rope (higher is better unless lower = TRUE).
bayes_signed_rank <- function(x, y, rope = 0.01, lower = FALSE, s = 0.5, n_samples = 20000, seed = 1) {
  z <- x - y
  if (lower) z <- -z
  z <- c(0, z[is.finite(z)])
  n <- length(z)
  S <- outer(z, z, "+")
  A_left <- (S < -2 * rope) * 1; A_right <- (S > 2 * rope) * 1; A_rope <- 1 - A_left - A_right
  set.seed(seed)
  W <- matrix(stats::rgamma(n_samples * n, shape = 1), n_samples, n)
  W[, 1] <- stats::rgamma(n_samples, shape = s)
  W <- W / rowSums(W)
  th <- cbind(left = rowSums((W %*% A_left) * W), rope = rowSums((W %*% A_rope) * W),
              right = rowSums((W %*% A_right) * W))
  win <- table(factor(max.col(th, ties.method = "first"), levels = 1:3))
  stats::setNames(as.numeric(win) / n_samples, c("p_left", "p_rope", "p_right"))
}

# Pairwise comparison of a method against others on several metrics.
pairwise_table <- function(m, method, others, metrics, rope = 0.01) {
  do.call(rbind, lapply(others, function(o) do.call(rbind, lapply(metrics, function(k) {
    a <- m[m$method == method, c("dataset", k)]; b <- m[m$method == o, c("dataset", k)]
    z <- merge(a, b, by = "dataset")
    d <- z[[2]] - z[[3]]; if (k %in% lower_better) d <- -d
    ok <- is.finite(d)
    pw <- suppressWarnings(stats::wilcox.test(z[[2]][ok], z[[3]][ok], paired = TRUE, exact = FALSE)$p.value)
    br <- bayes_signed_rank(z[[2]][ok], z[[3]][ok], rope = rope, lower = k %in% lower_better)
    data.frame(method = method, versus = o, metric = k, wins = sum(d[ok] > 1e-12),
               ties = sum(abs(d[ok]) <= 1e-12), losses = sum(d[ok] < -1e-12), p_wilcoxon = pw,
               p_better = br[["p_right"]], p_rope = br[["p_rope"]], p_worse = br[["p_left"]])
  }))))
}

# Bayesian Bradley-Terry model (Wainer; R package bbtcomp) for one metric: posterior draws of the
# probability that `control` beats each other method on a data set. The repeats of a data set are
# passed as separate rows, so bbtcomp counts small within-data-set differences as ties (local ROPE).
# Returns a data frame of draws, one column per competitor.
bbt_pwin_draws <- function(per_repeat, methods, control, metric, seed = 1) {
  d <- per_repeat[per_repeat$method %in% methods, c("dataset", "rep", "method", metric)]
  w <- stats::reshape(d, idvar = c("dataset", "rep"), timevar = "method", direction = "wide")
  names(w) <- sub(paste0(metric, "."), "", names(w), fixed = TRUE)
  w <- w[stats::complete.cases(w), c("dataset", methods)]
  if (metric %in% lower_better) w[methods] <- -w[methods]          # bbtcomp: higher is better
  fit <- bbtcomp::bbtcomp(tabx = w, dbcol = 1, seed = seed, show_messages = FALSE)
  pw <- as.data.frame(bbtcomp:::get_pwin(fit))
  out <- lapply(setdiff(methods, control), function(o) {
    a <- paste(control, ">", o); b <- paste(o, ">", control)
    if (a %in% names(pw)) pw[[a]] else 1 - pw[[b]]
  })
  stats::setNames(as.data.frame(out), setdiff(methods, control))
}

# Summary of the Bradley-Terry win probabilities of `control` against the others on several
# metrics. Decision by the posterior median and a ROPE of [0.45, 0.55] on the win probability.
bbt_table <- function(per_repeat, methods, control, metrics, rope = c(0.45, 0.55), seed = 1) {
  do.call(rbind, lapply(metrics, function(k) {
    dr <- bbt_pwin_draws(per_repeat, methods, control, k, seed = seed)
    do.call(rbind, lapply(names(dr), function(o) {
      v <- dr[[o]]; med <- stats::median(v)
      data.frame(method = control, versus = o, metric = k, pwin_median = med,
                 pwin_lo = unname(stats::quantile(v, 0.025)), pwin_hi = unname(stats::quantile(v, 0.975)),
                 pwin_min = min(v), pwin_max = max(v),
                 decision = ifelse(med > rope[2], "win", ifelse(med < rope[1], "loss", "equivalent")))
    }))
  }))
}

# Figure: posterior win probabilities of `control` against each competitor, one panel per metric
# (box = 2.5th-97.5th percentile, line = median, whiskers = range of the draws).
bbt_plot <- function(bt, rope = c(0.45, 0.55)) {
  bt$result <- factor(bt$decision, c("loss", "equivalent", "win"),
                      c("Loses", "Practically equivalent", "Wins"))
  bt$panel <- factor(metric_label_of(bt$metric), metric_label_of(unique(bt$metric)))
  bt$key <- paste(bt$metric, bt$versus)
  bt <- bt[order(bt$metric, bt$pwin_median), ]
  bt$key <- factor(bt$key, unique(bt$key))
  labs <- stats::setNames(label_of(bt$versus), as.character(bt$key))
  ggplot2::ggplot(bt, ggplot2::aes(x = key)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = pwin_min, ymax = pwin_max), linewidth = 0.25, width = 0.5) +
    ggplot2::geom_boxplot(ggplot2::aes(ymin = pwin_min, lower = pwin_lo, middle = pwin_median,
                                       upper = pwin_hi, ymax = pwin_max, fill = result),
                          stat = "identity", linewidth = 0.25) +
    ggplot2::geom_hline(yintercept = 0.5, colour = "red") +
    ggplot2::geom_hline(yintercept = rope, colour = "red", linetype = 2) +
    ggplot2::scale_fill_manual(name = NULL, drop = FALSE,
      values = c(Loses = "#d7301f", `Practically equivalent` = "#fdae61", Wins = "#1a9850")) +
    ggplot2::facet_wrap(~ panel, nrow = 1, scales = "free_x") +
    ggplot2::scale_x_discrete(name = NULL, labels = labs) +
    ggplot2::scale_y_continuous(name = "Posterior probability that CCCD-RBF (P) wins",
                                breaks = seq(0, 1, 0.1)) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
                   legend.position = "bottom", strip.background = ggplot2::element_blank())
}

# Critical difference diagram (ggplot): average ranks on an axis, groups not significantly
# different (Nemenyi) joined by bars.
# With pmat (matrix of adjusted pairwise p-values, e.g. conover_holm()) instead of cd, the bars join
# runs of consecutive methods whose pairwise differences are all non-significant at alpha.
cd_diagram <- function(avg_rank, cd = NULL, title = NULL, pmat = NULL, alpha = 0.05) {
  r <- sort(avg_rank); k <- length(r)
  left <- seq_len(k) <= ceiling(k / 2)
  lab <- data.frame(method = label_of(names(r)), rank = as.numeric(r), left = left,
                    y = ifelse(left, -seq_len(k), -(k + 1 - seq_len(k))) * 0.5)
  lab$x_text <- ifelse(lab$left, min(1, floor(min(r))), max(k, ceiling(max(r))))
  same <- function(i, j) {
    if (!is.null(pmat)) { nm <- names(r)[i:j]; all(pmat[nm, nm] >= alpha) } else r[j] - r[i] <= cd
  }
  # maximal cliques of consecutive methods that are not significantly different
  cl <- list()
  for (i in seq_len(k)) {
    j <- max(which(vapply(seq_len(k), function(jj) jj >= i && same(i, jj), logical(1))))
    if (j > i && !any(vapply(cl, function(c) c[1] <= i && c[2] >= j, logical(1)))) cl[[length(cl) + 1]] <- c(i, j)
  }
  bars <- if (length(cl)) data.frame(x = r[sapply(cl, `[`, 1)], xend = r[sapply(cl, `[`, 2)],
                                     y = -0.15 - 0.18 * seq_along(cl)) else NULL
  lo <- floor(min(r)); hi <- ceiling(max(r))
  g <- ggplot2::ggplot() +
    ggplot2::annotate("segment", x = lo, xend = hi, y = 0, yend = 0) +
    ggplot2::annotate("segment", x = lo:hi, xend = lo:hi, y = 0, yend = 0.1) +
    ggplot2::annotate("text", x = lo:hi, y = 0.25, label = lo:hi, size = 3.2) +
    ggplot2::geom_segment(data = lab, ggplot2::aes(x = rank, xend = rank, y = 0, yend = y)) +
    ggplot2::geom_segment(data = lab, ggplot2::aes(x = rank, xend = x_text, y = y, yend = y)) +
    ggplot2::geom_text(data = lab, ggplot2::aes(x = x_text, y = y,
                                                label = sprintf("%s (%.2f)", method, rank),
                                                hjust = ifelse(left, 1.05, -0.05)), size = 3.2)
  if (!is.null(cd)) g <- g +
    ggplot2::annotate("segment", x = lo, xend = lo + cd, y = 0.55, yend = 0.55, linewidth = 0.8) +
    ggplot2::annotate("text", x = lo + cd / 2, y = 0.7, label = sprintf("CD = %.2f", cd), size = 3.2)
  if (!is.null(bars)) g <- g + ggplot2::geom_segment(data = bars, ggplot2::aes(x = x, xend = xend, y = y, yend = y),
                                                     linewidth = 1.6, colour = "grey30")
  g + ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = c(4.5, 4.5))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = 0.3)) +
    ggplot2::labs(title = title) + ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 11))
}

# Polygon diagram of a post-hoc test: the k methods sit on the corners of a regular k-gon, ordered
# clockwise by average rank from the top; an edge joins two methods that are NOT significantly
# different (adjusted p >= alpha); edges of `focus` are drawn in red. Node labels give the average rank.
# pmat is either a k x k matrix of adjusted p-values (all pairs) or the data frame of
# conover_vs_control() (many-to-one: only the edges of `focus` are tested and drawn).
polygon_diagram <- function(avg_rank, pmat, title = NULL, alpha = 0.05, focus = "cccd_rbf_p") {
  r <- sort(avg_rank); k <- length(r); nm <- names(r)
  ang <- pi / 2 - 2 * pi * (seq_len(k) - 1) / k
  nodes <- data.frame(method = nm, x = cos(ang), y = sin(ang), rank = as.numeric(r),
                      label = sprintf("%s\n%.2f", label_of(nm), r))
  nodes$lx <- 1.12 * nodes$x + 0.06 * sign(round(nodes$x, 1)); nodes$ly <- 1.12 * nodes$y
  nodes$hj <- ifelse(nodes$x > 0.1, 0, ifelse(nodes$x < -0.1, 1, 0.5))   # labels point outwards
  nodes$vj <- ifelse(abs(nodes$x) <= 0.1, ifelse(nodes$y > 0, 0, 1), 0.5)
  pr <- utils::combn(k, 2)
  ed <- data.frame(i = pr[1, ], j = pr[2, ])
  if (is.data.frame(pmat)) {
    ed <- ed[nm[ed$i] == focus | nm[ed$j] == focus, , drop = FALSE]
    other <- ifelse(nm[ed$i] == focus, nm[ed$j], nm[ed$i])
    ed <- ed[pmat$p_holm[match(other, pmat$versus)] >= alpha, , drop = FALSE]
  } else ed <- ed[pmat[cbind(nm[ed$i], nm[ed$j])] >= alpha, , drop = FALSE]
  ed$focus <- nm[ed$i] == focus | nm[ed$j] == focus
  ed$x <- nodes$x[ed$i]; ed$y <- nodes$y[ed$i]; ed$xend <- nodes$x[ed$j]; ed$yend <- nodes$y[ed$j]
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = nodes, ggplot2::aes(x, y), fill = NA, colour = "grey80", linewidth = 0.3, linetype = "dotted") +
    ggplot2::geom_segment(data = ed[!ed$focus, ], ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                          colour = "grey60", linewidth = 0.35) +
    ggplot2::geom_segment(data = ed[ed$focus, ], ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                          colour = "#d7301f", linewidth = 0.8) +
    ggplot2::geom_point(data = nodes, ggplot2::aes(x, y, fill = rank), shape = 21, size = 4.2,
                        colour = "black", stroke = 0.3) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(lx, ly, label = label, hjust = hj, vjust = vj,
                                                  fontface = ifelse(method == focus, "bold", "plain")),
                       size = 2.6, lineheight = 0.85) +
    ggplot2::scale_fill_gradient(low = "#1a9850", high = "#f7f7f7", guide = "none") +
    ggplot2::coord_equal(xlim = c(-1.85, 1.85), ylim = c(-1.25, 1.3)) +
    ggplot2::labs(title = title) + ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 10))
}

# Minimal booktabs LaTeX table writer (numbers formatted by the caller).
# header: optional LaTeX lines placed above the column names (e.g. \multicolumn groups).
write_latex_table <- function(df, file, caption, label, align = NULL, size = "small",
                              source = "run_analysis.R from results/full", header = NULL) {
  if (is.null(align)) align <- paste0("l", strrep("r", ncol(df) - 1))
  esc <- function(x) ifelse(grepl("^\\$.*\\$$", x), x, gsub("_", "\\\\_", x))   # math left as is
  # JMLR: number and caption go under the table.
  lines <- c(sprintf("%% Generated by %s; do not edit by hand.", source),
             "\\begin{table}[t]", "\\centering", paste0("\\", size), "\\setlength{\\tabcolsep}{4pt}",
             sprintf("\\begin{tabular}{%s}", align), "\\toprule", header,
             paste0(paste(esc(names(df)), collapse = " & "), " \\\\"), "\\midrule",
             apply(df, 1, function(r) paste0(paste(esc(r), collapse = " & "), " \\\\")),
             "\\bottomrule", "\\end{tabular}",
             sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label), "\\end{table}")
  writeLines(lines, file)
}
