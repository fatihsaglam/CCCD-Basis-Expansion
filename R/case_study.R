# Case-study helpers: term tables with in-ball class counts and a one-row summary of a split-sample fit.

# Number of part-A and part-B points of each class inside each selected ball (rho < 1 - tol; the
# nearest other-class point lies on the boundary, rho = 1 up to rounding, and is not counted).
ball_class_counts <- function(inf, x, y, tol = 1e-8) {
  st <- inf$fit_a$standardization
  balls <- inf$fit_a$balls
  ball_id <- inf$table$ball
  z <- standardize_apply(as.matrix(x), st)
  R <- scaled_distance(z, balls$centers[ball_id, , drop = FALSE], balls$radii[ball_id])
  inside <- R < 1 - tol
  is_min <- y == inf$minority
  part <- function(idx) data.frame(
    minority = colSums(inside[idx, , drop = FALSE] & is_min[idx]),
    majority = colSums(inside[idx, , drop = FALSE] & !is_min[idx]))
  a <- part(inf$idx_a); b <- part(inf$idx_b)
  data.frame(in_A_minority = a$minority, in_A_majority = a$majority,
             in_B_minority = b$minority, in_B_majority = b$majority)
}

# Term table of a split-sample fit with in-ball counts, ordered by |beta|.
case_study_terms <- function(inf, x, y) {
  tab <- cbind(inf$table, ball_class_counts(inf, x, y))
  tab[order(-abs(tab$beta)), ]
}

# Significant terms (Holm-adjusted p < alpha), ordered by class (minority first) and centre probability,
# labelled B1, B2, ...
case_significant_terms <- function(terms, alpha = 0.05) {
  s <- terms[!is.na(terms$p_adj) & terms$p_adj < alpha, ]
  s <- s[order(s$ball_class != "minority", -s$prob_centre), ]
  s$label <- paste0("B", seq_len(nrow(s)))
  s
}

# Transposed LaTeX-ready table: one column per ball; rows = centre values of the inputs, then
# radius, odds ratio, centre probability, adjusted p and in-ball counts on part A.
case_ball_table <- function(sig, x, var_labels, digits = 3) {
  f <- function(v) sapply(v, function(u) if (abs(u) >= 1e4 || (abs(u) < 1e-3 && u != 0))
    sprintf("$%s$", sub("e[+]?(-?)0*([0-9]+)", "\\\\times 10^{\\1\\2}", sprintf("%.1e", u))) else
      format(signif(u, digits), big.mark = "", scientific = FALSE, drop0trailing = TRUE))
  vars <- colnames(x)
  ctr <- t(as.matrix(sig[, vars, drop = FALSE]))
  rows <- rbind(
    cbind(var_labels[vars], f(apply(x, 2, stats::median)), matrix(f(ctr), nrow(ctr))),
    c("Class of the ball", "", ifelse(sig$ball_class == "minority", "minority", "majority")),
    c("Radius (SD units)", "", f(sig$radius_std)),
    c("$e^{\\beta}$", "", f(sig$OR)),
    c("\\quad 95\\% CI", "", sprintf("%s, %s", f(sig$OR_lo), f(sig$OR_hi))),
    c("$P(\\text{minority})$ at centre", "", f(sig$prob_centre)),
    c("\\quad 95\\% CI", "", sprintf("%s, %s", f(sig$prob_centre_lo), f(sig$prob_centre_hi))),
    c("Holm-adjusted $p$", "", f(sig$p_adj)),
    c("In ball on A: minority / majority", "", sprintf("%d / %d", sig$in_A_minority, sig$in_A_majority)))
  out <- as.data.frame(rows, stringsAsFactors = FALSE)
  names(out) <- c("", "Median (all data)", sig$label)
  out
}

# Compact table for many balls: one row per ball, no centre values (shown in the profile figure).
case_ball_rows <- function(sig, digits = 3) {
  f <- function(v) sapply(v, function(u) if (abs(u) >= 1e4 || (abs(u) < 1e-3 && u != 0))
    sprintf("$%s$", sub("e[+]?(-?)0*([0-9]+)", "\\\\times 10^{\\1\\2}", sprintf("%.1e", u))) else
      format(signif(u, digits), big.mark = "", scientific = FALSE, drop0trailing = TRUE))
  out <- data.frame(Ball = sig$label, Class = sig$ball_class, `Radius` = f(sig$radius_std),
                    `$e^{\\beta}$` = f(sig$OR),
                    `$P(\\text{minority})$ at centre [95\\% CI]` =
                      sprintf("%s [%s, %s]", f(sig$prob_centre), f(sig$prob_centre_lo), f(sig$prob_centre_hi)),
                    `Holm $p$` = f(sig$p_adj),
                    `In ball on A` = sprintf("%d / %d", sig$in_A_minority, sig$in_A_majority),
                    check.names = FALSE)
  out
}

# Centre profiles: each significant ball's centre as within-data percentiles of every input.
plot_case_profiles <- function(cases) {
  long <- do.call(rbind, lapply(names(cases), function(nm) {
    cs <- cases[[nm]]; sig <- cs$sig; x <- cs$x
    do.call(rbind, lapply(seq_len(nrow(sig)), function(i) {
      pct <- vapply(colnames(x), function(v) mean(x[, v] <= sig[[v]][i]), numeric(1))
      data.frame(case = factor(nm, names(cases)), variable = factor(cs$var_labels[colnames(x)], cs$var_labels[colnames(x)]),
                 percentile = 100 * pct, x_pos = seq_along(pct), ball = sprintf("%s (P = %.2f)", sig$label[i], sig$prob_centre[i]),
                 class = sig$ball_class[i])
    }))
  }))
  ggplot2::ggplot(long, ggplot2::aes(variable, percentile, group = ball, colour = class)) +
    ggplot2::geom_line(linewidth = 0.5) + ggplot2::geom_point(size = 1.2) +
    ggplot2::geom_text(data = long[!duplicated(long[c("case", "ball")], fromLast = TRUE), ],
                       ggplot2::aes(label = sub(" .*", "", ball)), hjust = -0.4, size = 2.6,
                       check_overlap = FALSE, show.legend = FALSE) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = c(0.4, 0.9))) +
    ggplot2::facet_wrap(~ case, scales = "free_x", ncol = 2) +
    ggplot2::scale_colour_manual(values = c(minority = "firebrick", majority = "steelblue"), name = "Ball class") +
    ggplot2::labs(x = NULL, y = "Centre as percentile of the input (%)") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "bottom",
                   plot.margin = ggplot2::margin(5, 5, 5, 30))
}

# One-row summary of a split-sample fit (same fields as the banana summary in run_figures.R).
case_study_summary <- function(inf, name, x, y) {
  tb <- inf$table
  sig <- which(tb$p_adj < 0.05)
  data.frame(dataset = name, source = inf$ball_source, min_eff_a = inf$min_eff_a,
             n = nrow(x), p = ncol(x), n_minority = sum(y == inf$minority),
             n_candidates = inf$fit_a$n_candidates, n_excluded_a = inf$fit_a$n_excluded,
             n_a = length(inf$idx_a), n_b = length(inf$idx_b), selected = nrow(tb),
             not_estimable = sum(is.na(tb$p_adj)), significant = length(sig),
             significant_minority_balls = sum(tb$ball_class[sig] == "minority"),
             median_radius_sd = stats::median(tb$radius_std),
             intercept_b = inf$coef_b[1], p_far = stats::plogis(inf$coef_b[1]),
             support_n_outside = inf$support$n_outside, support_upper95 = inf$support$upper,
             heldout_ber = inf$heldout$ber, heldout_ber_upper95 = inf$heldout$ber_upper)
}

# Faithfulness check (Saralajew et al. 2025: with unconstrained weights a farther prototype can
# outweigh a nearer one). On the part-B points inside the support (max psi >= eps), with the part-B
# refit: how often the ball with the largest contribution |beta_j psi_j(x)| differs from (a) the ball
# whose centre is nearest in the standardised input space and (b) the most activated ball (smallest
# scaled distance rho = d / r); and how often the largest contribution, or the most activated ball's
# contribution, pushes against the class of its own ball (minority ball with beta < 0 or majority
# ball with beta > 0). Terms not estimable on B (NA) are left out.
case_faithfulness <- function(inf, x, eps = 0.05) {
  tb <- inf$table
  ok <- !is.na(tb$beta)
  sel <- inf$fit_a$selected[ok]
  balls <- inf$fit_a$balls
  ball_id <- tb$ball[ok]
  beta <- tb$beta[ok]
  z <- standardize_apply(as.matrix(x)[inf$idx_b, , drop = FALSE], inf$fit_a$standardization)
  Psi <- build_basis(z, balls, inf$basis)[, sel, drop = FALSE]
  inside <- apply(Psi, 1, max) >= eps
  Psi <- Psi[inside, , drop = FALSE]; z <- z[inside, , drop = FALSE]
  contrib <- sweep(Psi, 2, beta, "*")
  top <- max.col(abs(contrib), ties.method = "first")
  most_active <- max.col(Psi, ties.method = "first")
  ctr <- balls$centers[ball_id, , drop = FALSE]
  d2 <- outer(rowSums(z^2), rowSums(ctr^2), "+") - 2 * z %*% t(ctr)
  nearest <- max.col(-d2, ties.method = "first")
  against <- (tb$ball_class[ok] == "minority" & beta < 0) | (tb$ball_class[ok] == "majority" & beta > 0)
  data.frame(n_b = nrow(x[inf$idx_b, , drop = FALSE]), n_in_support = sum(inside), terms = length(beta),
             terms_against_own_class = sum(against),
             top_differs_from_nearest = mean(top != nearest),
             top_differs_from_most_active = mean(top != most_active),
             top_against_own_class = mean(against[top]),
             most_active_against_own_class = mean(against[most_active]))
}
