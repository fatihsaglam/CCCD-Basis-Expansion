# Competitor: RW-CCCD classifier (random walk class cover catch digraph; rcccd package).
# Manukyan & Ceyhan (2016), JMLR 17(189); DeVinney et al. random walk CCCD.
# Fitted on standardized data with rcccd defaults; probabilities from predict(type = "prob"), with
# the zero-radius limit below where rcccd returns 0/0.

fit_rwcccd <- function(x, y, minority, ...) {
  d <- check_xy(x, y, minority)
  st <- standardize_fit(d$x)
  fit <- rcccd::rwcccd_classifier(x = standardize_apply(d$x, st), y = d$y, ...)
  new_competitor("rwcccd", fit = fit, standardization = st,
                 minority = minority, levels = levels(d$y))
}

# rcccd scores class c by 1 / (1 + min_j d(x, c_j) / r_j) and normalises over classes. The random
# walk penalty m * d^p (p = dimension) can make every selected ball of a class have radius 0 (high
# dimension, discrete features); then the ratio is Inf for every class and the probability is 0/0.
# For those points we use the limit of rcccd's own formula when all zero radii equal a common
# eps -> 0: the score of class c tends to eps / d_c, so P(c | x) = (1 / d_c) / sum_k (1 / d_k), with
# d_c the distance to the nearest centre of class c (a class with an exact match gets probability 1,
# split equally if several classes match; a class without balls gets 0).
rwcccd_zero_radius_prob <- function(fit, xs) {
  k <- length(fit$class_names)
  d <- vapply(seq_len(k), function(i) {
    xd <- fit$x_dominant_list[[i]]
    if (nrow(xd) == 0) return(rep(Inf, nrow(xs)))
    apply(rcccd:::cross_dist_cpp(xs, xd), 1, min)
  }, numeric(nrow(xs)))
  d <- matrix(d, nrow(xs), k)
  s <- 1 / d
  exact <- d == 0
  s[rowSums(exact) > 0, ] <- exact[rowSums(exact) > 0, , drop = FALSE] * 1
  p <- s / rowSums(s)
  colnames(p) <- fit$class_names
  p
}

predict.rwcccd_fit <- function(object, newdata, ...) {
  xs <- standardize_apply(newdata, object$standardization)
  p <- predict(object$fit, xs, type = "prob")
  bad <- !is.finite(rowSums(p))
  if (any(bad)) p[bad, ] <- rwcccd_zero_radius_prob(object$fit, xs[bad, , drop = FALSE])
  unname(p[, object$minority])
}
