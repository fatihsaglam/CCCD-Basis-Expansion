# Bridge competitor: RBF-MARS. Same Gaussian bases and the same MARS-type selection
# (Rao-score forward pass, GCV backward pass, logistic fit) as the proposed CCCD-RBF, but the
# centres come from k-means on all training points (no class information) and the widths from
# the usual nearest-centre heuristic times a multiplier grid. The only difference to the
# proposed method is therefore where centres and widths come from (in the spirit of OLS-RBF,
# Chen, Cowan & Grant 1991, IEEE TNN 2(2), 302-309).
#
# Candidates: n_centers k-means centres x length(width_mult) widths
# (sigma_c = nearest other centre distance x multiplier).

fit_rbf_mars <- function(x, y, minority, n_centers = NULL, width_mult = c(0.5, 1, 2),
                         max_terms = 40, d = 3, lambda = 1e-6, seed = 1,
                         class_weight = c("none", "balanced")) {
  class_weight <- match.arg(class_weight)
  dd <- check_xy(x, y, minority)
  st <- standardize_fit(dd$x)
  z <- standardize_apply(dd$x, st)
  n <- nrow(z)
  if (is.null(n_centers)) n_centers <- min(50, max(2, floor(n / 10)))
  n_centers <- min(n_centers, nrow(unique(z)))
  set.seed(seed)
  km <- stats::kmeans(z, centers = n_centers, nstart = 5, iter.max = 100)
  C <- km$centers
  Dc <- sqrt(sq_dist(C, C)); diag(Dc) <- Inf
  sigma <- apply(Dc, 1, min)
  sigma[!is.finite(sigma)] <- 1
  balls <- list(
    centers = C[rep(seq_len(nrow(C)), times = length(width_mult)), , drop = FALSE],
    radii   = as.vector(outer(sigma, width_mult)),
    class   = rep("none", nrow(C) * length(width_mult)),
    source  = "kmeans"
  )
  fit <- cccd_basis_fit(dd$x, dd$y, basis = "rbf", minority = minority, max_terms = max_terms,
                        d = d, lambda = lambda, balls = balls, class_weight = class_weight)
  new_competitor("rbf_mars", fit = fit, n_centers = n_centers, width_mult = width_mult,
                 minority = minority, levels = levels(dd$y))
}

predict.rbf_mars_fit <- function(object, newdata, ...) predict(object$fit, newdata, type = "prob")
