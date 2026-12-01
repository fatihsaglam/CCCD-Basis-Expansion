# Standardization and extraction of CCCD cover balls (centers, radii, class) from rcccd fits.

standardize_fit <- function(x) {
  x <- as.matrix(x)
  s <- apply(x, 2, stats::sd)
  s[!is.finite(s) | s == 0] <- 1
  list(center = colMeans(x), scale = s)
}

standardize_apply <- function(x, st) {
  x <- as.matrix(x)
  sweep(sweep(x, 2, st$center, "-"), 2, st$scale, "/")
}

# Fit P-CCCD or RW-CCCD on standardized data z and return all cover balls of all classes.
# cccd_args: extra arguments passed to the rcccd classifier (e.g. RW-CCCD tuning).
get_cccd_balls <- function(z, y, source = c("rwcccd", "pcccd"), cccd_args = list()) {
  source <- match.arg(source)
  fun <- switch(source,
                pcccd  = rcccd::pcccd_classifier,
                rwcccd = rcccd::rwcccd_classifier)
  fit <- do.call(fun, c(list(x = z, y = y), cccd_args))

  p <- ncol(z)
  centers <- list(); radii <- list(); cls <- list()
  for (j in seq_along(fit$class_names)) {
    ctr <- matrix(as.numeric(as.matrix(fit$x_dominant_list[[j]])), ncol = p)
    r <- as.numeric(fit$radii_dominant_list[[j]])
    centers[[j]] <- ctr
    radii[[j]] <- r
    cls[[j]] <- rep(as.character(fit$class_names[j]), length(r))
  }
  centers <- do.call(rbind, centers)
  radii <- unlist(radii)
  cls <- unlist(cls)
  keep <- radii > 1e-8                     # drop degenerate (zero-radius) balls
  balls <- list(
    centers = centers[keep, , drop = FALSE],
    radii   = radii[keep],
    class   = cls[keep],
    source  = source,
    fit     = fit
  )
  colnames(balls$centers) <- colnames(z)
  balls
}

# CCCD scaled-distance rule as a pseudo-probability: p = rho_other / (rho_other + rho_minority),
# where rho_c is the minimum scaled distance to the balls of class c (p > 0.5 <=> minority wins).
cccd_rule_prob <- function(z, balls, minority) {
  R <- scaled_distance(z, balls$centers, balls$radii)
  is_min <- balls$class == minority
  r1 <- apply(R[, is_min, drop = FALSE], 1, min)
  r0 <- apply(R[, !is_min, drop = FALSE], 1, min)
  r0 / (r0 + r1)
}
