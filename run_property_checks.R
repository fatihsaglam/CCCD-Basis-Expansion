# Numerical checks quoted in Section 4 (Properties) of the manuscript: far-field prediction
# (prop:extrapolation), inner-hinge coefficient on a pure ball as the ridge penalty shrinks
# (prop:separation), radius rate and exponential bound of pure balls (prop:radius).
# Writes results/property_checks/*.csv. Moved from playground.R ("Property checks").

for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
out_dir <- file.path("results", "property_checks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sets <- load_benchmark("data/datasets_binary.rds")
s <- sets[["yeast2"]]; X <- as.matrix(s$x); y01 <- as_y01(s$y, s$minority)

# 1. Far-field prediction: RBF and hinge models at a point 1000 SD away from the mean -------------
far_tab <- do.call(rbind, lapply(c("rbf", "hinge"), function(b) {
  set.seed(1)
  f <- cccd_basis_fit(X, s$y, "pcccd", b, minority = s$minority)
  far <- matrix(colMeans(X) + 1e3 * apply(X, 2, sd), 1); colnames(far) <- colnames(X)
  data.frame(basis = b, p_far = predict(f, far), plogis_b0 = plogis(f$coef[1]),
             n_outer = sum(f$terms$kind == "outer"), n_terms = nrow(f$terms))
}))
print(far_tab, digits = 4)
write.csv(far_tab, file.path(out_dir, "far_field_yeast2.csv"), row.names = FALSE)

# 2. Pure P-CCCD ball: inner hinge vs RBF coefficient as the ridge penalty decreases ---------------
st <- standardize_fit(X); Z <- standardize_apply(X, st); balls <- get_cccd_balls(Z, s$y, "pcccd")
k <- which(balls$class == s$minority)[which.max(balls$radii[balls$class == s$minority])]
rho <- sqrt(colSums((t(Z) - balls$centers[k, ])^2)) / balls$radii[k]
sep_tab <- do.call(rbind, lapply(10^c(-2, -4, -6, -8, -10), function(lam) data.frame(
  lambda = lam,
  hinge_coef = fit_logistic_ridge(cbind(1, pmax(1 - rho, 0)), y01, lam, maxit = 500)$coef[2],
  rbf_coef = fit_logistic_ridge(cbind(1, exp(-rho^2 / 2)), y01, lam, maxit = 500)$coef[2],
  min_rho_majority = min(rho[y01 == 0]))))
print(sep_tab, digits = 4)
write.csv(sep_tab, file.path(out_dir, "separation_yeast2.csv"), row.names = FALSE)

# 3. Radii of pure balls: slope of log r against log n0 and the bound of part 1 (delta = 0.1) -----
set.seed(1)
rad <- do.call(rbind, lapply(c(2, 4), function(p) do.call(rbind, lapply(c(250, 1000, 4000, 16000), function(n0) {
  r <- replicate(2000, sqrt(min(rowSums(matrix(rnorm(n0 * p), n0, p)^2))))
  Vp <- pi^(p / 2) / gamma(p / 2 + 1)
  f <- function(t) t - (log(10) / ((2 * pi)^(-p / 2) * exp(-t^2 / 2) * Vp * n0))^(1 / p)
  tb <- uniroot(f, c(1e-3, 3))$root
  cat(sprintf("p = %d, n0 = %5d done\n", p, n0))
  data.frame(p = p, n0 = n0, mean_log_r = mean(log(r)), bound = tb, exceed = mean(r > tb))
}))))
slopes <- do.call(rbind, lapply(split(rad, rad$p), function(d)
  data.frame(p = d$p[1], slope = unname(coef(lm(mean_log_r ~ log(n0), d))[2]), theory = -1 / d$p[1],
             exceed_min = min(d$exceed), exceed_max = max(d$exceed))))
print(rad, digits = 3); print(slopes, digits = 3)
write.csv(rad, file.path(out_dir, "radius_simulation.csv"), row.names = FALSE)
write.csv(slopes, file.path(out_dir, "radius_slopes.csv"), row.names = FALSE)
cat("Done.\n")
