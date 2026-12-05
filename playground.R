# Exploration: 2 x 2 CCCD basis expansion variants on the banana data (contour plots only, no CV).

library(rcccd)
library(ggplot2)
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

# ---- Data -------------------------------------------------------------------
dat <- load_banana()
x <- dat$x
y <- dat$y
minority <- dat$minority          # least frequent class ("positive" in banana)
table(y)

# ---- Cover balls (one CCCD fit per source, shared by both basis types) ----------
set.seed(2026)
st <- standardize_fit(x)
z <- standardize_apply(x, st)
balls <- list(pcccd  = get_cccd_balls(z, y, "pcccd"),
              rwcccd = get_cccd_balls(z, y, "rwcccd"))
lapply(balls, function(b) table(b$class))

# ---- Fit the 2 x 2 family -----------------------------------------------------
src_lab <- c(pcccd = "P-CCCD", rwcccd = "RW-CCCD")
bas_lab <- c(hinge = "ball-hinge", rbf = "RBF")
variant_label <- function(m) sprintf("%s, %s balls (%d terms)", bas_lab[m$basis],
                                     src_lab[m$ball_source], length(m$selected))

fits <- list()
for (bas in c("hinge", "rbf")) for (src in c("pcccd", "rwcccd")) {
  m <- cccd_basis_fit(x, y, basis = bas, minority = minority, balls = balls[[src]])
  fits[[paste(src, bas, sep = "_")]] <- m
  cat("\n==", variant_label(m), "==\n"); print(m)
}
models <- setNames(fits, vapply(fits, variant_label, character(1)))

# ---- Diagnostics -----------------------------------------------------------------
# IRLS must converge and the forward deviance must decrease at every step;
# far_field_p = prediction far from the data for RBF / inner-hinge terms.
do.call(rbind, lapply(models, selection_diagnostics))

# ---- Selected terms (majority-ball "carving" = majority balls with negative coef) ----
lapply(models, terms_table)
lapply(models, function(m) table(m$terms$class, sign(m$terms$coef), dnn = c("class", "sign")))

# ---- Forward and backward paths ------------------------------------------------------
lapply(models, function(m) m$forward_path)
lapply(models, function(m) m$backward_path[, c("M", "deviance", "gcv")])

# Deviance along the backward path with the size chosen by GCV (d = 3)
bpath <- do.call(rbind, lapply(names(models), function(nm) {
  bp <- models[[nm]]$backward_path
  data.frame(model = nm, M = bp$M, deviance = bp$deviance, chosen = bp$M == length(models[[nm]]$selected))
}))
ggplot(bpath, aes(M, deviance)) +
  geom_line() +
  geom_point(data = subset(bpath, chosen), colour = "red", size = 2) +
  facet_wrap(~ model, scales = "free") +
  labs(x = "Number of terms (M)", y = "Deviance", title = "Backward path; red = GCV choice (d = 3)") +
  theme_minimal()

# ---- Contour plots --------------------------------------------------------------
classifiers <- list(
  "P-CCCD classifier"  = cccd_rule_fit(x, y, minority = minority, balls = balls$pcccd),
  "RW-CCCD classifier" = cccd_rule_fit(x, y, minority = minority, balls = balls$rwcccd)
)
p_all <- plot_contour_panels(
  c(classifiers, models), x, y, minority, ncol = 2,
  title = "Banana: ball-hinge and CCCD-RBF bases from P-CCCD and RW-CCCD balls",
  subtitle = "Thick line: p = 0.5. Green: cover balls (all minority balls for classifiers, selected balls for models)"
)
print(p_all)
ggsave("figures/banana_2x2_contours.png", p_all, width = 10, height = 14, dpi = 150, bg = "white")

# ---- GCV cost d: sensitivity of the chosen size (no new selection, paths reused) ----
d_grid <- c(3, 6, 10)
d_models <- list()
for (key in c("pcccd_rbf", "rwcccd_rbf")) for (dd in d_grid) {
  m <- cccd_basis_reselect(fits[[key]], x, y, d = dd)
  d_models[[sprintf("%s, %s balls, d = %d (%d terms)", bas_lab[m$basis], src_lab[m$ball_source],
                    dd, length(m$selected))]] <- m
}
do.call(rbind, lapply(d_models, selection_diagnostics))
p_d <- plot_contour_panels(d_models, x, y, minority, ncol = length(d_grid),
                           title = "Banana: GCV cost d for the CCCD-RBF variants")
print(p_d)
ggsave("figures/banana_rbf_gcv_d.png", p_d, width = 15, height = 10, dpi = 150, bg = "white")

# ---- Split-sample inference (balls + selection on half A, Firth refit on half B) ----------
# Ball k multiplies the minority odds by exp(beta_k) at its centre (phi_k = 1); the factor fades
# towards the boundary (RBF) or stops at it (inner ball-hinge). Valid conditional on the
# selection, because half B was not used to build or select the terms.
library(patchwork)
inf_cfg <- list(c("rwcccd", "rbf", "RW-CCCD balls + RBF"),
                c("rwcccd", "hinge", "RW-CCCD balls + inner ball-hinge"),
                c("pcccd", "rbf", "P-CCCD balls + RBF"))
infs <- lapply(inf_cfg, function(cf) cccd_split_inference(x, y, cf[1], cf[2], minority = minority, seed = 2026))
for (i in seq_along(infs)) { cat("\n==", inf_cfg[[i]][3], "==\n"); print(infs[[i]]) }
p_inf <- wrap_plots(lapply(seq_along(infs), function(i) {
  tab <- infs[[i]]$table; k <- tab$kind %in% c("rbf", "inner")
  plot_split_inference(infs[[i]], x, y, or_limit = 1e4,
                       title = sprintf("(%s) %s: %d of %d terms significant", letters[i], inf_cfg[[i]][3],
                                       sum(tab$p_adj[k] < 0.05, na.rm = TRUE), sum(k)))
}), ncol = 1, guides = "collect") +
  plot_annotation(
    title = "Banana: split-sample inference (balls and selection on half A, Firth refit on half B)",
    subtitle = paste("Colour: odds ratio at the ball centre, exp(beta) on half B (log scale, capped at 1e4).",
                     "Solid: Holm-adjusted p < 0.05 (sandwich HC3 Wald). Black line: p = 0.5 of the half-B model.",
                     "Outer-hinge terms are not drawn.", sep = "\n"))
print(p_inf)
ggsave("figures/banana_split_inference.png", p_inf, width = 9, height = 17, dpi = 150, bg = "white")

# ---- Property checks (theory notes P2-P5; submissions/Journal of Machine Learning Research/manuscript/theory_notes.md) ----
sets <- load_benchmark("data/datasets_binary.rds"); s <- sets[["yeast2"]]; X <- as.matrix(s$x); y01 <- as_y01(s$y, s$minority)
## P1/P2: far-field prediction equals plogis(beta0) for RBF and inner-hinge models
for (b in c("rbf","hinge")) { set.seed(1); f <- cccd_basis_fit(X, s$y, "pcccd", b, minority = s$minority)
  far <- matrix(colMeans(X) + 1e3 * apply(X, 2, sd), 1); colnames(far) <- colnames(X)
  kinds <- table(f$terms$kind)
  cat(sprintf("P2 %-5s: p(far)=%.6f plogis(b0)=%.6f | term kinds: %s\n", b, predict(f, far), plogis(f$coef[1]), paste(names(kinds), kinds, collapse=" "))) }
## P3: pure P-CCCD ball, inner hinge vs RBF, coefficient as ridge -> 0
st <- standardize_fit(X); Z <- standardize_apply(X, st); balls <- get_cccd_balls(Z, s$y, "pcccd")
k <- which(balls$class == s$minority)[which.max(balls$radii[balls$class == s$minority])]
rho <- sqrt(colSums((t(Z) - balls$centers[k, ])^2)) / balls$radii[k]
cat("P3 min rho over majority points:", min(rho[y01 == 0]), " minority points inside:", sum(rho[y01==1] < 1), "\n")
for (lam in 10^c(-2,-4,-6,-8,-10)) {
  bh <- fit_logistic_ridge(cbind(1, pmax(1 - rho, 0)), y01, lam, maxit = 500)$coef[2]
  br <- fit_logistic_ridge(cbind(1, exp(-rho^2/2)), y01, lam, maxit = 500)$coef[2]
  cat(sprintf("   lambda=%.0e  hinge coef=%9.2f  rbf coef=%7.3f\n", lam, bh, br)) }
## P4: Gaussian case: score statistic ranking equals RSS-reduction ranking
set.seed(2); n <- 200; Xc <- cbind(1, matrix(rnorm(n*2), n)); Bc <- matrix(rnorm(n*30), n); yy <- rnorm(n)
b <- qr.solve(Xc, yy); r <- yy - Xc %*% b
Bt <- Bc - Xc %*% qr.solve(Xc, Bc); S <- colSums(Bt * c(r))^2 / colSums(Bt^2)
dRSS <- sapply(1:30, function(j) sum(r^2) - sum(lm.fit(cbind(Xc, Bc[, j]), yy)$residuals^2))
cat("P4 max |S - dRSS|:", max(abs(S - dRSS)), " same ranking:", identical(order(S), order(dRSS)), "\n")
## P5: invariance to per-variable affine maps (incl. sign flip)
a <- runif(ncol(X), 0.1, 10) * sample(c(-1, 1), ncol(X), TRUE); bsh <- rnorm(ncol(X), 0, 100)
X2 <- sweep(sweep(X, 2, a, "*"), 2, bsh, "+")
set.seed(1); f1 <- cccd_basis_fit(X, s$y, "pcccd", "rbf", minority = s$minority)
set.seed(1); f2 <- cccd_basis_fit(X2, s$y, "pcccd", "rbf", minority = s$minority)
cat("P5 max |p1 - p2|:", max(abs(predict(f1, X) - predict(f2, X2))), "\n")

# ---- Proposition "Radii of pure balls": rate n0^(-1/p) and the exponential bound ----
set.seed(1)
for (p in c(2, 4)) for (n0 in c(250, 1000, 4000, 16000)) {
  r <- replicate(2000, sqrt(min(rowSums(matrix(rnorm(n0 * p), n0, p)^2))))
  Vp <- pi^(p/2) / gamma(p/2 + 1)
  # bound at confidence 1 - delta, delta = 0.1: t solves t = (log(1/delta) / (c(t) Vp n0))^(1/p), c(t) = min density on B(0,t)
  f <- function(t) t - (log(10) / ((2*pi)^(-p/2) * exp(-t^2/2) * Vp * n0))^(1/p)
  tb <- uniroot(f, c(1e-3, 3))$root
  cat(sprintf("p=%d n0=%5d  P(r > bound) = %.3f (must be <= 0.10)  bound=%.3f  90%% quantile of r=%.3f\n", p, n0, mean(r > tb), tb, quantile(r, .9)))
}
