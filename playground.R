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
                                       sum(tab$p_lrt_adj[k] < 0.05, na.rm = TRUE), sum(k)))
}), ncol = 1, guides = "collect") +
  plot_annotation(
    title = "Banana: split-sample inference (balls and selection on half A, Firth refit on half B)",
    subtitle = paste("Colour: odds ratio at the ball centre, exp(beta) on half B (log scale, capped at 1e4).",
                     "Solid: Holm-adjusted LRT p < 0.05. Black line: p = 0.5 of the half-B model.",
                     "Outer-hinge terms are not drawn.", sep = "\n"))
print(p_inf)
ggsave("figures/banana_split_inference.png", p_inf, width = 9, height = 17, dpi = 150, bg = "white")
