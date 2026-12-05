# ggplot2 contour plots of P(minority) for 2-D data, with CCCD balls drawn as circles.

make_grid <- function(x, n = 200, pad = 0.05) {
  r1 <- range(x[, 1]); r2 <- range(x[, 2])
  e1 <- diff(r1) * pad; e2 <- diff(r2) * pad
  g <- expand.grid(x1 = seq(r1[1] - e1, r1[2] + e1, length.out = n),
                   x2 = seq(r2[1] - e2, r2[2] + e2, length.out = n))
  colnames(g) <- colnames(x)[1:2]
  g
}

# ---- CCCD classifier as a model object (scaled-distance rule) ----------------------
# Balls are fitted on standardized data; predict() returns the pseudo-probability
# rho_other / (rho_other + rho_minority).
cccd_rule_fit <- function(x, y, source = c("pcccd", "rwcccd"), minority, cccd_args = list(),
                          balls = NULL) {
  source <- match.arg(source)
  if (!minority %in% levels(factor(y))) stop(sprintf("Minority label '%s' not found in y.", minority))
  st <- standardize_fit(x)
  if (is.null(balls)) balls <- get_cccd_balls(standardize_apply(x, st), factor(y), source, cccd_args)
  structure(list(standardization = st, balls = balls[c("centers", "radii", "class", "source")],
                 minority = minority), class = "cccd_rule")
}

predict.cccd_rule <- function(object, newdata, type = "prob", ...) {
  cccd_rule_prob(standardize_apply(newdata, object$standardization), object$balls, object$minority)
}

# Balls drawn in a panel: all minority balls for a CCCD classifier,
# the balls behind the selected terms for a basis-expansion model.
panel_ball_index <- function(model) {
  if (inherits(model, "cccd_rule")) return(which(model$balls$class == model$minority))
  unique(model$terms$ball[!is.na(model$terms$ball)])
}

# Ball outlines on the original scale (a ball in standardized space is an
# axis-aligned ellipse in the original space).
ball_paths <- function(model, n_pts = 60) {
  b <- panel_ball_index(model)
  if (length(b) == 0) return(NULL)
  st <- model$standardization
  th <- seq(0, 2 * pi, length.out = n_pts)
  do.call(rbind, lapply(b, function(k) {
    ctr <- model$balls$centers[k, 1:2] * st$scale[1:2] + st$center[1:2]
    r <- model$balls$radii[k]
    data.frame(ball = k,
               ball_class = ifelse(model$balls$class[k] == model$minority, "minority", "majority"),
               v1 = ctr[1] + r * st$scale[1] * cos(th),
               v2 = ctr[2] + r * st$scale[2] * sin(th))
  }))
}

# Grid predictions for a named list of models (cccd_basis, cccd_rule, or any function
# mapping a grid matrix to P(minority), e.g. a benchmark classifier).
contour_panels_data <- function(models, x, grid_n = 200) {
  g <- make_grid(x, grid_n)
  gm <- as.matrix(g)
  surf <- do.call(rbind, lapply(names(models), function(nm) {
    m <- models[[nm]]
    p <- if (is.function(m)) m(gm) else predict(m, gm, type = "prob")
    data.frame(v1 = g[[1]], v2 = g[[2]], prob = p, panel = nm)
  }))
  balls <- do.call(rbind, lapply(names(models), function(nm) {
    m <- models[[nm]]
    if (is.function(m)) return(NULL)
    bp <- ball_paths(m)
    if (is.null(bp)) NULL else cbind(bp, panel = nm)
  }))
  list(surface = surf, balls = balls)
}

plot_contour_panels <- function(models, x, y, minority, grid_n = 200, show_balls = TRUE,
                                ncol = 2, point_size = 0.6, title = NULL, subtitle = NULL) {
  cd <- contour_panels_data(models, x, grid_n)
  lev <- names(models)
  cd$surface$panel <- factor(cd$surface$panel, levels = lev)
  v <- colnames(x)[1:2]
  pts <- data.frame(v1 = x[, 1], v2 = x[, 2],
                    cls = factor(ifelse(as.character(y) == minority, "minority", "majority"),
                                 levels = c("majority", "minority")))

  p <- ggplot2::ggplot(cd$surface, ggplot2::aes(v1, v2)) +
    ggplot2::geom_raster(ggplot2::aes(fill = prob), interpolate = TRUE) +
    ggplot2::geom_contour(ggplot2::aes(z = prob), breaks = c(0.25, 0.75), colour = "grey30",
                          linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_contour(ggplot2::aes(z = prob), breaks = 0.5, colour = "black", linewidth = 0.8) +
    ggplot2::geom_point(data = pts, ggplot2::aes(v1, v2, colour = cls), size = point_size,
                        alpha = 0.5, inherit.aes = FALSE) +
    ggplot2::scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c",
                                  midpoint = 0.5, limits = c(0, 1), breaks = c(0, 0.5, 1),
                                  name = "P(minority)") +
    ggplot2::scale_colour_manual(values = c(majority = "#1f4e79", minority = "#c0392b"),
                                 name = "Class")
  if (show_balls && !is.null(cd$balls)) {
    cd$balls$panel <- factor(cd$balls$panel, levels = lev)
    cd$balls$ball_class <- factor(cd$balls$ball_class, levels = c("minority", "majority"))
    p <- p + ggplot2::geom_path(data = cd$balls,
                                ggplot2::aes(v1, v2, group = ball, linetype = ball_class),
                                colour = "darkgreen", linewidth = 0.3, inherit.aes = FALSE) +
      ggplot2::scale_linetype_manual(values = c(minority = "solid", majority = "dotted"),
                                     drop = FALSE, name = "Cover ball")
  }
  p + ggplot2::facet_wrap(~ panel, ncol = ncol) +
    ggplot2::coord_cartesian(xlim = range(cd$surface$v1), ylim = range(cd$surface$v2), expand = FALSE) +
    ggplot2::labs(x = v[1], y = v[2], title = title, subtitle = subtitle) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}

# Simulated 2-D sample for the cover-ball illustration of Section 3.2: majority N(0, 1.1^2 I),
# minority = a separated (safe) cluster, a cluster inside the majority, and a few scattered cases.
cover_toy_data <- function(seed = 20261206, n0 = 160) {
  set.seed(seed)
  x0 <- matrix(stats::rnorm(2 * n0, sd = 1.1), ncol = 2)
  x1 <- rbind(cbind(stats::rnorm(20, 2.0, 0.35), stats::rnorm(20, 1.8, 0.35)),
              cbind(stats::rnorm(14, -0.7, 0.45), stats::rnorm(14, -0.6, 0.45)),
              cbind(stats::runif(6, -2, 2), stats::runif(6, -2, 2)))
  x <- rbind(x0, x1); colnames(x) <- c("x1", "x2")
  list(x = x, y = factor(c(rep("majority", n0), rep("minority", nrow(x1)))))
}

# Side-by-side P-CCCD and RW-CCCD cover balls of the minority class (rcccd defaults, raw inputs;
# zero-radius balls dropped as in get_cccd_balls()). Crosses: centres; triangles: minority points.
plot_cover_balls <- function(x, y, minority = "minority", xlim = NULL, ylim = NULL) {
  bl <- list(pcccd = get_cccd_balls(x, y, "pcccd"), rwcccd = get_cccd_balls(x, y, "rwcccd"))
  nb <- vapply(bl, function(b) sum(b$class == minority), integer(1))
  lab <- c(pcccd = sprintf("Pure CCCD: %d balls", nb[["pcccd"]]),
           rwcccd = sprintf("Random-walk CCCD: %d balls", nb[["rwcccd"]]))
  lab <- factor(lab, levels = lab)
  t <- seq(0, 2 * pi, length.out = 120)
  circ <- do.call(rbind, lapply(names(bl), function(s) {
    b <- bl[[s]]; m <- which(b$class == minority)
    do.call(rbind, lapply(m, function(k) data.frame(id = paste(s, k),
      x = b$centers[k, 1] + b$radii[k] * cos(t), y = b$centers[k, 2] + b$radii[k] * sin(t),
      source = lab[[s]])))
  }))
  ctr <- do.call(rbind, lapply(names(bl), function(s) {
    b <- bl[[s]]; m <- b$class == minority
    data.frame(x = unname(b$centers[m, 1]), y = unname(b$centers[m, 2]), source = lab[[s]])
  }))
  pts <- do.call(rbind, lapply(lab, function(l)
    data.frame(x = x[, 1], y = x[, 2], cls = as.character(y), source = l)))
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = circ, ggplot2::aes(x, y, group = id), fill = "#d7301f",
                          alpha = 0.10, colour = "#d7301f", linewidth = 0.35) +
    ggplot2::geom_point(data = pts[pts$cls != minority, ], ggplot2::aes(x, y), colour = "grey55", size = 0.8) +
    ggplot2::geom_point(data = ctr, ggplot2::aes(x, y), shape = 3, size = 2.2, stroke = 0.6) +
    ggplot2::geom_point(data = pts[pts$cls == minority, ], ggplot2::aes(x, y), colour = "#d7301f",
                        shape = 17, size = 1.3) +
    ggplot2::facet_wrap(~source) + ggplot2::coord_equal(xlim = xlim, ylim = ylim) +
    ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(), strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 9))
}
