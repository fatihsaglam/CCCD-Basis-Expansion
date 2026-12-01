# Competitors: GLVQ and GMLVQ (prototype classifiers with learned prototypes and metric).
# GLVQ: Sato & Yamada (1996), NIPS 8. GMLVQ: Schneider, Biehl & Hammer (2009), Neural
# Computation 21(12), 3532-3561.
#
# Cost: sum_i mu_i with mu_i = (d_J - d_K) / (d_J + d_K), where d_J / d_K is the distance to the
# closest prototype of the correct / a wrong class (identity transfer function). GMLVQ uses
# d(x, w) = ||Omega (x - w)||^2 with a learned Omega (rank q); GLVQ uses the Euclidean distance.
# Minimized by L-BFGS with analytic gradients on standardized data; prototypes initialised by
# k-means within each class. P(minority) = d_maj / (d_min + d_maj) from the closest prototype
# of each class (the same relative-distance form as the CCCD rule).

lvq_init_prototypes <- function(z, y01, n_proto, seed) {
  set.seed(seed)
  W <- NULL; cls <- NULL
  for (cl in c(0L, 1L)) {
    zc <- z[y01 == cl, , drop = FALSE]
    k <- min(n_proto, nrow(zc))
    ctr <- if (k == 1) matrix(colMeans(zc), 1) else
      stats::kmeans(zc, centers = k, nstart = 5, iter.max = 50)$centers
    W <- rbind(W, ctr); cls <- c(cls, rep(cl, k))
  }
  list(W = W, cls = cls)
}

# Closest-prototype distances and indices for the correct (J) and wrong (K) class.
lvq_closest <- function(D, y01, cls) {
  same <- outer(y01, cls, "==")
  DJ <- D; DJ[!same] <- Inf
  DK <- D; DK[same] <- Inf
  J <- max.col(-DJ, ties.method = "first")
  K <- max.col(-DK, ties.method = "first")
  idx <- seq_len(nrow(D))
  list(J = J, K = K, dJ = D[cbind(idx, J)], dK = D[cbind(idx, K)])
}

sq_dist <- function(A, B) pmax(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * A %*% t(B), 0)

fit_gmlvq <- function(x, y, minority, n_proto = 1, metric = c("matrix", "euclidean"),
                      rank = NULL, maxit = 500, seed = 1) {
  metric <- match.arg(metric)
  d <- check_xy(x, y, minority)
  st <- standardize_fit(d$x)
  z <- standardize_apply(d$x, st)
  n <- nrow(z); p <- ncol(z)
  init <- lvq_init_prototypes(z, d$y01, n_proto, seed)
  K <- nrow(init$W)
  learn_omega <- metric == "matrix"
  q <- if (learn_omega) (if (is.null(rank)) p else min(rank, p)) else 0
  Om0 <- if (learn_omega) diag(1, q, p) else NULL
  if (learn_omega && q < p) {
    set.seed(seed)
    Om0 <- t(qr.Q(qr(matrix(stats::rnorm(p * q), p, q))))
  }
  par0 <- c(as.vector(init$W), if (learn_omega) as.vector(Om0))

  unpack <- function(par) {
    W <- matrix(par[seq_len(K * p)], K, p)
    Om <- if (learn_omega) matrix(par[-seq_len(K * p)], q, p) else diag(p)
    list(W = W, Om = Om)
  }
  cache <- new.env()
  evaluate <- function(par) {
    if (!is.null(cache$par) && identical(cache$par, par)) return(cache$out)
    u <- unpack(par)
    zO <- z %*% t(u$Om); wO <- u$W %*% t(u$Om)
    cl <- lvq_closest(sq_dist(zO, wO), d$y01, init$cls)
    s <- cl$dJ + cl$dK + 1e-12
    mu <- (cl$dJ - cl$dK) / s
    aJ <- 2 * cl$dK / s^2
    aK <- -2 * cl$dJ / s^2
    # Gradient w.r.t. prototypes: dd/dw = -2 Lambda (x - w)
    A <- matrix(0, n, K)
    A[cbind(seq_len(n), cl$J)] <- aJ
    A[cbind(seq_len(n), cl$K)] <- A[cbind(seq_len(n), cl$K)] + aK
    G0 <- crossprod(A, z) - colSums(A) * u$W
    Lambda <- crossprod(u$Om)
    gW <- -2 * G0 %*% Lambda
    gOm <- NULL
    if (learn_omega) {
      DJm <- z - u$W[cl$J, , drop = FALSE]
      DKm <- z - u$W[cl$K, , drop = FALSE]
      gOm <- 2 * (crossprod(DJm %*% t(u$Om), aJ * DJm) + crossprod(DKm %*% t(u$Om), aK * DKm))
    }
    cache$par <- par
    cache$out <- list(value = sum(mu), grad = c(as.vector(gW), if (learn_omega) as.vector(gOm)))
    cache$out
  }
  opt <- stats::optim(par0, function(par) evaluate(par)$value, function(par) evaluate(par)$grad,
                      method = "L-BFGS-B", control = list(maxit = maxit))
  u <- unpack(opt$par)
  if (learn_omega) u$Om <- u$Om / sqrt(sum(u$Om^2))   # normalise trace(Lambda) = 1

  new_competitor(if (learn_omega) "gmlvq" else "glvq",
                 prototypes = u$W, prototype_class = init$cls, omega = u$Om,
                 standardization = st, convergence = opt$convergence, cost = opt$value,
                 minority = minority, levels = levels(d$y))
}

fit_glvq <- function(x, y, minority, ...) fit_gmlvq(x, y, minority, metric = "euclidean", ...)

lvq_prob <- function(object, newdata) {
  z <- standardize_apply(newdata, object$standardization)
  D <- sq_dist(z %*% t(object$omega), object$prototypes %*% t(object$omega))
  d_min <- apply(D[, object$prototype_class == 1L, drop = FALSE], 1, min)
  d_maj <- apply(D[, object$prototype_class == 0L, drop = FALSE], 1, min)
  s <- d_min + d_maj
  ifelse(s > 0, d_maj / s, 0.5)
}

predict.gmlvq_fit <- function(object, newdata, ...) lvq_prob(object, newdata)
predict.glvq_fit <- function(object, newdata, ...) lvq_prob(object, newdata)
