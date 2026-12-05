# MARS-type stepwise basis selection for logistic regression: Rao-score forward pass, GCV backward pass.

# Optional case weights wt (default 1) give the weighted deviance.
binomial_deviance <- function(y, p, wt = 1) {
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  -2 * sum(wt * (y * log(p) + (1 - y) * log(1 - p)))
}

# Case weights. "none": all 1. "balanced": each class gets half of the total weight,
# wt_i = n / (2 n_class(i)), so the weights average to 1 and the weighted log-likelihood treats
# both classes equally (the population analogue of a balanced class prior).
class_weights <- function(y01, scheme = c("none", "balanced")) {
  scheme <- match.arg(scheme)
  n <- length(y01)
  if (scheme == "none") return(rep(1, n))
  n1 <- sum(y01 == 1); n0 <- n - n1
  ifelse(y01 == 1, n / (2 * n1), n / (2 * n0))
}

# Solve A x = b for a symmetric positive semi-definite A. Plain solve() first; if A is numerically
# singular, add a ridge relative to the scale of A (1e-8, then 1e-6 of its largest diagonal entry),
# and as a last resort use the Moore-Penrose inverse. Results are unchanged whenever solve() works.
stable_solve <- function(A, b) {
  out <- tryCatch(solve(A, b), error = function(e) NULL)
  if (!is.null(out)) return(out)
  s <- max(abs(diag(A)), 1)
  for (eps in c(1e-8, 1e-6)) {
    out <- tryCatch(solve(A + diag(eps * s, nrow = nrow(A)), b), error = function(e) NULL)
    if (!is.null(out)) return(out)
  }
  sv <- svd(A)
  d <- ifelse(sv$d > max(dim(A)) * max(sv$d) * .Machine$double.eps, 1 / sv$d, 0)
  sv$v %*% (d * crossprod(sv$u, b))
}

# Logistic regression by IRLS with a small ridge penalty (intercept = first column, unpenalized).
fit_logistic_ridge <- function(X, y, lambda = 1e-6, maxit = 100, tol = 1e-9, beta_start = NULL,
                               wt = NULL) {
  X <- as.matrix(X)
  p <- ncol(X)
  if (is.null(wt)) wt <- rep(1, length(y))
  pen <- c(0, rep(lambda, p - 1))
  beta <- if (is.null(beta_start)) c(stats::qlogis(sum(wt * y) / sum(wt)), rep(0, p - 1)) else beta_start
  # Penalized deviance (the objective IRLS minimizes)
  pdev <- function(b) binomial_deviance(y, stats::plogis(drop(X %*% b)), wt) + sum(pen * b^2)
  dev_old <- pdev(beta)
  converged <- FALSE
  for (it in seq_len(maxit)) {
    eta <- drop(X %*% beta)
    mu <- stats::plogis(eta)
    w <- pmax(mu * (1 - mu), 1e-10)
    zw <- eta + (y - mu) / w
    w <- w * wt
    A <- crossprod(X, X * w) + diag(pen, nrow = p)
    beta_new <- drop(stable_solve(A, crossprod(X, w * zw)))
    dev <- pdev(beta_new)
    # Step halving (as in glm.fit): never accept a step that increases the objective
    halvings <- 0
    while ((!is.finite(dev) || dev > dev_old + 1e-10 * (abs(dev_old) + 1)) && halvings < 30) {
      beta_new <- (beta_new + beta) / 2
      dev <- pdev(beta_new)
      halvings <- halvings + 1
    }
    beta <- beta_new
    if (abs(dev_old - dev) < tol * (abs(dev) + 0.1)) { converged <- TRUE; break }
    dev_old <- dev
  }
  mu <- stats::plogis(drop(X %*% beta))
  list(coef = beta, fitted = mu, deviance = binomial_deviance(y, mu, wt),
       iter = it, converged = converged)
}

# Rao score statistic S_k = (phi_k' r)^2 / (phi_k' W phi_k), where phi_k is candidate k
# orthogonalized (W-weighted) against the current model columns X.
score_candidates <- function(X, B, y, mu, lambda = 1e-6, wt = NULL) {
  if (is.null(wt)) wt <- rep(1, length(y))
  w <- pmax(mu * (1 - mu), 1e-10) * wt   # floor: weights vanish under (quasi-)separation
  r <- (y - mu) * wt
  pen <- c(0, rep(lambda, ncol(X) - 1))
  A <- crossprod(X, X * w) + diag(pen, nrow = ncol(X))
  rhs <- crossprod(X, B * w)
  G <- stable_solve(A, rhs)
  Bt <- B - X %*% G
  num <- drop(crossprod(Bt, r))^2
  den <- colSums(Bt^2 * w)
  ref <- colSums(B^2 * w)
  S <- num / den
  S[!is.finite(S) | den <= 1e-8 * (ref + 1e-12)] <- 0
  S
}

# Forward pass: start from the intercept, add the candidate with the largest Rao score.
# exclude: optional logical vector over the columns of B; excluded columns are never selected.
forward_select <- function(B, y, max_terms = 40, lambda = 1e-6, min_score = 1e-8, wt = NULL,
                           exclude = NULL) {
  n <- nrow(B)
  X <- matrix(1, n, 1)
  fit <- fit_logistic_ridge(X, y, lambda, wt = wt)
  selected <- integer(0)
  path <- data.frame(step = 0L, term = NA_character_, score = NA_real_, deviance = fit$deviance)
  while (length(selected) < min(max_terms, ncol(B))) {
    S <- score_candidates(X, B, y, fit$fitted, lambda, wt = wt)
    S[selected] <- -Inf
    if (!is.null(exclude)) S[exclude] <- -Inf
    k <- which.max(S)
    if (!is.finite(S[k]) || S[k] <= min_score) break
    selected <- c(selected, k)
    X <- cbind(X, B[, k])
    fit <- fit_logistic_ridge(X, y, lambda, beta_start = c(fit$coef, 0), wt = wt)
    path <- rbind(path, data.frame(step = length(selected), term = colnames(B)[k],
                                   score = S[k], deviance = fit$deviance))
  }
  list(selected = selected, path = path)
}

# GCV = Dev / (n (1 - C/n)^2), C = 1 + (1 + d) M. With case weights averaging 1 (see
# class_weights), Dev is the weighted deviance and n stays the number of observations.
gcv_criterion <- function(dev, n, M, d = 3) {
  C <- 1 + (1 + d) * M
  ifelse(C >= n, Inf, dev / (n * (1 - C / n)^2))
}

# Backward pass: repeatedly drop the term whose removal increases deviance least;
# return the subset with minimum GCV.
# maxit caps the IRLS iterations of the candidate refits (warm-started from the current model):
# deviances only need to be accurate enough to rank which term to drop, and near-separated
# subsets otherwise need many iterations. The chosen model is refitted to convergence afterwards.
backward_prune <- function(B, y, selected, d = 3, lambda = 1e-6, maxit = 25, wt = NULL) {
  n <- nrow(B)
  fit_sub <- function(idx, start = NULL)
    fit_logistic_ridge(cbind(1, B[, idx, drop = FALSE]), y, lambda, maxit = maxit, beta_start = start,
                       wt = wt)
  current <- selected
  fit <- fit_sub(current)
  dev <- fit$deviance
  subsets <- list(current)
  path <- data.frame(M = length(current), dropped = NA_character_, deviance = dev,
                     gcv = gcv_criterion(dev, n, length(current), d))
  while (length(current) > 0) {
    fits <- lapply(seq_along(current), function(j) fit_sub(current[-j], fit$coef[-(j + 1)]))
    devs <- vapply(fits, `[[`, numeric(1), "deviance")
    j <- which.min(devs)
    fit <- fits[[j]]
    dropped <- colnames(B)[current[j]]
    current <- current[-j]
    subsets[[length(subsets) + 1]] <- current
    path <- rbind(path, data.frame(M = length(current), dropped = dropped, deviance = devs[j],
                                   gcv = gcv_criterion(devs[j], n, length(current), d)))
  }
  best <- which.min(path$gcv)
  list(selected = subsets[[best]], path = path, subsets = subsets, best = best)
}
