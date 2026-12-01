# Stratified repeated k-fold cross-validation folds and the logistic-regression screening of data sets.

# Seed with an explicit generator, so folds and fits are identical whatever RNG kind the session
# (or a forked / socket worker) happens to use.
seed_rng <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
}

# Fold ids (rows = observations, columns = repeats). The number of folds is reduced to the minority
# size when the minority class has fewer than k observations, so every test fold contains it.
make_folds <- function(y, k = 5, repeats = 3, seed = 1) {
  y <- factor(y)
  k_eff <- max(2, min(k, min(table(y))))
  seed_rng(seed)
  sapply(seq_len(repeats), function(r) {
    f <- integer(length(y))
    for (cl in levels(y)) {
      i <- which(y == cl)
      f[i] <- sample(rep_len(seq_len(k_eff), length(i)))
    }
    f
  })
}

# Out-of-fold predictions of a method for all repeats (one column per repeat).
oof_predictions <- function(fit_predict, x, y, folds) {
  P <- matrix(NA_real_, nrow(x), ncol(folds))
  for (r in seq_len(ncol(folds))) for (f in sort(unique(folds[, r]))) {
    te <- folds[, r] == f
    P[te, r] <- fit_predict(x[!te, , drop = FALSE], y[!te], x[te, , drop = FALSE])
  }
  P
}

# Screening: plain logistic regression (all variables, IRLS with a tiny ridge only for numerical
# stability, which matters when p >= n), 5-fold stratified CV, metrics on the pooled out-of-fold
# predictions with threshold 0.5.
lr_screen <- function(sets, k = 5, seed = 1, lambda = 1e-6) {
  do.call(rbind, lapply(names(sets), function(nm) {
    s <- sets[[nm]]
    y01 <- as_y01(s$y, s$minority)
    folds <- make_folds(s$y, k, 1, seed)
    fp <- function(xtr, ytr, xte) {
      st <- standardize_fit(xtr)
      f <- fit_logistic_ridge(cbind(1, standardize_apply(xtr, st)), as_y01(ytr, s$minority), lambda)
      stats::plogis(drop(cbind(1, standardize_apply(xte, st)) %*% f$coef))
    }
    p <- oof_predictions(fp, s$x, s$y, folds)[, 1]
    m <- compute_metrics(y01, p)
    tb <- table(s$y)
    data.frame(dataset = nm, n = nrow(s$x), p = ncol(s$x), n_minority = min(tb),
               IR = round(max(tb) / min(tb), 2), lr_auc = m[["AUC"]], lr_bacc = m[["BACC"]],
               lr_gmean = m[["Gmean"]])
  }))
}
