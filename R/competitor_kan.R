# Competitor: KAN (Liu et al., ICLR 2025), Kolmogorov-Arnold network with B-spline edge
# functions, via the authors' pykan package. Width [p, hidden, 1], logistic (BCE-with-logits)
# loss, LBFGS through pykan's fit(); the best state on validation log-loss (stratified 20% of the
# training fold) is kept. See python/kan_wrapper.py.

fit_kan <- function(x, y, minority, seed = 1, hidden = 8, grid = 5, k = 3, steps = 100,
                    device = "cpu", ...) {
  d <- check_xy(x, y, minority)
  py <- load_python_wrapper("kan_wrapper")
  obj <- py$fit(d$x, d$y01, seed = as.integer(seed), hidden = as.integer(hidden),
                grid = as.integer(grid), k = as.integer(k), steps = as.integer(steps),
                device = device, ...)
  new_competitor("kan", py = obj, minority = minority, levels = levels(d$y))
}

predict.kan_fit <- function(object, newdata, ...) {
  py <- load_python_wrapper("kan_wrapper")
  as.numeric(reticulate::py_to_r(py$predict_proba(object$py, as.matrix(newdata))))
}
