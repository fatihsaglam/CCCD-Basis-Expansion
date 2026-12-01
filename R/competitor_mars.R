# Competitor: MARS for binary classification (earth package).
# Friedman (1991), Ann. Statist. 19(1), 1-67. Terms are selected on the 0/1 response by least
# squares (forward pass + GCV pruning); the logistic model is fitted to the selected terms
# afterwards (glm = list(family = binomial)). earth defaults otherwise.

fit_mars <- function(x, y, minority, degree = 2, ...) {
  d <- check_xy(x, y, minority)
  fit <- earth::earth(x = d$x, y = d$y01, degree = degree,
                      glm = list(family = stats::binomial), ...)
  new_competitor("mars", fit = fit, minority = minority, levels = levels(d$y))
}

predict.mars_fit <- function(object, newdata, ...) {
  newdata <- as.matrix(newdata)
  as.numeric(predict(object$fit, newdata = newdata, type = "response"))
}
