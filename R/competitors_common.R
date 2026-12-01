# Shared interface for all competitor methods.
#
# Every competitor file defines fit_<method>(x, y, minority, ...) that returns an object of
# class c("<method>_fit", "competitor_fit"), and a predict method returning P(minority) for
# the rows of newdata. x is a numeric matrix, y a two-level factor.

as_y01 <- function(y, minority) as.integer(as.character(y) == minority)

check_xy <- function(x, y, minority) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  y <- factor(y)
  if (nlevels(y) != 2) stop("Two-class response required.")
  if (!minority %in% levels(y)) stop(sprintf("Minority label '%s' not found in y.", minority))
  list(x = x, y = y, y01 = as_y01(y, minority))
}

new_competitor <- function(method, ..., minority, levels) {
  structure(list(method = method, minority = minority, levels = levels, ...),
            class = c(paste0(method, "_fit"), "competitor_fit"))
}

# Class labels from P(minority) with threshold 0.5.
predict_class <- function(object, newdata, threshold = 0.5) {
  p <- predict(object, newdata)
  other <- setdiff(object$levels, object$minority)
  factor(ifelse(p >= threshold, object$minority, other), levels = object$levels)
}

print.competitor_fit <- function(x, ...) {
  cat("Competitor:", x$method, "| minority:", x$minority, "\n")
  invisible(x)
}
