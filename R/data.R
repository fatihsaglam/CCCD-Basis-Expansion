# Data loading helpers: return a numeric predictor matrix and a factor response.

# Split a data frame into x (numeric matrix) and y (factor).
# The response is the column named `response` if given; otherwise the first non-numeric
# column; otherwise a column called y / class / Class / label; otherwise the last column.
split_xy <- function(df, response = NULL) {
  df <- as.data.frame(df)
  if (is.null(response)) {
    non_num <- names(df)[!vapply(df, is.numeric, logical(1))]
    cand <- intersect(c("y", "Y", "class", "Class", "label", "Label"), names(df))
    response <- if (length(non_num) > 0) non_num[1] else
      if (length(cand) > 0) cand[1] else names(df)[ncol(df)]
  }
  y <- factor(df[[response]])
  x <- as.matrix(df[, setdiff(names(df), response), drop = FALSE])
  storage.mode(x) <- "double"
  list(x = x, y = y, response = response)
}

# Benchmark collection (data/datasets_binary.rds): a named list of data frames with one
# two-level factor response whose column name varies by data set. Some sets carry a row-id
# column "X" (integer index or sample-name factor), which is dropped.
prepare_benchmark_dataset <- function(df, id_cols = "X") {
  df <- as.data.frame(df)
  df <- df[, setdiff(names(df), id_cols), drop = FALSE]
  fac <- names(df)[vapply(df, function(v) is.factor(v) || is.character(v), logical(1))]
  if (length(fac) != 1) stop("Expected exactly one factor response, found: ", paste(fac, collapse = ", "))
  out <- split_xy(df, response = fac)
  out$y <- droplevels(factor(trimws(as.character(out$y))))
  if (nlevels(out$y) != 2) stop("Response does not have two classes.")
  out$minority <- minority_label(out$y)
  out
}

# All benchmark data sets as list(name = list(x, y, response, minority)).
load_benchmark <- function(path = "data/datasets_binary.rds", drop = c("Tunadromd", "BreastCancer")) {
  d <- readRDS(path)
  d <- d[setdiff(names(d), drop)]   # duplicates of tuandromd and wisconsin
  lapply(d, prepare_benchmark_dataset)
}

# One-row-per-data-set summary: n, p, minority size, imbalance ratio.
benchmark_summary <- function(sets) {
  do.call(rbind, lapply(names(sets), function(nm) {
    s <- sets[[nm]]; tb <- table(s$y)
    data.frame(dataset = nm, n = nrow(s$x), p = ncol(s$x), n_minority = min(tb),
               IR = round(max(tb) / min(tb), 2), minority = s$minority)
  }))
}

# Least frequent class label.
minority_label <- function(y) names(which.min(table(y)))

# Banana data from imbalanceKit (minority = least frequent class).
load_banana <- function() {
  env <- new.env()
  utils::data("banana", package = "imbalanceKit", envir = env)
  out <- split_xy(env$banana)
  out$minority <- minority_label(out$y)
  out
}
