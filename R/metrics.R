# Evaluation metrics for binary probabilistic predictions (minority = positive class = 1).
# Threshold-based metrics use p >= threshold (default 0.5) for the minority class.

confusion_counts <- function(y, p, threshold = 0.5) {
  yhat <- as.integer(p >= threshold)
  c(tp = as.numeric(sum(yhat == 1 & y == 1)), fp = as.numeric(sum(yhat == 1 & y == 0)),
    tn = as.numeric(sum(yhat == 0 & y == 0)), fn = as.numeric(sum(yhat == 0 & y == 1)))
}

safe_div <- function(a, b) ifelse(b > 0, a / b, NA_real_)

# AUC via the rank (Mann-Whitney) formula; ties count 1/2.
metric_auc <- function(y, p) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

metric_brier <- function(y, p) mean((p - y)^2)

# Mean of the class-wise Brier scores, so both classes weigh equally.
metric_balanced_brier <- function(y, p) mean(c(mean((p[y == 1] - 1)^2), mean(p[y == 0]^2)))

# Expected calibration error with equal-width bins on P(minority). Each observation has weight w;
# balanced ECE gives each class a total weight of 1/2 (weights inversely proportional to class size).
metric_ece <- function(y, p, n_bins = 10, balanced = FALSE) {
  w <- if (balanced) ifelse(y == 1, 0.5 / sum(y == 1), 0.5 / sum(y == 0)) else rep(1 / length(y), length(y))
  bin <- pmin(floor(p * n_bins), n_bins - 1)
  sum(vapply(split(seq_along(y), bin), function(i) {
    wb <- sum(w[i])
    wb * abs(sum(w[i] * y[i]) / wb - sum(w[i] * p[i]) / wb)
  }, numeric(1)))
}

# All metrics in one named vector.
#   gmean: sqrt(sensitivity * specificity); f1_macro: mean of the F1 of both classes;
#   P4: 4 / (1/precision + 1/recall + 1/specificity + 1/NPV) (Sitarz 2023), 0 if any term is 0.
compute_metrics <- function(y, p, threshold = 0.5, n_bins = 10) {
  y <- as.integer(y)
  cc <- confusion_counts(y, p, threshold)
  tp <- cc[["tp"]]; fp <- cc[["fp"]]; tn <- cc[["tn"]]; fn <- cc[["fn"]]
  sens <- safe_div(tp, tp + fn); spec <- safe_div(tn, tn + fp)
  prec <- safe_div(tp, tp + fp); npv <- safe_div(tn, tn + fn)
  f1_pos <- safe_div(2 * tp, 2 * tp + fp + fn)
  f1_neg <- safe_div(2 * tn, 2 * tn + fn + fp)
  mcc_den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  parts <- c(prec, sens, spec, npv)
  p4 <- if (anyNA(parts)) 0 else if (any(parts == 0)) 0 else 4 / sum(1 / parts)
  c(AUC = metric_auc(y, p),
    Brier = metric_brier(y, p),
    BalancedBrier = metric_balanced_brier(y, p),
    Gmean = sqrt(ifelse(is.na(sens), 0, sens) * ifelse(is.na(spec), 0, spec)),
    F1macro = mean(c(ifelse(is.na(f1_pos), 0, f1_pos), ifelse(is.na(f1_neg), 0, f1_neg))),
    MCC = if (mcc_den > 0) (tp * tn - fp * fn) / mcc_den else 0,
    P4 = p4,
    ACC = (tp + tn) / length(y),
    BACC = mean(c(ifelse(is.na(sens), 0, sens), ifelse(is.na(spec), 0, spec))),
    ECE = metric_ece(y, p, n_bins),
    BalancedECE = metric_ece(y, p, n_bins, balanced = TRUE))
}

# Metrics where smaller is better (used when ranking methods).
metrics_lower_better <- c("Brier", "BalancedBrier", "ECE", "BalancedECE")
