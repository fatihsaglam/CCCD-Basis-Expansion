# Competitor: ModernNCA (Ye, Yin, Zhan & Chao, ICLR 2025), a deep soft nearest-neighbour
# classifier. Authors' model class from TALENT with its default configuration; training loop in
# python/modernnca_wrapper.py (AdamW, batch 1024, <= 200 epochs, early stopping after 20 epochs
# on validation accuracy as in TALENT; validation = stratified 20% of the training fold).

fit_modernnca <- function(x, y, minority, seed = 1, max_epoch = 200, batch_size = 1024,
                          patience = 20, val_metric = "accuracy", device = "auto", ...) {
  d <- check_xy(x, y, minority)
  py <- load_python_wrapper("modernnca_wrapper")
  obj <- py$fit(d$x, d$y01, talent_root = python_repo_path("TALENT"), seed = as.integer(seed),
                max_epoch = as.integer(max_epoch), batch_size = as.integer(batch_size),
                patience = as.integer(patience), val_metric = val_metric, device = device, ...)
  new_competitor("modernnca", py = obj, minority = minority, levels = levels(d$y))
}

predict.modernnca_fit <- function(object, newdata, ...) {
  py <- load_python_wrapper("modernnca_wrapper")
  as.numeric(reticulate::py_to_r(py$predict_proba(object$py, as.matrix(newdata))))
}
