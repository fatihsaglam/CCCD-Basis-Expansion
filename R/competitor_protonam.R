# Competitor: ProtoNAM (Xiong, Sinha & Zhang, ACM TKDD 19(9), 2025), a prototypical neural
# additive model. Authors' model class; training loop in python/protonam_wrapper.py following
# their Config.train_session (quantile preprocessing, percentile prototype initialisation,
# AdamW + cosine annealing, temperature schedule, best epoch on validation AUC). Defaults are the
# command-line defaults of their run.py; p = 1 (additive, no pairwise interactions).

fit_protonam <- function(x, y, minority, seed = 1, max_epoch = 50, lr = 1e-4, batch_size = 256,
                         n_proto = 8, n_layers = 4, h_dim = 64, p = 1, device = "auto", ...) {
  d <- check_xy(x, y, minority)
  py <- load_python_wrapper("protonam_wrapper")
  obj <- py$fit(d$x, d$y01, protonam_src = file.path(python_repo_path("ProtoNAM"), "src"),
                seed = as.integer(seed), max_epoch = as.integer(max_epoch), lr = lr,
                batch_size = as.integer(batch_size), n_proto = as.integer(n_proto),
                n_layers = as.integer(n_layers), h_dim = as.integer(h_dim), p = as.integer(p),
                device = device, ...)
  new_competitor("protonam", py = obj, minority = minority, levels = levels(d$y))
}

predict.protonam_fit <- function(object, newdata, ...) {
  py <- load_python_wrapper("protonam_wrapper")
  as.numeric(reticulate::py_to_r(py$predict_proba(object$py, as.matrix(newdata))))
}
