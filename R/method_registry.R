# Registry of all methods compared in the experiments: the proposed CCCD basis expansion family
# and the competitors, each as a function(x, y, minority, seed) returning a fitted object whose
# predict(object, newdata) gives P(minority).

proposed_methods <- list(
  cccd_rbf_rw     = function(x, y, minority, seed) cccd_basis_fit(x, y, "rwcccd", "rbf",   minority = minority),
  cccd_rbf_p      = function(x, y, minority, seed) cccd_basis_fit(x, y, "pcccd",  "rbf",   minority = minority),
  cccd_hinge_rw   = function(x, y, minority, seed) cccd_basis_fit(x, y, "rwcccd", "hinge", minority = minority),
  cccd_hinge_p    = function(x, y, minority, seed) cccd_basis_fit(x, y, "pcccd",  "hinge", minority = minority),
  # class-weighted variant of the main method (balanced class weights in selection and final fit)
  cccd_rbf_p_w    = function(x, y, minority, seed) cccd_basis_fit(x, y, "pcccd",  "rbf", minority = minority,
                                                                 class_weight = "balanced")
)

competitor_methods <- list(
  # prototype family
  pcccd     = function(x, y, minority, seed) fit_pcccd(x, y, minority),
  rwcccd    = function(x, y, minority, seed) fit_rwcccd(x, y, minority),
  # RW-CCCD with the imbalance correction of Manukyan & Ceyhan (2016): weight n_other/n_main for the
  # target class in the cover score (rcccd method = "balanced")
  rwcccd_bal = function(x, y, minority, seed) fit_rwcccd(x, y, minority, method = "balanced"),
  glvq      = function(x, y, minority, seed) fit_glvq(x, y, minority, seed = seed),
  gmlvq     = function(x, y, minority, seed) fit_gmlvq(x, y, minority, seed = seed),
  protonam  = function(x, y, minority, seed) fit_protonam(x, y, minority, seed = seed),
  # MARS / spline family
  mars      = function(x, y, minority, seed) fit_mars(x, y, minority),
  polyclass = function(x, y, minority, seed) fit_polyclass(x, y, minority),
  kan       = function(x, y, minority, seed) fit_kan(x, y, minority, seed = seed),
  # bridge: same selection, k-means centres instead of CCCD balls
  rbf_mars  = function(x, y, minority, seed) fit_rbf_mars(x, y, minority, seed = seed),
  # its class-weighted counterpart, so the weighted variant has a like-for-like comparison
  rbf_mars_w = function(x, y, minority, seed) fit_rbf_mars(x, y, minority, seed = seed,
                                                          class_weight = "balanced")
)

all_methods <- c(proposed_methods, competitor_methods)

# Methods that run in Python (cannot be forked after reticulate has started).
python_methods <- c("protonam", "kan")

# Model size: number of basis terms (proposed, RBF-MARS, MARS, POLYCLASS) or prototypes (LVQ);
# NA where no comparable count exists.
model_size <- function(fit) UseMethod("model_size")
model_size.default <- function(fit) NA_real_   # neural / Python methods: no comparable size
model_size.cccd_basis <- function(fit) length(fit$selected)
model_size.rbf_mars_fit <- function(fit) length(fit$fit$selected)
model_size.mars_fit <- function(fit) length(fit$fit$selected.terms) - 1
model_size.polyclass_fit <- function(fit) as.numeric(fit$fit$nbas) - 1
model_size.gmlvq_fit <- function(fit) nrow(fit$prototypes)
model_size.glvq_fit <- function(fit) nrow(fit$prototypes)
# CCCD classifiers: number of balls over both classes
cccd_n_balls <- function(fit) sum(vapply(fit$fit$x_dominant_list, function(b) NROW(b), numeric(1)))
model_size.pcccd_fit <- function(fit) cccd_n_balls(fit)
model_size.rwcccd_fit <- function(fit) cccd_n_balls(fit)

# Fit one method and return P(minority) on the test rows, with timing, model size and any error.
run_method <- function(name, x_train, y_train, x_test, minority, seed = 1) {
  t0 <- Sys.time()
  out <- tryCatch({
    fit <- all_methods[[name]](x_train, y_train, minority, seed)
    list(prob = as.numeric(predict(fit, x_test)), size = model_size(fit), error = NA_character_)
  }, error = function(e) list(prob = rep(NA_real_, nrow(x_test)), size = NA_real_,
                              error = conditionMessage(e)))
  out$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}
