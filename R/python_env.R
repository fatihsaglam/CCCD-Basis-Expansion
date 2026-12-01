# Python side of the deep competitors (ModernNCA, ProtoNAM, KAN): one-off setup and loading.
# The authors' repositories are cloned into python/repos (not committed); our thin wrappers
# live in python/ and are imported with reticulate.

python_envname <- "cccd-competitors"

python_repos <- c(
  TALENT   = "https://github.com/LAMDA-Tabular/TALENT.git",     # ModernNCA (MIT)
  ProtoNAM = "https://github.com/Teddy-XiongGZ/ProtoNAM.git"
)

# Run once per machine: virtualenv with the packages in python/requirements.txt (PyTorch, pykan, ...)
# and clones of the authors' code. python = path to a Python 3 executable if not found automatically.
setup_python_competitors <- function(envname = python_envname, repos_dir = "python/repos",
                                     python = NULL) {
  if (!reticulate::virtualenv_exists(envname)) reticulate::virtualenv_create(envname, python = python)
  reticulate::virtualenv_install(envname, requirements = normalizePath("python/requirements.txt"))
  dir.create(repos_dir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(python_repos)) {
    dest <- file.path(repos_dir, nm)
    if (!dir.exists(dest)) system2("git", c("clone", "--depth", "1", python_repos[[nm]], dest))
  }
  invisible(TRUE)
}

python_repo_path <- function(name, repos_dir = "python/repos") {
  path <- normalizePath(file.path(repos_dir, name), mustWork = FALSE)
  if (!dir.exists(path)) stop("Repository '", name, "' not found; run setup_python_competitors().")
  path
}

.py_modules <- new.env()

# Import one of our wrappers (python/<module>.py) inside the competitors' virtualenv.
# options(cccd.python_env = NA) uses whatever Python reticulate already selected instead.
load_python_wrapper <- function(module, envname = getOption("cccd.python_env", python_envname)) {
  if (!is.null(.py_modules[[module]])) return(.py_modules[[module]])
  if (!is.na(envname)) reticulate::use_virtualenv(envname, required = TRUE)
  py_dir <- normalizePath("python")
  sys <- reticulate::import("sys", convert = FALSE)
  if (!py_dir %in% reticulate::py_to_r(sys$path)) sys$path$insert(0L, py_dir)
  # convert = FALSE: fitted models stay Python objects; predictions are converted explicitly
  mod <- reticulate::import(module, convert = FALSE)
  .py_modules[[module]] <- mod
  mod
}
