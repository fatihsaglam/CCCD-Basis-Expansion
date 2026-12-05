# CCCD-Basis-Expansion

Code and data for the paper

> Fatih Sağlam and Umut Yamak. *Class Cover Catch Digraph Balls as Basis Functions: Sparse Logistic
> Models with Inference for Imbalanced Classification.*

The balls of a class cover catch digraph (CCCD) are turned into Gaussian (CCCD-RBF) or hinge
(CCCD-hinge) basis functions, selected by Rao score forward steps and GCV backward pruning, and
fitted as a sparse logistic model. A sample-split Firth refit gives each selected ball a penalised
likelihood-ratio test and a confidence interval that are valid conditionally on the selection.

## Repository layout

| Path | Content |
|---|---|
| `R/` | All functions (one purpose line at the top of each file): cover balls, bases, selection, model, inference, competitors, cross-validation, metrics, analysis, plotting. |
| `python/` | Thin wrappers for the Python competitors (KAN, ProtoNAM, ModernNCA) and `requirements.txt`. |
| `data/datasets_binary.rds` | The 134 imbalanced binary data sets of the benchmark (sources: UCI Machine Learning Repository, KEEL, and the R packages listed in Section 6.1 of the paper). |
| `results/` | All results used in the paper (benchmark metrics, simulation outputs, analysis CSV files, logs). |
| `lean_proofs/` | Lean 4 + Mathlib check of the proofs of Section 4 (see `lean_proofs/README.md`). |
| `run*.R` | Scripts that produce the results, tables and figures (below). |
| `playground.R` | Exploration; not needed for the paper. |

## Scripts and what they produce

Run every script from the repository root (the R project directory). Long runs print progress lines
and save intermediate results, so an interrupted run resumes where it stopped.

| Script | Produces | Paper |
|---|---|---|
| `run.R` | Benchmark: 16 methods x 134 data sets x stratified 5-fold CV repeated 3 times -> `results/full/` | Sections 6-7 |
| `run_rwcccd_fix.R` | Rerun of the RW-CCCD classifiers with the zero-radius limit on the affected data sets | Section 6.4 |
| `run_analysis.R` | Average ranks, Friedman + Conover tests, Bayesian Bradley-Terry comparisons, ablation, model size and run time; tables, figures and `results/full/analysis/*.csv` | Section 7 |
| `run_subgroup.R` | Pre-specified subgroup analysis (data complexity vs. rank) -> `results/subgroup/` | Section 7.7 |
| `run_figures.R` | Figure 1 (P-CCCD vs. RW-CCCD cover balls) and the banana inference figure -> `results/banana_inference_*.csv` | Sections 3, 5 |
| `run_property_checks.R` | Numerical checks of the properties -> `results/property_checks/` | Section 4 |
| `run_inference_sim.R` | Simulation: level under the null and coverage under misspecification -> `results/inference_sim/` | Section 5.5 |
| `run_inference_sim2.R` | Simulation: fixed balls under a correct model, violations of (A4)/(A6), full procedure -> `results/inference_sim2/` | Section 5.5, Supplement S1 |
| `run_logistf_check.R` | Cross-check of the Firth refit and profile penalised LRT against `logistf` | Section 5 |
| `run_case_study.R` | Case study on two benchmark data sets -> `results/case_study/` | Section 8 |

Tables and figures are written to `submissions/Journal of Machine Learning Research/manuscript/`
(`tables/`, `figures/`); the folder is created if it does not exist.

## Requirements

* R 4.6.1. CRAN packages: `rcccd` (0.4.0), `imbalanceKit`, `earth`, `polspline`, `logistf`,
  `PMCMRplus`, `FNN`, `ggplot2`, `patchwork`, `reticulate`.
* `bbtcomp` (Bayesian Bradley-Terry model of Wainer, 2023) from GitHub:
  `remotes::install_github("jwainer/bbtcomp")` (used: commit `0aca11e`); it needs `cmdstanr`.
* Python 3.13 for KAN, ProtoNAM and ModernNCA: `setup_python_competitors()` in `R/python_env.R`
  creates the virtualenv from `python/requirements.txt` and clones the authors' repositories of
  ProtoNAM and ModernNCA (TALENT) into `python/repos/`. After changing Python code, restart R
  (reticulate caches the modules).

Seeds are set everywhere; parallel runs use the L'Ecuyer-CMRG generator, so results do not depend on
the number of workers.

## License

The code is released under the MIT License (see `LICENSE`). The data sets in
`data/datasets_binary.rds` come from the sources listed above and keep their original terms of use.
