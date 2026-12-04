# Required R packages for the PvEfficacy analysis pipeline.
#
# `pkgs` is loaded at the top of the time-to-recurrence model scripts.
# `all_pkgs` lists every package used anywhere in the repository; run
# Install_and_load_required_packages.R once to install any that are missing.
#
# Versions used for the manuscript analyses (R 4.6.1) are listed in README.md.

pkgs <- c(
  "lme4", "plyr", "dplyr", "gtools", "tictoc", "doParallel", "parallel",
  "iterators", "foreach", "Matrix", "matrixStats", "igraph", "RColorBrewer",
  "knitr", "rstan", "StanHeaders", "ggplot2", "boot", "gdata", "loo",
  "devtools", "truncnorm"
)

all_pkgs <- union(pkgs, c(
  "broom", "cowplot", "dcifer", "flextable", "forcats", "forestploter",
  "ggforce", "ggtext", "gtable", "haven", "kableExtra", "moire", "officer",
  "patchwork", "posterior", "purrr", "Pv3Rs", "rlang", "rmarkdown", "scales",
  "stringr", "survival", "survminer", "tibble", "tidyr", "tidyverse",
  "writexl", "xfun"
))
