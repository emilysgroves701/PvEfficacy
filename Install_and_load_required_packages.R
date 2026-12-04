# Installs any missing packages required by the PvEfficacy pipeline, then loads them.
# Run from the repository root.

source("required_packages.R")

# moire is installed from GitHub (EPPIcenter/moire); all other packages are on CRAN
cran_pkgs <- setdiff(all_pkgs, "moire")
missing <- cran_pkgs[!(cran_pkgs %in% installed.packages()[, "Package"])]
if (length(missing) > 0) {
  install.packages(missing, dependencies = TRUE)
}
if (!requireNamespace("moire", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("EPPIcenter/moire")
}

invisible(sapply(all_pkgs, require, character.only = TRUE))

# Show package/session information
devtools::session_info()
