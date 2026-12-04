#===============================================================================
# Run Pv3Rs for one fixed 50-pair chunk
#
# The chunk is supplied as a command-line argument:
#
#   Rscript IE_MH_Pv3Rs_false_failure_discovery.R 001 050
#
# This script assumes that the 1000 sampled pairs have already been created
# and saved, so that every cluster job uses exactly the same pair set.
#===============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Please supply start and end pair numbers, e.g. 001 050")
}

start <- as.integer(args[1])
end <- as.integer(args[2])

if (is.na(start) || is.na(end) || end < start) {
  stop("Invalid start/end pair numbers")
}

if (end - start + 1 != 50) {
  stop("This script is designed for exactly 50 pairs per chunk")
}


library(Pv3Rs)


#===============================================================================
# Load data
#===============================================================================

load("~/project_1/data/IE_MH_day0_pairs_1000_MOItot9.RData")
load("~/project_1/data/ys_individual_IE_MH_day0.RData")
load("~/project_1/data/IE_MH_fs.RData")


#===============================================================================
# Basic checks
#===============================================================================

stopifnot(ncol(IE_MH_day0_pairs) == 1000)
stopifnot(length(ys_individual) == 71)

# Set prior: C = 0, L = 0.5, I = 0.5
prior_no_C <- matrix(
  c(0, 0.5, 0.5),
  nrow = 1,
  ncol = 3,
  dimnames = list(NULL, c("C", "L", "I"))
)


#===============================================================================
# Run this chunk
#===============================================================================

message("Running pairs ", start, "-", end, " of 1000")

probs_chunk <- t(
  sapply(
    seq.int(start, end),
    function(i) {
      
      infection_1 <- IE_MH_day0_pairs[1, i]
      infection_2 <- IE_MH_day0_pairs[2, i]
      
      y <- list(
        ys_individual[[infection_1]][[1]],
        ys_individual[[infection_2]][[1]]
      )
      
      names(y) <- c("1", "2")
      
      suppressMessages(
        Pv3Rs::compute_posterior(
          y,
          fs = IE_MH_fs,
          prior = prior_no_C
        )$marg[1, ]
      )
    }
  )
)


#===============================================================================
# Save chunk
#===============================================================================

checkpoint_dir <- "~/project_1/results/IE_MH_probs_chunks_noC_MOItot9_random1000_seed20260817"

dir.create(
  checkpoint_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

checkpoint_file <- file.path(
  checkpoint_dir,
  sprintf(
    "probs_%05d_%05d.RData",
    start,
    end
  )
)

save(
  probs_chunk,
  file = checkpoint_file
)

message("Saved: ", checkpoint_file)

