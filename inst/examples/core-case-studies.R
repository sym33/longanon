# Run from the project root. Optional arguments: output directory, repetitions.
if(!requireNamespace("longanon",quietly=TRUE) && dir.exists("tools/vendor/validated-library"))
  .libPaths(c("tools/vendor/validated-library",.libPaths()))
library(longanon)
source("inst/workflows/core.R")
args <- commandArgs(trailingOnly=TRUE)
destination <- if(length(args)) args[1] else "validation/core-workflows/results"
repetitions <- if(length(args)>=2) as.integer(args[2]) else 64L
run_core_cases(destination,repetitions=repetitions)
