## ----setup, include=FALSE-----------------------------------------------------
library(longanon)
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
example_file <- system.file("examples", "complete-data.R", package = "longanon")
cfg <- new.env()
invisible(capture.output(sys.source(example_file, envir = cfg)))
attr(cfg$private, "preparation")$rows
audit_anonymized(cfg$public)

## -----------------------------------------------------------------------------
analyse_anon(cfg$public)$answers[c("query", "lower", "upper", "eligible_units")]

## ----eval=FALSE---------------------------------------------------------------
# case_dir <- system.file("case-studies", "pbc-mixed", package = "longanon")
# out <- tempfile("pbc-case-")
# status <- system2(file.path(R.home("bin"), "Rscript"),
#                   c("--vanilla", shQuote(file.path(case_dir, "run.R")), shQuote(out)))
# stopifnot(status == 0L)
# 
# saved <- readRDS(file.path(out, "matched-sets.rds"))
# ratios <- c(1.5, 2, 3, 4)
# answers <- analyse_anon(saved, thresholds = list(bilirubin_change = log2(ratios)))
# data.frame(ratio = ratios, answers$answers[c("lower", "upper", "eligible_units")])

