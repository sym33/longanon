## ----setup, include=FALSE-----------------------------------------------------
library(longanon)
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
data(customer_histories)
question <- temporal_query(rep("purchase", 3), c(0, 300), max_gap = 14)
release <- anonymize(customer_histories, breaks = seq(0, 300, by = 30),
                     k = 5, confidence = 1)
audit_anonymized(release)

## -----------------------------------------------------------------------------
path <- tempfile(fileext = ".rds")
saveRDS(release, path)
answer <- analyse_anon(readRDS(path), list(short_gap = question))
answer$answers[c("query", "lower", "upper", "width", "eligible_units")]
unlink(path)

