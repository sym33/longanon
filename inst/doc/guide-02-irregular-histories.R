## ----setup, include=FALSE-----------------------------------------------------
library(longanon)
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
data(long_irregular)
history <- long_irregular$data
change <- longitudinal_task(
  "change", "recorded_change", variable = "signal1",
  baseline = c(0, 1), window = c(1, 3)
)
eligibility <- diagnose_longitudinal_tasks(history, change)
table(eligible = eligibility$eligible)

## -----------------------------------------------------------------------------
release <- anonymize(history, k = 4, tasks = change,
                     control = list(feature_window = c(0, 3)))
audit <- audit_anonymized(release)
stopifnot(audit$passed)
answer <- analyse_anon(release)
answer$answers[c("query", "lower", "upper", "width", "eligible_units")]

## -----------------------------------------------------------------------------
cutoffs <- analyse_anon(release, thresholds = list(recorded_change = c(0, 0.5)))
cutoffs$answers[c("threshold", "lower", "upper", "eligible_units")]

