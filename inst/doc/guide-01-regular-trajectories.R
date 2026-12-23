## ----setup, include=FALSE-----------------------------------------------------
library(longanon)
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
level <- c(10, 10, 20, 20, 30, 30, 40, 40)
slope <- c(0, 3, 0, 3, 1, 4, 1, 4)
visits <- data.frame(
  person = rep(seq_along(level), each = 4),
  day = rep(0:3, length(level)),
  score = rep(level, each = 4) + rep(slope, each = 4) * rep(0:3, length(level))
)
curves <- prepare_longitudinal(
  visits, "regular", columns = c(id = "person", time = "day", value = "score"),
  time_unit = "days", protection_unit = "person"
)
questions <- list(
  longitudinal_task("change", "mean_change", variable = "value",
                    baseline = c(0, 2), window = c(2, 4)),
  longitudinal_task("change", "sd_change", variable = "value",
                    baseline = c(0, 2), window = c(2, 4),
                    options = list(summary = "sd"))
)

## -----------------------------------------------------------------------------
values <- anonymize(curves, k = 2, method = "euclidean")
slopes <- anonymize(curves, k = 2, method = "sts")
audit_anonymized(slopes)
profile <- compare_anon(list(values = values, slopes = slopes), questions)
profile[c("release", "achieved_support", "query", "estimate", "eligible_units")]

## -----------------------------------------------------------------------------
source_changes <- 2 * slope
c(mean_change = mean(source_changes), sd_change = sd(source_changes))

