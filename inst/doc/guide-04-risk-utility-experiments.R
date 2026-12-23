## ----setup, include=FALSE-----------------------------------------------------
library(longanon)
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
data(customer_histories)
questions <- list(
  repeat90 = temporal_query(rep("purchase", 2), c(0, 90)),
  short_gap = temporal_query(rep("purchase", 3), c(0, 300), max_gap = 14)
)
monthly <- anonymize(customer_histories, breaks = seq(0, 300, by = 30),
                     k = 5, confidence = 1)
coarse <- anonymize(customer_histories, breaks = c(0, 300),
                    k = 5, confidence = 1)
profile <- compare_anon(list(monthly = monthly, coarse = coarse), questions)
unique(profile[c("release", "model", "achieved_support", "knowledge_length")])
profile[c("release", "query", "lower", "upper", "width", "eligible_units")]

## -----------------------------------------------------------------------------
curve <- c(0, 1, 4, 2)
point_loss <- function(a, b) mean((a - b)^2)
mean_loss <- function(a, b) (mean(a) - mean(b))^2
check_reversal <- function(loss) {
  audit_utility_metric(curve, loss, equivalent = curve,
                       adverse = list(reversed = rev(curve)))
}
ordered <- check_reversal(point_loss)
average <- check_reversal(mean_loss)
ordered$checks
average$checks

## -----------------------------------------------------------------------------
system.file("case-studies", "common-workflow", "PROTOCOL.md", package = "longanon")

