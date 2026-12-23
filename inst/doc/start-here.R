## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
knitr::read_chunk(system.file("examples/choose-release.R", package = "longanon"))

## ----candidates---------------------------------------------------------------
library(longanon)
data(customer_histories)

grids <- list(days30 = seq(0, 300, by = 30), one_cell = c(0, 300))
releases <- lapply(grids, function(grid) {
  anonymize(customer_histories, type = "events", breaks = grid,
            k = 5, confidence = 1)
})
audits <- lapply(releases, audit_anonymized)
stopifnot(all(vapply(audits, function(audit) audit$passed, logical(1))))

## ----compare------------------------------------------------------------------
repeat90 <- temporal_query(rep("purchase", 2), window = c(0, 90))
comparison <- compare_anon(releases, list(repeat90 = repeat90))
print(comparison[c("release", "achieved_support", "lower", "upper")],
      row.names = FALSE)

## ----receive------------------------------------------------------------------
release_file <- tempfile(fileext = ".rds")
saveRDS(releases$one_cell, release_file)
received <- readRDS(release_file)

after_cancel <- temporal_query(c("cancellation", "purchase"), c(0, 300))
order_answer <- analyse_anon(received, list(after_cancel = after_cancel))$answers
print(order_answer[c("query", "lower", "upper")], row.names = FALSE)
unlink(release_file)

