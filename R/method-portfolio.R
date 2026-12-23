#' Inspect the research method portfolio and source-conformance limits
#'
#' Twenty catalogue entries include variants from the same families. Statuses
#' distinguish equation-based implementations, pinned author-code adapters and
#' restricted variants; they are not a claim of twenty exact original algorithms.
#' Optional dependencies and assumptions remain explicit in each API.
#' @return Research/specialist data frame with IDs, sources, callable APIs,
#'   implementation status, user_role, evidence_level and remaining gates.
#'   Use anonymize_options() or core_methods() for the supported standard route.
#' @export
method_portfolio <- function() {
  path<-system.file("methods","portfolio-20.csv",package="longanon")
  if(!nzchar(path)) stop("Installed portfolio manifest is missing.")
  utils::read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
}
