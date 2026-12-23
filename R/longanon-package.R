#' longanon: Anonymisation and Analysis of Longitudinal Data
#'
#' Apply statistical disclosure control to existing longitudinal records.
#' [anonymize()] forms a candidate release by grouping records or
#' generalising measurements and times. [audit_anonymized()] checks the
#' release against its stated matching rules. [analyse_anon()] computes
#' statistics or bounds from the resulting file, and [compare_anon()] compares
#' candidates for the same questions. The data holder can use these results
#' to choose a release for a particular audience and purpose.
#'
#' @section Run a first example:
#' Open `vignette("start-here", package = "longanon")` to compare two
#' candidate releases of purchase histories. It shows how to check the
#' audited support of each file and what a recipient can learn about
#' repeat purchases and the order of purchases and cancellations.
#'
#' @section Use your own data:
#' [prepare_longitudinal()] maps source columns for complete common-grid
#' curves, native measurement histories, and timed event sequences. Native
#' histories can contain measurements, episodes, events and metadata together.
#' Ordinary tables and observed start/end intervals take column roles directly
#' in [anonymize()]. See [longanon-workflows] to choose a route based on
#' what you have and what the recipient must be able to analyse.
#'
#' @section Simulation, synthetic data and private aggregates:
#' The example datasets are simulated. They give known inputs for checking
#' how much information a release retains. For model-based synthesis,
#' [synthesize_functional()] draws new numeric curves and
#' [synthesize_flexsynth()] calls the optional external synthesiser for
#' comparisons. [evaluate_release()] checks how compatible point data
#' preserve temporal structure and statistics using the source as a reference.
#' Synthetic releases need their own privacy assessment.
#' For predefined analyses, [dp_budget()] describes the separate
#' differential privacy workflow for releasing statistics such as mean curves
#' or event counts.
#'
#' @section Browse the seven guides:
#' Run `utils::browseVignettes("longanon")` to open the index. These are the
#' names accepted by `vignette()`.
#' \describe{
#'   \item{\code{start-here}}{Choose a release that answers a concrete question.}
#'   \item{\code{own-data}}{Map your columns and resolve import errors.}
#'   \item{\code{guide-01-regular-trajectories}}{Measure changes on a common grid.}
#'   \item{\code{guide-02-irregular-histories}}{Bound changes from native clocks.}
#'   \item{\code{guide-03-event-histories}}{Read patterns, gaps and denominators.}
#'   \item{\code{complete-data}}{Process mixed measurements, events and metadata jointly.}
#'   \item{\code{guide-04-risk-utility-experiments}}{Compare protection and utility.}
#' }
#'
#' @section Interpret and save a release:
#' [anonymize_options()] shows supported methods and defaults.
#' [compare_anon()] reports achieved protection and question-level results.
#' Compare support counts within their declared matching model. Use the
#' observed denominator when interpreting a fraction or an identification
#' interval. Save the public object with `saveRDS()` to retain its metadata.
#' Source correspondence from `return_audit = TRUE` stays with the producer.
#'
#' @seealso [longanon-workflows], [anonymize()], [analyse_anon()], [compare_anon()],
#'   [extract_anon()], [audit_anonymized()]
#' @references Longitudinal synthetic-data systematic review:
#'   \doi{10.1186/s12911-025-03326-8}.
#' @author Murat Sariyar (maintainer, \email{murat.sariyar@bfh.ch}) and
#'   Marko Miletic.
#' @name longanon-package
#' @aliases longanon
#' @docType package
"_PACKAGE"
