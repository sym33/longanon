#' Find the right workflow for your data and question
#'
#' Open `vignette("start-here", package = "longanon")` to compare two ways
#' to release purchase histories and see which questions each file answers.
#' The usual steps are [prepare_longitudinal()], [anonymize()],
#' [audit_anonymized()] and [analyse_anon()]. Choose the question before
#' creating a release so you can check that the product can answer it.
#'
#' @section Choose an input and a question:
#' \describe{
#'   \item{Complete numeric curves on one common grid}{
#'     Prepare with `type = "regular"`. Pass a [longitudinal_task()] with
#'     `variable = "value"` to `analyse_anon()` after release. Mean, slope
#'     and change summaries describe the released centroid curves.}
#'   \item{Unequal clocks, repeats or mixed longitudinal tables}{
#'     Prepare with `type = "irregular"`, supplying the roster, observation
#'     episodes and any measurement dictionary. Pass scalar questions such as
#'     mean, change, category fraction or record count to `anonymize(tasks = ...)`.
#'     `analyse_anon(release)` reads the saved questions. Use `thresholds` to
#'     query additional cutoffs on a saved statistic.}
#'   \item{Timed events}{
#'     Prepare with `type = "events"`, including the roster of units without
#'     events. Set public `breaks` in `anonymize()`. Later use [temporal_query()]
#'     in `analyse_anon()` for repetitions, order, time windows or gaps.}
#'   \item{One row per person, or observed start/end intervals}{
#'     Pass the frame and explicit column roles to [anonymize()]. For intervals
#'     see [evaluate_interval_product()] for available questions.}
#' }
#' The `own-data` vignette explains column maps and import errors.
#' The `complete-data` vignette shows mixed measurements, events and metadata
#' together. See [browseVignettes()] for the guides on each data family.
#'
#' @section Read the result and share the right object:
#' [audit_anonymized()] reports support under the product's matching model.
#' [analyse_anon()] describes the clock, denominator and meaning of the answer.
#' For an identification interval, the width is the distance between the
#' possible limits given the release. A width of zero determines the answer
#' to that question. The interval describes the observed cohort. Population
#' inference requires additional assumptions.
#' Save the complete public object with `saveRDS()`. If you requested
#' `return_audit = TRUE`, share only `bundle$release` and keep `bundle$audit`
#' with the producer.
#'
#' @section Compare alternatives and check privately:
#' [anonymize_options()] lists the methods for each data family.
#' [compare_anon()] puts achieved support and answers for the same questions in
#' one table. Interpret support in the context of the recorded protection model.
#' For source-only diagnostics, [clinical_profile()] and
#' [diagnose_longitudinal_tasks()] inspect recording and eligibility.
#' [temporal_dependence()] and [observation_process()] describe temporal structure.
#' [evaluate_release()] compares compatible released point histories to source
#' data. [evaluate_longitudinal_tasks()] and [compare_statistical_analyses()]
#' assess supported analyses. [audit_utility_metric()] tests whether a metric
#' responds to deliberate temporal changes. For fixed-workload differential
#' privacy see [dp_budget()].
#' @name longanon-workflows
#' @aliases longanon-import longanon-analyses longanon-diagnostics
#' @seealso [longanon-package], [prepare_longitudinal()], [anonymize()]
NULL
