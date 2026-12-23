#' Independent artificial examples for three longitudinal structures
#'
#' Three small public examples generated from fully specified package laws,
#' without patient records, fitted summaries or copied observation schedules.
#' They are provided under GPL-3 together with their generator. Latent truth is
#' deliberately absent and can be regenerated separately using recorded metadata.
#' @format Each object is a list with data (native longitudinal_history tables)
#'   and metadata (full design, seed, model version, source and licence). There
#'   are 32 protection units each. long_regular has two aligned numeric channels
#'   over one episode; long_irregular has two asynchronous channels and two
#'   episodes with statuses and repeats; long_events has repeated/tied events,
#'   possible rare reversals, censoring and two episodes. Some irregular/event
#'   units can be empty and remain in the roster. Units are model_time/model_value.
#' @source Own longitudinal_design/simulate_longitudinal laws, model version
#'   longanon-independent-1.0. Installed generator and provenance are available in
#'   system.file("simulation",package="longanon"). No third-party data are included.
#' @name longitudinal_examples
#' @aliases long_regular long_irregular long_events
#' @docType data
#' @usage data(long_regular)
#' data(long_irregular)
#' data(long_events)
#' @examples
#' data(long_irregular)
#' long_irregular$data
#' diagnose_longitudinal(long_irregular)
#' @keywords datasets
NULL
