#' Own-law recurrent event histories for public temporal analysis
#'
#' 128 complete simulated units, alternating sensitive categories and a
#' semi-Markov return-loop law. A lognormal unit speed and persistent branch
#' choice create temporal dependence. Context and original clock anchors remain
#' explicit. Source seed 200100; no real records, fitted summaries or copied
#' schedules. These are private-format SIMULATED inputs, not protected releases.
#' @format A la_event_cohort.
#' @source Installed case-studies/three-temporal-cases/generate.R and its README.
#' @name temporal_recurrence
NULL

#' Own-law paired intervals with controlled higher-order overlap
#'
#' 128 simulated units, three observed state intervals per unit and equal
#' early/late one- and two-state timing laws. The early/late bits use a .65/.35
#' mixture of even/odd parity; independent bounded timing/duration jitter adds
#' variation. Seed 200101. All start/end pairs are observed; no interpolation
#' from intermittent measurements or real-source calibration.
#' @format A la_interval_cohort.
#' @source Installed case-studies/three-temporal-cases/generate.R and its README.
#' @name temporal_overlaps
NULL
