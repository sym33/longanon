\name{customer_histories}
\alias{customer_histories}
\title{Artificial purchase and cancellation histories for public analysis}
\description{Forty independently specified artificial accounts, ten copies of
each of four illustrative schedules. There are no UCI source rows, estimated
parameters, resampled real schedules or private evaluation truth. Deliberate
replication is for an executable teaching fixture, not efficacy evidence.}
\format{A private-format \code{la_event_cohort} with a complete roster and
recorded purchase/cancellation events in model days over a 300-day window.
The constant category explicitly provides no sensitive-attribute protection.}
\usage{data(customer_histories)}
\source{Own specified schedules in \code{data-raw/generate-customer-histories.R}.
The installed \code{case-studies/customer-history/generate-example.R}
recreates it as RDS. This is separate from the externally sourced customer-history application.}
\keyword{datasets}
