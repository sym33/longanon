\name{analysis_examples}
\alias{analysis_examples}
\alias{analysis_regular}
\alias{analysis_irregular}
\alias{analysis_events}
\docType{data}
\title{Own-law longitudinal examples for bounded analysis releases}
\description{Artificial native histories, public estimands, fixed public counts
and full recipe metadata. They contain no confidential records, fitted source
parameters, copied observation schedules or evaluator-only truth.}
\usage{
data(analysis_regular)
data(analysis_irregular)
data(analysis_events)
}
\format{Each object is a list with data (native history), estimand, public_n
and metadata. Regular and irregular examples have 3200 original units and a
32-node underlying grid. The event example has 800 units, recurrent context
events, a first target and complete administrative follow-up to day 14.
The irregular example stores known positive sequential observation probabilities
depending on previously observed outcomes. These weights are a declared design,
not estimates obtained from unobserved current outcomes.}
\details{All laws and seeds are specified in the installed
\file{simulation/generate-analysis-examples.R}; call its
\code{make_analysis_examples(output_dir)} to regenerate in a chosen directory.
The laws use no real data and are provided under GPL-3. Time and value scales
are artificial model units. The examples demonstrate usable cohort sizes for
conservative inference; their existence does not imply clinical realism,
arbitrary informative-observation validity or anonymous individual records.
The constructor is \code{simulate_analysis_history}.}
\keyword{datasets}
