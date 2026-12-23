\name{assess_temporal_release}
\alias{assess_temporal_release}
\alias{print.la_temporal_assessment}
\title{Describe the temporal utility of a public file}
\usage{
assess_temporal_release(x, queries, references = NULL, max_states = 1000000L,
  return_units = FALSE, requirements = NULL)
\method{print}{la_temporal_assessment}(x, ...)
}
\arguments{
\item{x}{Public temporal release or index.}
\item{queries}{Named list of \code{temporal_query} definitions.}
\item{references}{Optional data frame for a subset of queries. Columns are
\code{query}, optional \code{reference_width} in [0,1] or NA, optional descriptive
\code{role}, and optional \code{decision_threshold} in [0,1] or NA.
\code{max_width} is a compatibility alias for \code{reference_width}.}
\item{max_states}{Computation budget passed to \code{temporal_patterns}.}
\item{return_units}{Include public anonymous-unit bounds.}
\item{requirements}{Compatibility alias for \code{references}.}
\item{...}{Unused.}
}
\description{Describes recorded-cohort temporal bounds, exact answers and widths
for each supplied query. Optional references add per-query comparisons.}
\details{Roles label groups of questions. The profile reports mean, minimum
and maximum widths and exact-answer counts by role. Reference widths are
optional annotations. The function gives per-query results and descriptive
summaries. Actual-output auditing uses the declared positive-knowledge model;
source containment and hard preservation are verified privately by the producer.}
\value{A \code{la_temporal_assessment} with answers, normalized references,
per-role summaries, declared protection coordinates, actual output support and
category share, and public analysis. The optional
decision is below when upper < threshold, at_or_above when lower >= threshold,
and unresolved otherwise. The per-query fields \code{max_width} and
\code{precision_met} alias \code{reference_width} and \code{within_reference}.
Without width references, these annotation fields are NA.}
\seealso{\code{\link{temporal_patterns}}, \code{\link{temporal_query}}}
