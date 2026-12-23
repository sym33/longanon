\name{release_temporal_counts}
\alias{release_temporal_counts}
\title{Release bounded temporal query counts with whole-unit differential privacy}
\usage{
release_temporal_counts(x, queries, epsilon, public_n, confidence = .95,
  python = Sys.which("python3"), module_path = NULL,
  allow_contrib = FALSE, max_states = 20000000L)
}
\arguments{
\item{x}{Original private event cohort with explicit time/protection-unit metadata.}
\item{queries}{Fixed public named \code{temporal_query} definitions.}
\item{epsilon}{Total privacy budget for this call, split equally across queries.}
\item{public_n}{Explicit fixed public original roster size.}
\item{confidence}{Simultaneous mechanism-error confidence strictly between 0 and 1.}
\item{python,module_path}{Actual local Python executable and optional OpenDP module path.}
\item{allow_contrib}{Explicit OpenDP contrib opt-in, default FALSE.}
\item{max_states}{Finite private point-query computation budget.}
}
\description{Computes one binary temporal-pattern contribution per complete
unit, then releases counts through actual relation-checked integer OpenDP
components. Outputs contain no original counts, source maps or identifiers.}
\details{The relation replaces one entire history at fixed public N and metadata.
Query selection must be fixed independently of private outcomes or accounted
separately. Original within-unit dependence does not change binary sensitivity.
Cohort selection and membership are outside this relation. Private clock
calculation preserves the original first-record convention. Bands describe
joint mechanism error for the recorded cohort, not population confidence or
deterministic identification. Component checks do not certify input/error
channels, integration or a full deployment.}
\value{A public \code{la_temporal_count_release}: fixed queries, noisy fractions,
domain-projected mechanism bands, checked component metadata and explicit scope.}
\seealso{\code{\link{audit_temporal_counts}}, \code{\link{temporal_query}},
\code{\link{assess_temporal_release}}}
