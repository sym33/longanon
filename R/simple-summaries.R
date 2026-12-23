#' Summarise an enriched interval product
#' @param object Public interval product.
#' @param ... Unused.
#' @return Basic public dimensions and a recomputed actual-content audit.
#' @export
summary.la_interval_envelope_release <- function(object,...) {
 structure(list(units=nrow(object$subjects),intervals=nrow(object$intervals),
  method=object$parameters$method,grouping=if(is.null(object$parameters$grouping))'binary' else object$parameters$grouping,
  audit=audit_interval_envelopes(object),product='paired_interval_bounds',requested=object$privacy[c('k','confidence')]),class='la_anon_summary')
}

#' Summarise a compact overlap product
#' @param object Public compact product.
#' @param ... Unused.
#' @return Public dimensions and an actual-content audit.
#' @export
summary.la_interval_synopsis <- function(object,...) {
 structure(list(units=nrow(object$subjects),profiles=length(unique(object$profiles$profile)),
  audit=audit_interval_synopsis(object),method=object$parameters$method,
  product='overlap_synopsis',requested=object$privacy[c('k','confidence')]),class='la_anon_summary')
}

#' Print a compact product without dumping its roster
#' @param x Public compact product.
#' @param ... Unused.
#' @return Invisibly x.
#' @export
print.la_interval_synopsis <- function(x,...) {
 print(summary(x))
 invisible(x)
}

#' Extract a full interval table as bounds
#' @param x Public interval product.
#' @param row.names,optional,... Standard data-frame arguments, unused.
#' @return A data frame of anonymous paired endpoint bounds, not point histories.
#' @export
as.data.frame.la_interval_envelope_release <- function(x,row.names=NULL,optional=FALSE,...)extract_anon(x)

#' Print a readable public-product summary
#' @param x Summary returned by summary on an anonymize product.
#' @param ... Unused.
#' @return Invisibly x. Programmatic fields such as x$audit remain accessible.
#' @export
print.la_anon_summary <- function(x,...) {
 title<-switch(x$product,numeric_centroids='numeric group means',paired_interval_bounds='paired interval bounds',overlap_synopsis='compact overlap synopsis')
 cat('longanon:',title,'\n')
 cat('Units:',x$units,' | Method:',x$method,'\n')
 if(!is.null(x$variables))cat('Protected variables:',paste(x$variables,collapse=', '),'\n')
 if(!is.null(x$intervals))cat('Observed interval pairs:',x$intervals,'\n')
 if(!is.null(x$profiles))cat('Duration/support profiles:',x$profiles,'\n')
 a<-x$audit
 cat('Audit:',if(a$passed)'passed' else 'FAILED','(conditional profile model)\n')
 cat('Minimum support:',a$minimum_support,' | Required:',x$requested$k,'\n')
 if(x$requested$confidence<1)cat('Largest category share:',format(100*a$maximum_sensitive_proportion,digits=4),
  '% | Limit:',format(100*x$requested$confidence,digits=4),'%\n') else
  cat('Category ceiling: 1 (no category-diversity restriction)\n')
 if(x$product=='numeric_centroids')cat('Next: extract_anon(x) returns the public numeric table.\n') else
  cat('Next: evaluate_interval_product(x, queries) returns recorded-statistic bounds.\n')
 invisible(x)
}
