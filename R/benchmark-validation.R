#' Test a utility metric against explicit benchmark controls
#'
#' Executes the metric on identity, equivalent representation and adverse
#' controls before permitting a temporal interpretation. A metric must be a
#' nonnegative scalar loss: metric(reference, candidate). For a temporal role,
#' every supplied adverse control must increase loss by more than min_change.
#' Controls must be specified for the scientific task; a summary carrying all
#' information for a task may legitimately make erased raw records irrelevant.
#' Passing these checks is not source conformance, population calibration or a
#' privacy certificate. Returned values are PRIVATE evaluation results.
#' @param reference Original evaluation object, passed unchanged to the metric.
#' @param metric Function of reference and candidate returning one finite loss.
#' @param identity Unprotected identity candidate, default reference.
#' @param equivalent Same information represented differently; required.
#' @param adverse Nonempty uniquely named list of task-specific damaged outputs.
#' @param role Temporal or summary. Summary audits report adverse responses but
#'   do not require sensitivity to temporal damage.
#' @param tolerance Nonnegative numerical tolerance for identity and equivalence.
#' @param min_change Nonnegative prespecified minimal adverse loss increase.
#' @return A la_metric_audit with executed checks, values and restricted scope.
#' @export
#' @examples
#' f <- function(a,b) mean((a-b)^2)
#' a <- audit_utility_metric(1:4,f,equivalent=1:4,
#'                           adverse=list(reversed=4:1))
#' require_utility_audit(a)
audit_utility_metric <- function(reference,metric,identity=reference,equivalent,
                                adverse,role=c('temporal','summary'),
                                tolerance=1e-10,min_change=0) {
 role<-match.arg(role)
 if(!is.function(metric)) stop('metric must be a function(reference, candidate).')
 scalar(tolerance,'tolerance',0,strict=FALSE);scalar(min_change,'min_change',0,strict=FALSE)
 if(missing(equivalent)) stop('Supply an equivalent-information control.')
 if(!is.list(adverse)||!length(adverse)||is.null(names(adverse))||anyNA(names(adverse))||
    any(!nzchar(names(adverse)))||anyDuplicated(names(adverse))||
    any(names(adverse)%in%c('identity','equivalent'))) stop('Supply named adverse controls.')
 candidates<-c(list(identity=identity,equivalent=equivalent),adverse)
 values<-lapply(candidates,function(candidate) {
  z<-capture_call({
   v<-metric(reference,candidate)
   if(!is.numeric(v)||is.complex(v)||length(v)!=1L||!is.finite(v)||v < -tolerance)
    stop('Metric must return one finite nonnegative loss.')
   as.numeric(v)
  })
  list(value=if(nzchar(z$error)) NA_real_ else z$value,
       error=z$error,warnings=paste(z$warnings,collapse='; '))
 })
 table<-data.frame(control=names(values),loss=vapply(values,`[[`,numeric(1),'value'),
  error=vapply(values,`[[`,character(1),'error'),
  warnings=vapply(values,`[[`,character(1),'warnings'),stringsAsFactors=FALSE)
 checks<-data.frame(check=c('finite_losses','no_metric_warnings','zero_identity','equivalent_information',
                            if(role=='temporal') paste0('responds_to:',names(adverse))),
  passed=c(all(is.finite(table$loss)),!any(nzchar(table$warnings)),
    is.finite(table$loss[1])&&abs(table$loss[1])<=tolerance,
    all(is.finite(table$loss[1:2]))&&abs(table$loss[2]-table$loss[1])<=tolerance,
    if(role=='temporal') vapply(table$loss[-(1:2)],function(v)
      is.finite(v)&&is.finite(table$loss[1])&&v-table$loss[1]>max(tolerance,min_change),logical(1))))
 structure(list(passed=all(checks$passed),role=role,checks=checks,values=table,
  tolerance=tolerance,min_change=min_change,
  scope='PRIVATE executed metric controls only; no method reproduction, clinical validity or privacy certification'),
  class='la_metric_audit')
}

#' Require successful executed metric controls
#' @param audit An object returned by audit_utility_metric.
#' @param temporal Require an audit explicitly targeting temporal information.
#' @return Invisibly the audit, or an error naming failed checks.
#' @export
require_utility_audit <- function(audit,temporal=TRUE) {
 if(!inherits(audit,'la_metric_audit')||!is.data.frame(audit$checks)||
    !is.logical(audit$checks$passed)||anyNA(audit$checks$passed)||!nrow(audit$checks))
  stop('Require an executed la_metric_audit.')
 if(!is.logical(temporal)||length(temporal)!=1||is.na(temporal)) stop('temporal must be TRUE or FALSE.')
 if(temporal&&!identical(audit$role,'temporal')) stop('A summary audit does not validate temporal sensitivity.')
 failed<-audit$checks$check[!audit$checks$passed]
 if(length(failed)||!isTRUE(audit$passed)) stop(paste('Benchmark metric checks failed:',paste(failed,collapse=', ')))
 invisible(audit)
}

#' Screen prespecified protection profiles against uncertain risk budgets
#'
#' Uses supplied upper confidence bounds rather than treating nearby point risks
#' as equivalent. Each profile must have exactly one row for every declared risk
#' and the same population and threat identifiers. Bounds must come from a
#' separately justified evaluation, with the intended simultaneous interpretation
#' across risks. This function does not construct that inference, select a utility
#' winner, equate privacy definitions or authorize data release.
#' @param risks Data frame with method, profile, population, threat, risk,
#'   estimate, lower and upper. All risk quantities are probabilities.
#' @param budgets Uniquely named prespecified vector of risk ceilings between zero and one.
#' @return Profile statuses: admissible, uncertain, over_budget or missing_risk.
#' @export
#' @examples
#' r <- data.frame(method = c("A", "B", "C"), profile = "declared",
#'                 population = "test", threat = "partial", risk = "membership",
#'                 estimate = c(.04, .05, .16), lower = c(.02, .02, .12),
#'                 upper = c(.08, .13, .20))
#' risk_budget_profiles(r, c(membership = .10))
risk_budget_profiles <- function(risks,budgets) {
 fields<-c('method','profile','population','threat','risk','estimate','lower','upper')
 if(!is.data.frame(risks)||!nrow(risks)||!all(fields%in%names(risks))) stop('Incomplete risk table.')
 if(!is.numeric(budgets)||is.complex(budgets)||!length(budgets)||anyNA(budgets)||
    any(!is.finite(budgets))||any(budgets<0|budgets>1)||is.null(names(budgets))||
    anyNA(names(budgets))||any(!nzchar(names(budgets)))||anyDuplicated(names(budgets))) stop('Provide named probability budgets.')
 for(name in fields[1:5]) {
  if(!is.character(risks[[name]])||anyNA(risks[[name]])||any(!nzchar(risks[[name]]))) stop('Identifiers must be nonempty strings.')
 }
 if(length(unique(risks$population))!=1||length(unique(risks$threat))!=1)
  stop('Risk budgets require a single shared population and threat model.')
 if(any(!risks$risk%in%names(budgets))) stop('Every reported risk requires a prespecified budget.')
 for(name in fields[6:8]) if(!is.numeric(risks[[name]])||is.complex(risks[[name]])||
  any(!is.finite(risks[[name]]))||any(risks[[name]]<0|risks[[name]]>1)) stop('Risk estimates/bounds must be finite probabilities.')
 if(any(risks$lower>risks$estimate|risks$upper<risks$estimate)) stop('Risk estimate must lie within its bounds.')
 if(anyDuplicated(risks[c('method','profile','risk')])) stop('Duplicate profile/risk rows.')
 profiles<-unique(risks[c('method','profile')])
 groups<-lapply(seq_len(nrow(profiles)),function(i)
  which(risks$method==profiles$method[i]&risks$profile==profiles$profile[i]))
 out<-lapply(groups,function(ids) {
  x<-risks[ids,];missing<-setdiff(names(budgets),x$risk)
  b<-budgets[x$risk]
  status<-if(length(missing)) 'missing_risk' else if(any(x$lower>b)) 'over_budget' else
   if(all(x$upper<=b)) 'admissible' else 'uncertain'
  data.frame(method=x$method[1],profile=x$profile[1],status=status,
   missing=paste(missing,collapse=','),population=x$population[1],threat=x$threat[1],stringsAsFactors=FALSE)
 })
 ans<-do.call(rbind,out);rownames(ans)<-NULL
 attr(ans,'scope')<-'Screening under supplied probability bounds only; no utility ranking or privacy certificate'
 ans
}
