la_temporal_point_scores <- function(x,queries,max_states) {
 y<-tlkc_source(x);time<-tlkc_original_relative_times(x,y)
 if(any(time<0))stop('Invalid original relative clock.')
 scalar(max_states,'max_states',1,TRUE,FALSE);used<-0
 scores<-vapply(queries,function(q)vapply(y$subjects$id,function(id) {
  at<-which(y$events$id==id);e<-y$events$event[at];t<-time[at]
  inside<-t>=q$window[1]&t<q$window[2]
  ends<-which(inside&e==q$pattern[1])
  if(length(q$pattern)>1L)for(step in 2:length(q$pattern)) {
   candidates<-which(inside&e==q$pattern[step]);next_ends<-integer()
   for(i in candidates) {
    used<<-used+length(ends)
    if(used>max_states)stop('Private timed-query state budget exhausted; no release returned.')
    prior<-ends[ends<i];gap<-t[i]-t[prior]
    if(any(gap>=q$min_gap[step-1]&gap<=q$max_gap[step-1]))next_ends<-c(next_ends,i)
   }
   ends<-next_ends
  }
  length(ends)>0L
 },logical(1)),logical(nrow(y$subjects)))
 scores
}

#' Release bounded temporal query counts using whole-unit differential privacy
#'
#' Each fixed public temporal_query yields one binary contribution per original
#' roster unit. Actual relation-checked integer OpenDP components share epsilon
#' equally. The neighbour relation replaces one entire original history at fixed
#' public roster size. The original first-record clock is computed per unit.
#' Cohort selection, membership and changes in public metadata are outside this
#' relation. Query selection must be fixed independently of private outcomes or
#' separately accounted. Within-unit dependence does not invalidate sensitivity.
#'
#' Confidence bands bound simultaneous mechanism error for the recorded cohort;
#' they are not population confidence or deterministic identification bounds.
#' Component relation checks do not certify the full integration, input/error
#' channels or deployment. No R-seeded substitute noise is used.
#' @param x Private event_cohort with explicit time_unit and protection_unit.
#' @param queries Named public temporal_query definitions.
#' @param epsilon Total privacy budget for this call.
#' @param public_n Explicit fixed public original roster size.
#' @param confidence Joint mechanism-error confidence, strictly between 0 and 1.
#' @param python,module_path Local Python executable and optional OpenDP path.
#' @param allow_contrib Explicit OpenDP opt-in; defaults to FALSE.
#' @param max_states Private finite query-computation budget.
#' @return Public la_temporal_count_release with noisy fractions, bands, fixed
#'   queries and checked component metadata, without original counts or maps.
#' @export
release_temporal_counts <- function(x,queries,epsilon,public_n,confidence=.95,
 python=Sys.which('python3'),module_path=NULL,allow_contrib=FALSE,max_states=20000000L) {
 if(!inherits(x,'la_event_cohort'))stop('Require an original private event_cohort.')
 scalar(epsilon,'epsilon');scalar(public_n,'public_n',2,TRUE,FALSE)
 if(public_n>=2^51||public_n!=nrow(x$subjects))stop('Original roster must match explicit public_n.')
 if(!is.numeric(confidence)||length(confidence)!=1L||!is.finite(confidence)||confidence<=0||confidence>=1)
  stop('Require mechanism confidence strictly between zero and one.')
 for(name in c('time_unit','protection_unit'))if(!is.character(x[[name]])||length(x[[name]])!=1L||
  is.na(x[[name]])||!nzchar(x[[name]]))stop('Declare source time_unit and protection_unit metadata.')
 if(!isTRUE(allow_contrib))stop('Explicit allow_contrib=TRUE is required by the actual backend.')
 queries<-la_temporal_queries(queries);Q<-length(queries)
 scores<-la_temporal_point_scores(x,queries,max_states)
 jobs<-lapply(seq_len(Q),function(j)list(sum=sum(scores[,j]),diameter=1,
  public_n=public_n,epsilon=epsilon/Q))
 raw<-la_opendp_integer(jobs,epsilon,python,module_path,TRUE)
 radius<-(raw$queries$scale*log(2*Q/(1-confidence))+1)/public_n
 value<-raw$queries$value/public_n
 estimates<-data.frame(query=names(queries),roster_units=public_n,estimate=value,
  lower=pmax(0,pmin(1,value-radius)),upper=pmax(0,pmin(1,value+radius)),
  mechanism_radius=radius)
 r<-structure(list(queries=queries,estimates=estimates,
  privacy=list(epsilon=epsilon,delta=0,public_n=public_n,confidence=confidence,
   checked_epsilon=raw$checked_epsilon,relation='Replace one entire original roster unit; fixed public N and metadata',
   components=raw$queries,backend=raw$opendp_version,contrib=TRUE),
  definition=list(clock='elapsed since ORIGINAL first recorded event',
   time_unit=x$time_unit,protection_unit=x$protection_unit,
   uncertainty='Simultaneous mechanism-error confidence; no population confidence or deterministic identification'),
  scope='Checked OpenDP components; caller selection/domain/integration assumptions remain; no full-deployment certification.'),
  class='la_temporal_count_release')
 audit_temporal_counts(r);r
}

#' Audit public temporal count accounting and uncertainty
#' @param x Public la_temporal_count_release only.
#' @return Public structural/accounting check; not independent verification of
#'   backend authenticity or an end-to-end privacy certificate.
#' @export
audit_temporal_counts <- function(x) {
 if(!inherits(x,'la_temporal_count_release')||!is.list(x)||anyDuplicated(names(x))||
  !setequal(names(x),c('queries','estimates','privacy','definition','scope')))
  stop('Require only a public temporal count release.')
 q<-la_temporal_queries(x$queries);p<-x$privacy;z<-x$estimates;Q<-length(q)
 if(!is.list(p)||anyDuplicated(names(p))||!setequal(names(p),c('epsilon','delta','public_n',
  'confidence','checked_epsilon','relation','components','backend','contrib'))||
  !is.list(x$definition)||anyDuplicated(names(x$definition))||
  !setequal(names(x$definition),c('clock','time_unit','protection_unit','uncertainty'))||
  !identical(x$definition$clock,'elapsed since ORIGINAL first recorded event'))
  stop('Invalid public temporal-count schema.')
 scalar(p$epsilon,'epsilon');scalar(p$public_n,'public_n',2,TRUE,FALSE)
 if(!identical(p$delta,0)||!isTRUE(p$contrib)||!is.numeric(p$confidence)||length(p$confidence)!=1L||
  !is.finite(p$confidence)||p$confidence<=0||p$confidence>=1||
  !is.numeric(p$checked_epsilon)||length(p$checked_epsilon)!=1L||!is.finite(p$checked_epsilon)||
  p$checked_epsilon<0||p$checked_epsilon>p$epsilon)stop('Invalid temporal count accounting.')
 c<-p$components
 if(!is.data.frame(c)||nrow(c)!=Q||anyDuplicated(names(c))||!setequal(c('value','scale','checked_epsilon','relation_checked'),names(c))||
  anyNA(c)||any(!c$relation_checked)||any(!is.finite(c$value)|c$value!=floor(c$value))||
  any(!is.finite(c$scale)|c$scale< Q/p$epsilon)||
  any(!is.finite(c$checked_epsilon)|c$checked_epsilon<0)||
  abs(sum(c$checked_epsilon)-p$checked_epsilon)>1e-12)stop('Invalid checked temporal count components.')
 radius<-(c$scale*log(2*Q/(1-p$confidence))+1)/p$public_n;value<-c$value/p$public_n
 if(!is.data.frame(z)||nrow(z)!=Q||anyDuplicated(names(z))||!identical(as.character(z$query),names(q))||
  !setequal(c('query','roster_units','estimate','lower','upper','mechanism_radius'),names(z))||
  anyNA(z)||any(z$roster_units!=p$public_n)||
  any(abs(z$estimate-value)>1e-12)||any(abs(z$mechanism_radius-radius)>1e-12)||
  any(abs(z$lower-pmax(0,pmin(1,value-radius)))>1e-12)||
  any(abs(z$upper-pmax(0,pmin(1,value+radius)))>1e-12))stop('Invalid public temporal mechanism bands.')
 list(passed=TRUE,epsilon=p$epsilon,checked_epsilon=p$checked_epsilon,
  queries=Q,scope='Public component/accounting arithmetic only; no backend authenticity or full-pipeline certification.')
}
