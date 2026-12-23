#' Declare a bounded longitudinal estimand before accessing private data
#'
#' These definitions are for analysis releases, not individual trajectories.
#' Change compares observed window means within a selected episode. Design mean
#' is a Horvitz--Thompson mean on a PUBLIC finite grid with known sequential
#' observation probabilities, not an estimated-intensity or arbitrary MNAR model.
#' Completion bounds the full-roster probability of an event by a deadline,
#' retaining incomplete follow-up as unknown, without independent-censoring claims.
#' @param kind change, design_mean or completion.
#' @param name Public unique analysis name.
#' @param variable Numeric measurement variable for change/design_mean.
#' @param baseline Earlier half-open window for change.
#' @param window Later change window, or public design window. Times are elapsed
#'   since the selected episode start, in the native time unit.
#' @param value_bounds Fixed public clipping bounds for measurement values.
#'   Clipping defines the target; it does not recover an unclipped process mean.
#' @param episode Positive ordinal episode, default one.
#' @param group,contrast Optional PUBLIC subject column and its two levels;
#'   first minus second. Membership/counts within these strata are fixed/public.
#' @param grid,weights Public elapsed grid and nonnegative quadrature weights
#'   summing to one for design_mean. At most one observed row/unit/grid node.
#' @param probability_column Measurement column of KNOWN observation
#'   probabilities. They must include observation availability, be at least the
#'   public floor, and be determined before observing the current response.
#' @param probability_floor Positive public probability lower bound, at most one.
#' @param event,deadline Event label and positive elapsed deadline for completion.
#' @param ascertainment For completion explicitly set
#'   "complete_until_episode_end" to declare complete event recording up to the
#'   recorded episode end. Missing episodes remain wholly unknown.
#' @return Public la_longitudinal_estimand. No source values or fitted parameters.
#' @export
longitudinal_estimand <- function(kind=c('change','design_mean','completion'),name=kind,
 variable=NULL,baseline=NULL,window=c(0,1),value_bounds=c(0,1),episode=1L,
 group=NULL,contrast=NULL,grid=NULL,weights=NULL,
 probability_column='observation_probability',probability_floor=.1,
 event=NULL,deadline=NULL,ascertainment=NULL) {
 kind<-match.arg(kind);if(length(name)>1L) name<-kind
 text<-function(x) is.character(x)&&length(x)==1L&&!is.na(x)&&nzchar(x)
 bounds<-function(x) is.numeric(x)&&!is.complex(x)&&length(x)==2L&&all(is.finite(x))&&x[2L]>x[1L]
 if(!text(name)) stop('Declare a public estimand name.')
 scalar(episode,'episode',1,TRUE,FALSE)
 if(!is.null(group)||!is.null(contrast)) {
  if(!text(group)||!is.character(contrast)||length(contrast)!=2L||anyNA(contrast)||any(!nzchar(contrast))||anyDuplicated(contrast))
   stop('Declare a public group column and two distinct contrast levels.')
 }
 if(kind!='completion') {
  if(!text(variable)||!bounds(value_bounds)||max(abs(value_bounds))>1e8||!bounds(window)||window[1L]<0) stop('Declare numeric variable, finite clipping bounds and elapsed window.')
 }
 if(kind=='change'&&(!bounds(baseline)||baseline[1L]<0||baseline[2L]>window[1L])) stop('Change requires an earlier nonoverlapping window.')
 if(kind=='design_mean') {
  if(!is.numeric(grid)||!length(grid)||length(grid)>10000L||any(!is.finite(grid))||anyDuplicated(grid)||is.unsorted(grid,strictly=TRUE)||
    any(grid<window[1L]|grid>=window[2L])) stop('Declare an increasing public grid within the half-open design window.')
  if(is.null(weights)) weights<-rep(1/length(grid),length(grid))
  if(!is.numeric(weights)||length(weights)!=length(grid)||any(!is.finite(weights))||any(weights<0)||abs(sum(weights)-1)>1e-12) stop('Public quadrature weights must be nonnegative and sum to one.')
  weights<-weights/sum(weights)
  scalar(probability_floor,'probability_floor')
  if(probability_floor>1||probability_floor<1e-6||!text(probability_column)) stop('Declare a known-probability column and floor in [1e-6,1].')
 }
 if(kind=='completion') {
  scalar(deadline,'deadline')
  if(!text(event)||!identical(ascertainment,'complete_until_episode_end')) stop('Completion requires an event and explicit complete_until_episode_end ascertainment declaration.')
 }
 # Reconstruct a minimal definition: irrelevant arguments never enter a release.
 out<-list(kind=kind,name=name,episode=as.integer(episode),group=group,contrast=contrast)
 if(kind=='change') out<-c(out,list(variable=variable,baseline=baseline,window=window,value_bounds=value_bounds))
 if(kind=='design_mean') out<-c(out,list(variable=variable,window=window,value_bounds=value_bounds,
  grid=as.numeric(grid),weights=as.numeric(weights),probability_column=probability_column,probability_floor=probability_floor))
 if(kind=='completion') out<-c(out,list(event=event,deadline=deadline,ascertainment=ascertainment))
 structure(out,class='la_longitudinal_estimand')
}

la_estimands <- function(x) {
 if(inherits(x,'la_longitudinal_estimand')) x<-list(x)
 if(!is.list(x)||!length(x)||any(!vapply(x,inherits,logical(1),'la_longitudinal_estimand'))) stop('Provide public longitudinal_estimand definitions.')
 x<-lapply(x,function(z) do.call(longitudinal_estimand,unclass(z)))
 names(x)<-vapply(x,`[[`,character(1),'name');if(anyDuplicated(names(x))) stop('Estimand names must be unique.')
 x
}

la_estimand_scores <- function(x,spec) {
 x<-la_assert_clinical(x);ids<-x$subjects$id;n<-length(ids)
 e<-x$episodes;order<-integer(nrow(e))
 for(id in ids) {at<-which(e$id==id);order[at[base::order(e$start[at],e$end[at],e$episode_id[at])]]<-seq_along(at)}
 selected<-e[order==spec$episode,,drop=FALSE]
 if(is.null(spec$group)) groups<-rep('all',n) else {
  if(!spec$group%in%names(x$subjects)) stop('Declared public group column is absent.')
  groups<-as.character(x$subjects[[spec$group]])
  if(anyNA(groups)||any(!groups%in%spec$contrast)) stop('Public strata must have exactly the declared roles.')
 }
 ep<-selected[match(ids,selected$id),,drop=FALSE]
 if(spec$kind=='completion') {
  hit<-rep(FALSE,n);known<-!is.na(ep$episode_id)
  ev<-x$events[x$events$event==spec$event & x$events$episode_id%in%selected$episode_id,,drop=FALSE]
  if(nrow(ev)) {
   owner<-match(ev$episode_id,ep$episode_id)
   hit[unique(owner[ev$time-ep$start[owner]<=spec$deadline])]<-TRUE
  }
  unknown<-!known;unknown[known]<-ep$end[known]-ep$start[known]<spec$deadline
  v<-cbind(lower=as.numeric(hit),upper=as.numeric(hit|unknown));rownames(v)<-ids
  return(list(values=v,bounds=c(0,1),groups=groups,
   target='Full-roster event probability by deadline; censoring gives partial identification; complete recording within episodes assumed'))
 }
 if(!spec$variable%in%x$dictionary$variable||x$dictionary$kind[match(spec$variable,x$dictionary$variable)]=='categorical') stop('Estimand requires a declared numeric variable.')
 if(nrow(selected)!=n||anyDuplicated(selected$id)) stop('Numeric estimands require the selected episode for every original unit.')
 m<-x$measurements[x$measurements$variable==spec$variable & x$measurements$episode_id%in%selected$episode_id,,drop=FALSE]
 owner<-match(m$episode_id,ep$episode_id);time<-m$time-ep$start[owner]
 a<-spec$value_bounds[1L];b<-spec$value_bounds[2L];range<-b-a
 sum_units<-function(value,index) {
  out<-numeric(n)
  if(length(value)) {z<-rowsum(value,index,reorder=FALSE);out[as.integer(rownames(z))]<-z[,1L]}
  out
 }
 if(spec$kind=='change') {
  earlier<-m$status=='observed' & time>=spec$baseline[1L] & time<spec$baseline[2L]
  later<-m$status=='observed' & time>=spec$window[1L] & time<spec$window[2L]
  ne<-tabulate(owner[earlier],nbins=n);nl<-tabulate(owner[later],nbins=n)
  if(any(ne==0|nl==0)) stop('Change target requires observed values in both windows for every original unit; no private complete-case fallback.')
  value<-pmin(b,pmax(a,m$value))
  v<-sum_units(value[later],owner[later])/nl-sum_units(value[earlier],owner[earlier])/ne
 } else {
  if(any(ep$end-ep$start<max(spec$grid))) stop('Known-design mean does not extrapolate beyond observed episode follow-up.')
  keep<-time>=spec$window[1L]&time<spec$window[2L]
  m<-m[keep,,drop=FALSE];owner<-owner[keep];time<-time[keep]
  if(any(m$status!='observed')) stop('Known observation probabilities must cover availability; explicit unobserved-status rows are unsupported in this design estimator.')
  at<-match(time,spec$grid)
  if(anyNA(at)||anyDuplicated(data.frame(owner=owner,node=at))) stop('Known-design mean requires at most one observed row at each declared grid node.')
  v<-rep(a,n)
  if(nrow(m)) {
   if(!spec$probability_column%in%names(m)) stop('Known observation probabilities are required; no latent-truth or estimated-weight substitution.')
   probability<-m[[spec$probability_column]]
   if(!is.numeric(probability)||any(!is.finite(probability))||any(probability<spec$probability_floor|probability>1)) stop('Observation probability violates the declared positive floor.')
   v<-v+sum_units(spec$weights[at]*(pmin(b,pmax(a,m$value))-a)/probability,owner)
  }
 }
 bounds<-if(spec$kind=='change') c(-range,range) else c(a,a+range/spec$probability_floor)
 if(any(!is.finite(v))||any(v<bounds[1L]-1e-10|v>bounds[2L]+1e-10)) stop('Unit contribution violates public finite bounds.')
 list(values=matrix(v,n,1L,dimnames=list(ids,'mean')),bounds=bounds,groups=groups,
  target=if(spec$kind=='change') 'Mean clipped observed within-unit window change; group contrast descriptive unless separately justified' else
   'Clipped public-grid process mean under known positive sequential observation probabilities; no arbitrary MNAR or fitted-weight guarantee')
}

#' Inspect private bounded contributions before an analysis release
#' @param x Private native history.
#' @param estimands Public longitudinal_estimand definitions.
#' @return PRIVATE list of per-unit contributions, public bounds and target
#'   descriptions. Contains source information and must never accompany a release.
#' @export
longitudinal_contributions <- function(x,estimands) {
 estimands<-la_estimands(estimands)
 lapply(estimands,function(t) la_estimand_scores(x,t))
}
