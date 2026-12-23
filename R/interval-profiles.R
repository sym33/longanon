#' Generalise continuous recurrent interval profiles
#'
#' Uses complete paired endpoints, all subset/wave overlap durations, and signed
#' labelled within/between-wave lags. Within each exact recurrence-count stratum,
#' the native range heuristic minimizes incremental size-weighted standardized
#' coordinate ranges, with equal total weight for endpoints, overlaps and lags.
#' Eligible exact profiles are retained unless needed for an ineligible remainder.
#' Sensitive-unsafe blocks are merged at minimum incremental range cost.
#' This is a heuristic, not a proven optimal or state-of-the-art algorithm.
#'
#' All original pairs and units are retained. Input waves must be balanced and
#' disjoint as in anonymize_interval_envelopes. The emitted COMPLETE enriched
#' signature is audited for k and a category ceiling. This is conditional finite
#' roster compatibility, not DP, membership or arbitrary-prior protection.
#' @param x Private interval_cohort.
#' @param k,confidence Minimum support and sensitive-category ceiling.
#' @param method Native range grouping or actual optional sdcMicro mdav.
#' @param grouping Continuous temporal features or endpoints only (ablation).
#' @param time_width,duration_width Positive outward rounding grids.
#' @param max_labels,max_cells Explicit resource limits.
#' @param return_audit Include a separate PRIVATE source correspondence.
#' @return Public la_interval_envelope_release or release/audit bundle.
#' @export
anonymize_interval_profiles <- function(x,k=5L,confidence=.8,method=c('range','mdav'),
 grouping=c('continuous','endpoints'),time_width=.1,duration_width=.1,
 max_labels=6L,max_cells=100000L,return_audit=FALSE) {
 if(!inherits(x,'la_interval_cohort'))stop('Require interval_cohort.')
 x<-interval_cohort(x$intervals[c('id','label','start','end')],x$subjects,
  x$parameters$time_unit,x$parameters$protection_unit)
 method<-match.arg(method);grouping<-match.arg(grouping)
 scalar(time_width,'time_width');scalar(duration_width,'duration_width')
 scalar(max_labels,'max_labels',1,TRUE,FALSE);scalar(max_cells,'max_cells',1,TRUE,FALSE)
 if(!is.logical(return_audit)||length(return_audit)!=1L||is.na(return_audit))stop('Invalid audit flag.')
 s<-x$subjects;e<-x$intervals;labels<-sort(unique(e$label));P<-length(labels)
 if(!P||P>max_labels||P>10)stop('Label subset budget exceeded.')
 count<-t(vapply(s$id,function(id)as.numeric(table(factor(e$label[e$id==id],levels=labels))),numeric(P)))
 if(any(count<1)||any(apply(count,1,function(v)length(unique(v)))!=1L))
  stop('Requires balanced observed ordinal waves; empty/unbalanced histories are unsupported.')
 M<-max(count);sets<-unlist(lapply(seq_len(P),function(j)utils::combn(labels,j,simplify=FALSE)),recursive=FALSE)
 names(sets)<-paste0('q',seq_along(sets))
 if(nrow(s)*M*length(sets)>max_cells)stop('Envelope cell budget exhausted.')
 values<-array(0,c(nrow(s),M,length(sets)));span<-array(0,c(nrow(s),M,2L));features<-vector('list',nrow(s))
 weights<-vector('list',nrow(s))
 for(i in seq_len(nrow(s))) {
  z<-e[e$id==s$id[i],];m<-count[i,1];lags<-numeric()
  for(w in seq_len(m)) {
   a<-z[z$slot==w,];span[i,w,]<-c(min(a$start),max(a$end))
   for(j in seq_along(sets)) {
    b<-a[a$label%in%sets[[j]],];values[i,w,j]<-max(0,min(b$end)-max(b$start))
   }
   if(P>1L)for(j in seq_len(P-1L))for(h in seq.int(j+1L,P))
    lags<-c(lags,a$start[h]-a$start[j],a$end[h]-a$end[j])
  }
  if(m>1L) {
   if(any(span[i,seq_len(m-1L),2]>span[i,seq.int(2L,m),1]))stop('Ordinal wave spans overlap; unsupported.')
   for(label in labels) {a<-z[z$label==label,];lags<-c(lags,diff(a$start),diff(a$end))}
  }
  endpoints<-as.vector(t(as.matrix(z[c('start','end')])))
  families<-if(grouping=='endpoints')list(endpoints) else list(endpoints,as.numeric(values[i,seq_len(m),]),lags)
  families<-families[lengths(families)>0]
  features[[i]]<-unlist(families,use.names=FALSE)
  weights[[i]]<-unlist(lapply(families,function(a)rep(1/(length(families)*length(a)),length(a))))
 }
 strata<-apply(count,1,la_interval_key);groups<-list()
 for(stratum in unique(strata)) {
  at<-which(strata==stratum);f<-do.call(rbind,features[at])
  g<-la_profile_groups(f,s$sensitive[at],k,confidence,method,weights[[at[1]]])
  groups<-c(groups,lapply(g,function(j)at[j]))
 }
 # Endpoints-only MDAV uses the EXACT existing baseline's groups for the ablation.
 if(grouping=='endpoints'&&method=='mdav') {
  baseline<-anonymize_intervals(x,k,confidence,method='mdav',return_audit=TRUE)
  sm<-baseline$audit$subject_map;ps<-baseline$release$subjects;pe<-baseline$release$intervals
  keys<-vapply(ps$id,function(id) {z<-pe[pe$id==id,-1,drop=FALSE];rownames(z)<-NULL;la_interval_key(z)},character(1))
  groups<-unname(split(match(sm$original_id[match(ps$id,sm$released_id)],s$id),keys))
 }
 permutation<-sample.int(nrow(s));aliases<-paste0('r',seq_len(nrow(s)))
 original<-permutation;alias_by_source<-aliases[match(seq_len(nrow(s)),permutation)]
 subjects<-data.frame(id=aliases,sensitive=s$sensitive[permutation])
 down<-function(v,w)la_cell_bin(min(v),w)*w
 up<-function(v,w)(la_cell_bin(max(v),w)+1)*w
 rows<-env<-vector('list',length(groups))
 for(h in seq_along(groups)) {
  g<-groups[[h]];m<-count[g[1],1];template<-e[e$id==s$id[g[1]],c('label','slot')]
  t<-do.call(rbind,lapply(seq_len(nrow(template)),function(j) {
   at<-e$id%in%s$id[g]&e$label==template$label[j]&e$slot==template$slot[j]
   data.frame(label=template$label[j],slot=template$slot[j],start_lower=down(e$start[at],time_width),
    start_upper=up(e$start[at],time_width),end_lower=down(e$end[at],time_width),end_upper=up(e$end[at],time_width))
  }))
  v<-do.call(rbind,lapply(seq_len(m),function(w)do.call(rbind,lapply(seq_along(sets),function(j)
   data.frame(slot=w,subset=names(sets)[j],lower=down(values[g,w,j],duration_width),
    upper=up(values[g,w,j],duration_width),time_lower=down(span[g,w,1],time_width),time_upper=up(span[g,w,2],time_width))))))
  rows[[h]]<-data.frame(id=rep(alias_by_source[g],each=nrow(t)),t[rep(seq_len(nrow(t)),length(g)),],row.names=NULL)
  env[[h]]<-data.frame(id=rep(alias_by_source[g],each=nrow(v)),v[rep(seq_len(nrow(v)),length(g)),],row.names=NULL)
 }
 r<-structure(list(subjects=subjects,intervals=do.call(rbind,rows),envelopes=do.call(rbind,env),subsets=sets,
  parameters=list(time_unit=x$parameters$time_unit,protection_unit=x$parameters$protection_unit,
   time_width=time_width,duration_width=duration_width,pivot=NULL,method=method,
   semantics='Balanced disjoint ordinal waves; all source pairs retained; joint subset duration/support envelopes',grouping=grouping),
  privacy=list(k=k,confidence=confidence,model='Complete enriched-profile signature and category composition; not DP or membership'),
  verification=list(complete=TRUE,passed=TRUE)),class='la_interval_envelope_release')
 if(!audit_interval_envelopes(r)$passed)stop('Actual enriched signature audit failed.')
 if(!return_audit)return(r)
 list(release=r,audit=list(source=x,subject_map=data.frame(original_id=s$id[original],released_id=aliases),
  groups=groups,scope='PRIVATE source/group correspondence; never publish'))
}
