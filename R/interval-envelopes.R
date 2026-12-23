#' Protect recurrent interval profiles with joint overlap envelopes
#'
#' Balanced ordinal waves have one interval for each declared label per wave.
#' Each unit's wave spans must be disjoint and ordered. This restriction is
#' checked, not inferred by interpolation. The complete source roster and every
#' interval are retained. Grouping uses all nonempty label-subset overlap
#' indicators at a public pivot, then actual paired-profile generalisation.
#' Each group receives identical outward-rounded duration/support envelopes
#' for every subset and wave, in addition to all paired endpoint boxes.
#'
#' The complete enriched signature has multiplicity >= k and sensitive-category
#' share <= confidence. This is the same conditional whole-profile compatibility
#' principle as anonymize_intervals, not DP, membership privacy, arbitrary
#' auxiliary-prior protection or a guarantee for linked publications. Duration
#' extrema are rounded on a public grid, not emitted as exact source extrema.
#' @param x Private interval_cohort, balanced labels and disjoint ordinal waves.
#' @param k,confidence Whole-profile support and sensitive-category requirements.
#' @param method Actual mdav or native farthest grouping component.
#' @param pivot Positive public overlap-duration grouping pivot.
#' @param time_width,duration_width Positive public outward rounding grids.
#' @param max_labels,max_cells Explicit subset and envelope resource limits.
#' @param return_audit Return separate PRIVATE source and group correspondence.
#' @return Public la_interval_envelope_release or list(release,audit).
#' @export
anonymize_interval_envelopes <- function(x,k=5L,confidence=.8,method=c('mdav','farthest'),
 pivot=.5,time_width=.1,duration_width=.1,max_labels=6L,max_cells=100000L,return_audit=FALSE) {
 if(!inherits(x,'la_interval_cohort'))stop('Require a private interval_cohort.')
 x<-interval_cohort(x$intervals[c('id','label','start','end')],x$subjects,
   x$parameters$time_unit,x$parameters$protection_unit)
 method<-match.arg(method);scalar(pivot,'pivot');scalar(time_width,'time_width');scalar(duration_width,'duration_width')
 scalar(max_labels,'max_labels',1,TRUE,FALSE);scalar(max_cells,'max_cells',1,TRUE,FALSE)
 if(!is.logical(return_audit)||length(return_audit)!=1L||is.na(return_audit))stop('Invalid audit flag.')
 s<-x$subjects;e<-x$intervals;labels<-sort(unique(e$label));P<-length(labels)
 if(!P||P>max_labels||P>10)stop('Observed label universe exceeds explicit subset budget.')
 counts<-t(vapply(s$id,function(id)as.numeric(table(factor(e$label[e$id==id],levels=labels))),numeric(P)))
 if(any(counts<1)||any(apply(counts,1,function(v)length(unique(v)))!=1L))
  stop('This kernel requires balanced observed ordinal waves; empty/unbalanced histories are unsupported.')
 M<-max(counts);sets<-unlist(lapply(seq_len(P),function(j)utils::combn(labels,j,simplify=FALSE)),recursive=FALSE)
 names(sets)<-paste0('q',seq_along(sets))
 if(nrow(s)*M*length(sets)>max_cells)stop('Envelope cell budget exhausted; no release returned.')
 values<-array(0,c(nrow(s),M,length(sets)));span<-array(0,c(nrow(s),M,2L))
 for(i in seq_len(nrow(s))) {
  z<-e[e$id==s$id[i],];m<-counts[i,1]
  for(w in seq_len(m)) {
   a<-z[z$slot==w,];span[i,w,]<-c(min(a$start),max(a$end))
   for(j in seq_along(sets)) {
    b<-a[a$label%in%sets[[j]],]
    values[i,w,j]<-max(0,min(b$end)-max(b$start))
   }
  }
  if(m>1L&&any(span[i,seq_len(m-1L),2]>span[i,seq.int(2L,m),1]))
   stop('Ordinal wave spans overlap; use a different representation, not this kernel.')
 }
 # Private proxy encodes ALL subset/wave indicators, not downstream thresholds.
 # Extra count labels force grouping to respect original recurrence counts.
 proxy<-do.call(rbind,lapply(seq_len(nrow(s)),function(i) {
  v<-as.numeric(values[i,,]>pivot)
  rbind(data.frame(id=s$id[i],label=paste0('f',seq_along(v)),start=v,end=v+1),
    data.frame(id=s$id[i],label=paste0('count',seq_len(counts[i,1])),start=0,end=1))
 }))
 grouped<-anonymize_intervals(interval_cohort(proxy,s),k=k,confidence=confidence,
   method=method,features='endpoints',time_width=.1,return_audit=TRUE)
 sm<-grouped$audit$subject_map;gs<-grouped$release$subjects;ge<-grouped$release$intervals
 keys<-vapply(gs$id,function(id) {z<-ge[ge$id==id,-1,drop=FALSE];rownames(z)<-NULL;la_interval_key(z)},character(1))
 groups<-split(match(sm$original_id[match(gs$id,sm$released_id)],s$id),keys)
 down<-function(v,w)la_cell_bin(min(v),w)*w
 up<-function(v,w)(la_cell_bin(max(v),w)+1)*w
 rows<-envelopes<-list()
 for(g in groups) {
  m<-counts[g[1],1];template<-e[e$id==s$id[g[1]],c('label','slot')]
  aliases<-sm$released_id[match(s$id[g],sm$original_id)]
  for(j in seq_len(nrow(template))) {
   at<-e$id%in%s$id[g]&e$label==template$label[j]&e$slot==template$slot[j]
   for(alias in aliases)rows[[length(rows)+1L]]<-data.frame(id=alias,label=template$label[j],slot=template$slot[j],
    start_lower=down(e$start[at],time_width),start_upper=up(e$start[at],time_width),
    end_lower=down(e$end[at],time_width),end_upper=up(e$end[at],time_width))
  }
  for(w in seq_len(m))for(j in seq_along(sets))for(alias in aliases)
   envelopes[[length(envelopes)+1L]]<-data.frame(id=alias,slot=w,subset=names(sets)[j],
    lower=down(values[g,w,j],duration_width),upper=up(values[g,w,j],duration_width),
    time_lower=down(span[g,w,1],time_width),time_upper=up(span[g,w,2],time_width))
 }
 r<-structure(list(subjects=gs,intervals=do.call(rbind,rows),envelopes=do.call(rbind,envelopes),
  subsets=sets,parameters=list(time_unit=x$parameters$time_unit,protection_unit=x$parameters$protection_unit,
   time_width=time_width,duration_width=duration_width,pivot=pivot,method=method,
   semantics='Balanced disjoint ordinal waves; all source pairs retained; joint subset duration/support envelopes'),
  privacy=list(k=k,confidence=confidence,model='Complete enriched-profile signature and category composition; not DP or membership'),
  verification=list(complete=TRUE,passed=TRUE)),class='la_interval_envelope_release')
 a<-audit_interval_envelopes(r);if(!a$passed)stop('Actual enriched-signature audit failed.')
 if(!return_audit)return(r)
 list(release=r,audit=list(source=x,subject_map=sm,groups=groups,
   scope='PRIVATE complete source/group correspondence; never publish'))
}

#' Audit the entire enriched recurrent-interval signature
#' @param x Public la_interval_envelope_release only.
#' @return Actual complete-signature support/category audit.
#' @export
audit_interval_envelopes <- function(x) {
 if(!inherits(x,'la_interval_envelope_release')||!is.list(x)||anyDuplicated(names(x))||
  !setequal(names(x),c('subjects','intervals','envelopes','subsets','parameters','privacy','verification')))
  stop('Require only the public enriched release.')
 p<-x$parameters
 modern<-is.list(p)&&identical(names(p),c('time_unit','protection_unit','time_width','duration_width','pivot','method','semantics','grouping'))
 if(!is.list(p)||!(modern||identical(names(p),c('time_unit','protection_unit','time_width','duration_width','pivot','method','semantics')))||
   !identical(p$semantics,'Balanced disjoint ordinal waves; all source pairs retained; joint subset duration/support envelopes')||
   !is.character(p$method)||length(p$method)!=1L||!p$method%in%(if(modern)c('range','mdav') else c('mdav','farthest')))stop('Invalid envelope contract.')
 scalar(p$duration_width,'duration_width')
 if(modern) {
  if(!is.null(p$pivot)||!is.character(p$grouping)||length(p$grouping)!=1L||!p$grouping%in%c('continuous','endpoints'))stop('Invalid continuous grouping contract.')
 } else scalar(p$pivot,'pivot')
 if(!is.list(x$privacy)||!identical(names(x$privacy),c('k','confidence','model'))||
   !identical(x$privacy$model,'Complete enriched-profile signature and category composition; not DP or membership')||
   !identical(x$verification,list(complete=TRUE,passed=TRUE)))stop('Invalid envelope assurance payload.')
 # Reuse only structural validation of paired rows. This temporary object is
 # not exported and makes no assertion about the grouping feature provenance.
 a<-structure(list(subjects=x$subjects,intervals=x$intervals,
  parameters=list(time_width=p$time_width,labels=sort(unique(x$intervals$label)),
   time_unit=p$time_unit,protection_unit=p$protection_unit,method='farthest',features='endpoints',external_version=NULL,
   interval_semantics='All observed paired intervals preserved; half-open endpoint boxes; conservative closed analysis hulls'),
  privacy=list(k=x$privacy$k,confidence=x$privacy$confidence,
   model='complete paired-profile signature multiplicity and sensitive composition; not DP or membership protection'),
  verification=list(complete=TRUE,passed=TRUE)),class='la_interval_release')
 audit_intervals(a)
 v<-x$envelopes
 if(!is.data.frame(v)||!identical(names(v),c('id','slot','subset','lower','upper','time_lower','time_upper'))||
  anyNA(v)||!is.character(v$id)||!is.character(v$subset)||!all(v$id%in%x$subjects$id)||
  !all(vapply(v[c('slot','lower','upper','time_lower','time_upper')],is.numeric,logical(1)))||
  any(!is.finite(as.matrix(v[c('slot','lower','upper','time_lower','time_upper')])))||
  any(v$slot<1|v$slot!=floor(v$slot)|v$lower<0|v$lower>v$upper|v$time_lower<0|v$time_lower>=v$time_upper)||
  anyDuplicated(v[c('id','slot','subset')]))stop('Invalid public duration/support envelopes.')
 sets<-x$subsets;labels<-sort(unique(x$intervals$label))
 expected<-unlist(lapply(seq_along(labels),function(j)utils::combn(labels,j,simplify=FALSE)),recursive=FALSE)
 names(expected)<-paste0('q',seq_along(expected))
 if(!identical(sets,expected)||!all(v$subset%in%names(sets)))stop('Invalid complete subset dictionary.')
 keys<-vapply(x$subjects$id,function(id) {
  z<-x$intervals[x$intervals$id==id,-1,drop=FALSE];z<-z[order(z$label,z$slot),];rownames(z)<-NULL
  b<-v[v$id==id,-1,drop=FALSE];b<-b[order(b$slot,b$subset),];rownames(b)<-NULL
  m<-max(z$slot);cnt<-table(factor(z$label,levels=labels))
  if(any(cnt!=m)||nrow(b)!=m*length(sets)||!setequal(b$slot,seq_len(m)))stop('Incomplete balanced wave payload.')
  for(w in seq_len(m))if(sum(b$slot==w)!=length(sets))stop('Incomplete subset wave.')
  la_interval_key(list(z,b))
 },character(1))
 groups<-split(seq_len(nrow(x$subjects)),keys);size<-lengths(groups)
 share<-vapply(groups,function(g)max(table(x$subjects$sensitive[g]))/length(g),numeric(1))
 list(complete=TRUE,passed=all(size>=x$privacy$k)&all(share<=x$privacy$confidence),
  minimum_support=min(size),maximum_sensitive_proportion=max(share),signatures=length(groups),
  scope='Actual COMPLETE enriched signature; conditional compatibility only; no DP/membership/serial guarantee')
}

#' Bound repeated observed overlap using joint envelopes
#'
#' Each wave overlap set has duration between l and u, with support from a to b.
#' In a new window W, at most length of the support outside W can be lost, so the
#' lower bound is max(0,l-outside) and the upper min(u,length of the support inside W).
#' Disjoint source waves allow summing these bounds without double counting.
#' All source pairs remain in the public object; the enrichment is not DP.
#' @param x Public enriched release only.
#' @param labels Observed labels whose simultaneous occupancy is queried.
#' @param window Finite nonnegative increasing interval, chosen after release.
#' @param min_duration Positive total duration threshold, chosen after release.
#' @param return_units Include public unit duration bounds.
#' @return Full-roster identification bounds and mean-duration bounds.
#' @export
interval_envelope_overlap <- function(x,labels,window,min_duration=1,return_units=FALSE) {
 if(!audit_interval_envelopes(x)$passed)stop('Enriched-signature audit failed.')
 if(!is.character(labels)||!length(labels)||anyNA(labels)||anyDuplicated(labels))stop('Invalid subset.')
 key<-which(vapply(x$subsets,function(z)setequal(z,labels),logical(1)))
 if(length(key)!=1L)stop('Labels outside the observed dictionary.')
 if(!is.numeric(window)||is.complex(window)||length(window)!=2L||any(!is.finite(window))||window[1]<0||diff(window)<=0)stop('Invalid window.')
 scalar(min_duration,'min_duration')
 if(!is.logical(return_units)||length(return_units)!=1L||is.na(return_units))stop('Invalid unit flag.')
 v<-x$envelopes[x$envelopes$subset==names(x$subsets)[key],]
 inside<-pmax(0,pmin(v$time_upper,window[2])-pmax(v$time_lower,window[1]))
 lo<-pmax(0,v$lower-(v$time_upper-v$time_lower-inside));hi<-pmin(v$upper,inside)
 ids<-x$subjects$id
 l<-vapply(ids,function(id)sum(lo[v$id==id]),numeric(1));u<-vapply(ids,function(id)sum(hi[v$id==id]),numeric(1))
 list(fractions=data.frame(roster_units=length(ids),lower=mean(l>=min_duration),upper=mean(u>=min_duration)),
  mean_duration=data.frame(lower=mean(l),upper=mean(u)),
  units=if(return_units)data.frame(id=ids,duration_lower=l,duration_upper=u) else NULL,
  definition=list(labels=labels,window=window,min_duration=min_duration,
   uncertainty='Conservative observed-cohort identification; source-verified balanced disjoint waves; no sampling CI'))
}

#' Artificial observed intervals with two recurrences per state
#'
#' 240 complete units, three labels and two observed intervals per label.
#' The existing parity-mixture law uses seed 410100. Every wave is observed;
#' no real schedules, clinical calibration or latent interpolation are used.
#' @format A private-format la_interval_cohort, not an anonymised release.
#' @source Installed case-studies/three-temporal-cases/generate.R.
#' @name temporal_repeated_overlaps
NULL
