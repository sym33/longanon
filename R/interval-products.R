#' Project an audited interval release to a deduplicated overlap synopsis
#'
#' Drops all paired endpoint boxes. One duration/support profile is stored per
#' distinct envelope signature; the complete anonymous roster points to these
#' profiles. This is postprocessing of the SAME protected object, not a new
#' anonymizer or privacy budget. Coalescing signatures preserves the conditional
#' k/category contract by weighted averaging, not membership or DP protection.
#' @param x Public la_interval_envelope_release only; private bundles rejected.
#' @return Public la_interval_synopsis with no interval endpoint table.
#' @export
interval_synopsis <- function(x) {
 if(!audit_interval_envelopes(x)$passed)stop('Full enriched signature audit failed.')
 r<-la_make_interval_synopsis(x)
 if(!audit_interval_synopsis(r)$passed)stop('Actual synopsis signature audit failed.')
 r
}

la_make_interval_synopsis <- function(x) {
 ids<-x$subjects$id;v<-x$envelopes
 byid<-split(v,v$id)
 profiles<-lapply(ids,function(id) {
  z<-byid[[id]][,-1,drop=FALSE];z<-z[order(z$slot,z$subset),,drop=FALSE]
  rownames(z)<-NULL;z
 })
 key<-vapply(profiles,la_interval_key,character(1));unique_key<-unique(key)
 index<-match(key,unique_key);names<-paste0('p',seq_along(unique_key))
 table<-do.call(rbind,lapply(seq_along(names),function(i)
   data.frame(profile=names[i],profiles[[match(unique_key[i],key)]],row.names=NULL)))
 parameters<-x$parameters
 parameters$semantics<-'Overlap projection of balanced disjoint ordinal waves; no paired endpoint table'
 structure(list(subjects=data.frame(x$subjects,profile=names[index]),profiles=table,
  subsets=x$subsets,parameters=parameters,
  privacy=list(k=x$privacy$k,confidence=x$privacy$confidence,
   model='Coarsened complete overlap-profile signature; conditional category composition; not DP or membership'),
  verification=list(complete=TRUE,passed=TRUE)),class='la_interval_synopsis')
}

#' Audit the actually serialized compact overlap product
#'
#' Identical profile content is coalesced even if dictionary keys differ.
#' The verdict covers the complete emitted synopsis, not a trusted source map.
#' Source disjointness and envelope containment remain producer obligations.
#' @param x Public la_interval_synopsis only.
#' @return Actual complete-signature support and sensitive composition.
#' @export
audit_interval_synopsis <- function(x) {
 if(!inherits(x,'la_interval_synopsis')||!is.list(x)||anyDuplicated(names(x))||
  !setequal(names(x),c('subjects','profiles','subsets','parameters','privacy','verification')))
  stop('Require only the public overlap synopsis.')
 s<-x$subjects;v<-x$profiles;p<-x$parameters
 if(!is.data.frame(s)||!identical(names(s),c('id','sensitive','profile'))||!nrow(s)||
  !all(vapply(s,is.character,logical(1)))||anyNA(s)||any(!nzchar(as.matrix(s)))||anyDuplicated(s$id))stop('Invalid synopsis roster.')
 modern<-is.list(p)&&identical(names(p),c('time_unit','protection_unit','time_width','duration_width','pivot','method','semantics','grouping'))
 if(!is.list(p)||!(modern||identical(names(p),c('time_unit','protection_unit','time_width','duration_width','pivot','method','semantics')))||
  !identical(p$semantics,'Overlap projection of balanced disjoint ordinal waves; no paired endpoint table')||
  !is.character(p$method)||length(p$method)!=1L||!p$method%in%(if(modern)c('range','mdav') else c('mdav','farthest')))stop('Invalid synopsis source contract.')
 for(n in c('time_unit','protection_unit'))if(!is.character(p[[n]])||length(p[[n]])!=1L||is.na(p[[n]])||!nzchar(p[[n]]))stop('Invalid units.')
 for(n in c('time_width','duration_width'))scalar(p[[n]],n)
 if(modern) {
  if(!is.null(p$pivot)||!is.character(p$grouping)||length(p$grouping)!=1L||!p$grouping%in%c('continuous','endpoints'))stop('Invalid continuous grouping contract.')
 } else scalar(p$pivot,'pivot')
 if(!is.list(x$privacy)||!identical(names(x$privacy),c('k','confidence','model'))||
  !identical(x$privacy$model,'Coarsened complete overlap-profile signature; conditional category composition; not DP or membership')||
  !identical(x$verification,list(complete=TRUE,passed=TRUE)))stop('Invalid synopsis assurance.')
 scalar(x$privacy$k,'k',2,TRUE,FALSE);scalar(x$privacy$confidence,'confidence')
 if(x$privacy$confidence>1)stop('Invalid category ceiling.')
 columns<-c('profile','slot','subset','lower','upper','time_lower','time_upper')
 if(!is.data.frame(v)||!identical(names(v),columns)||!nrow(v)||anyNA(v)||
  !is.character(v$profile)||!is.character(v$subset)||any(!nzchar(v$profile))||
  !all(vapply(v[c('slot','lower','upper','time_lower','time_upper')],is.numeric,logical(1)))||
  any(!is.finite(as.matrix(v[c('slot','lower','upper','time_lower','time_upper')])))||
  any(v$slot<1|v$slot!=floor(v$slot)|v$lower<0|v$lower>v$upper|
   v$time_lower<0|v$time_lower>=v$time_upper|v$lower>v$time_upper-v$time_lower+1e-12)||
  anyDuplicated(v[c('profile','slot','subset')])||!setequal(unique(v$profile),unique(s$profile)))stop('Invalid compact profile dictionary.')
 sets<-x$subsets
 if(!is.list(sets)||!length(sets)||length(sets)>1023||is.null(names(sets))||anyDuplicated(names(sets)))stop('Invalid subset dictionary.')
 labels<-sort(unique(unlist(sets,use.names=FALSE)))
 if(!is.character(labels)||!length(labels)||length(labels)>10||anyNA(labels)||any(!nzchar(labels)))stop('Invalid observed labels.')
 expected<-unlist(lapply(seq_along(labels),function(j)utils::combn(labels,j,simplify=FALSE)),recursive=FALSE)
 names(expected)<-paste0('q',seq_along(expected))
 if(!identical(sets,expected)||!all(v$subset%in%names(sets)))stop('Incomplete subset dictionary.')
 dictionary<-split(v,v$profile)
 keys<-vapply(dictionary,function(z) {
  z<-z[order(z$slot,z$subset),-1,drop=FALSE];rownames(z)<-NULL
  m<-max(z$slot)
  if(nrow(z)!=m*length(sets)||!setequal(z$slot,seq_len(m)))stop('Incomplete synopsis waves.')
  for(w in seq_len(m))if(!setequal(z$subset[z$slot==w],names(sets)))stop('Incomplete synopsis subset wave.')
  la_interval_key(z)
 },character(1))
 groups<-split(seq_len(nrow(s)),unname(keys[s$profile]));size<-lengths(groups)
 share<-vapply(groups,function(g)max(table(s$sensitive[g]))/length(g),numeric(1))
 list(complete=TRUE,passed=all(size>=x$privacy$k)&all(share<=x$privacy$confidence),
  minimum_support=min(size),maximum_sensitive_proportion=max(share),signatures=length(groups),
  scope='Actual coarsened envelope signature; conditional finite-roster compatibility only')
}

la_interval_product_query <- function(q,labels) {
 if(!is.list(q)||anyDuplicated(names(q))||!is.character(q$type)||length(q$type)!=1L||
   !q$type%in%c('overlap','recurrence','time','lag'))stop('Invalid interval query type.')
 required<-switch(q$type,overlap=c('labels','window','threshold'),
  recurrence=c('labels','window','threshold','slots'),time=c('label','slot','endpoint','threshold'),
  lag=c('first','second','threshold'))
 if(!all(c('type',required)%in%names(q))||any(!names(q)%in%c('type',required,'direction')))stop('Invalid query fields.')
 if(is.null(q$direction))q$direction<-'ge'
 if(!is.character(q$direction)||length(q$direction)!=1L||!q$direction%in%c('ge','le'))stop('Direction must be ge or le.')
 if(!is.numeric(q$threshold)||is.complex(q$threshold)||length(q$threshold)!=1L||!is.finite(q$threshold))stop('Invalid threshold.')
 point<-function(a) {
  if(!is.list(a)||!setequal(names(a),c('label','slot','endpoint'))||anyDuplicated(names(a))||
   !is.character(a$label)||length(a$label)!=1L||!a$label%in%labels||
   !is.character(a$endpoint)||length(a$endpoint)!=1L||!a$endpoint%in%c('start','end'))stop('Invalid recorded endpoint.')
  scalar(a$slot,'slot',1,TRUE,FALSE);a
 }
 if(q$type%in%c('overlap','recurrence')) {
  if(!is.character(q$labels)||!length(q$labels)||anyNA(q$labels)||anyDuplicated(q$labels)||!all(q$labels%in%labels)||
   !is.numeric(q$window)||is.complex(q$window)||length(q$window)!=2L||any(!is.finite(q$window))||
   q$window[1]<0||diff(q$window)<=0||q$threshold<=0)stop('Invalid overlap query.')
  if(q$type=='recurrence'&&(!is.numeric(q$slots)||is.complex(q$slots)||!length(q$slots)||
   any(!is.finite(q$slots))||any(q$slots<1|q$slots!=floor(q$slots))||anyDuplicated(q$slots)))stop('Invalid recurrence slots.')
 } else if(q$type=='time') {
  point(q[c('label','slot','endpoint')])
 } else {q$first<-point(q$first);q$second<-point(q$second)}
 q
}

la_interval_box_duration <- function(e,labels,window,slot=NULL) {
 if(!is.null(slot))e<-e[e$slot==slot,,drop=FALSE]
 lo<-hi<-matrix(window,ncol=2L)
 for(label in labels) {
  z<-e[e$label==label,,drop=FALSE]
  lo<-la_span_intersect(lo,la_span_union(cbind(z$start_upper,z$end_lower)))
  hi<-la_span_intersect(hi,la_span_union(cbind(z$start_lower,z$end_upper)))
 }
 size<-function(a)sum(a[,2L]-a[,1L]);c(lower=size(lo),upper=size(hi))
}

la_interval_envelope_duration <- function(v,key,window,slot=NULL) {
 z<-v[v$subset==key,,drop=FALSE]
 if(!is.null(slot))z<-z[z$slot==slot,,drop=FALSE]
 inside<-pmax(0,pmin(z$time_upper,window[2])-pmax(z$time_lower,window[1]))
 c(lower=sum(pmax(0,z$lower-(z$time_upper-z$time_lower-inside))),upper=sum(pmin(z$upper,inside)))
}

#' Evaluate compatible questions on full interval profiles or compact synopses
#'
#' Analyzes public payloads only, with one complete audit per call. Queries are
#' named lists with type overlap, recurrence, time or lag. Overlap uses labels,
#' window and threshold. Recurrence additionally supplies slots, and asks whether
#' the MINIMUM within-wave overlap meets the threshold. Time uses label, slot,
#' endpoint (start/end) and threshold. Lag uses first and second endpoint lists
#' and threshold, for second minus first. Direction is ge (default) or le.
#'
#' Full enriched profiles intersect valid endpoint-box and envelope bounds.
#' A synopsis uses envelopes, singleton durations and coarse endpoint support. Means condition
#' on eligible recorded endpoints; fractions always use the original roster,
#' with absent recorded endpoints contributing zero to the recorded predicate.
#' No latent missing event, sampling CI or new privacy guarantee is asserted.
#' @param x Public paired interval release, enriched release or overlap synopsis.
#' @param queries Named list of query specifications.
#' @param return_units Include public alias-level bounds for source checking.
#' @return List with answers, normalized queries and optional unit bounds.
#' @export
evaluate_interval_product <- function(x,queries,return_units=FALSE) {
 kind<-if(inherits(x,'la_interval_envelope_release'))'full_enriched' else
  if(inherits(x,'la_interval_synopsis'))'compact_synopsis' else if(inherits(x,'la_interval_release'))'paired_boxes' else stop('Unsupported public product.')
 risk<-switch(kind,full_enriched=audit_interval_envelopes(x),compact_synopsis=audit_interval_synopsis(x),paired_boxes=audit_intervals(x))
 if(!risk$passed)stop('Actual public signature audit failed.')
 if(!is.logical(return_units)||length(return_units)!=1L||is.na(return_units))stop('Invalid unit flag.')
 s<-x$subjects;ids<-s$id
 synopsis<-if(kind=='full_enriched')la_make_interval_synopsis(x) else if(kind=='compact_synopsis')x else NULL
 labels<-if(is.null(synopsis))sort(unique(x$intervals$label)) else sort(unique(unlist(synopsis$subsets,use.names=FALSE)))
 if(!is.list(queries)||!length(queries)||is.null(names(queries))||anyNA(names(queries))||anyDuplicated(names(queries))||any(!nzchar(names(queries))))stop('Provide distinct named queries.')
 queries<-lapply(queries,la_interval_product_query,labels=labels)
 envs<-if(is.null(synopsis))NULL else split(synopsis$profiles,synopsis$profiles$profile)
 split_e<-if(kind=='compact_synopsis')NULL else split(x$intervals,x$intervals$id)
 cases<-lapply(seq_along(ids),function(i) {
  e<-if(is.null(split_e))NULL else if(is.null(split_e[[ids[i]]]))x$intervals[FALSE,,drop=FALSE] else split_e[[ids[i]]]
  if(!is.null(e)){e<-e[order(e$label,e$slot),-1L,drop=FALSE];rownames(e)<-NULL}
  profile<-if(is.null(synopsis))NULL else synopsis$subjects$profile[i]
  list(e=e,profile=profile)
 })
 keys<-vapply(cases,la_interval_key,character(1));unique_key<-unique(keys)
 index<-match(keys,unique_key);cases<-cases[match(unique_key,keys)]
 answers<-units<-list()
 for(name in names(queries)) {
  q<-queries[[name]]
  bounds<-vapply(cases,function(a) {
   v<-if(is.null(envs))NULL else envs[[a$profile]]
   duration<-function(slot=NULL) {
    b<-if(is.null(a$e))NULL else la_interval_box_duration(a$e,q$labels,q$window,slot)
    if(!is.null(v)) {
     at<-which(vapply(synopsis$subsets,function(z)setequal(z,q$labels),logical(1)))
     d<-la_interval_envelope_duration(v,names(synopsis$subsets)[at],q$window,slot)
     b<-if(is.null(b))d else c(lower=max(b[1L],d[1L]),upper=min(b[2L],d[2L]))
    }
    b
   }
   endpoint<-function(spec) {
    duration<-NULL;support<-NULL
    if(!is.null(v)) {
     at<-which(vapply(synopsis$subsets,function(z)length(z)==1L&&z[1L]==spec$label,logical(1)))
     z<-v[v$subset==names(synopsis$subsets)[at]&v$slot==spec$slot,,drop=FALSE]
     if(nrow(z)){duration<-c(z$lower,z$upper);support<-c(z$time_lower,z$time_upper)}
    }
    if(!is.null(a$e)) {
     z<-a$e[a$e$label==spec$label&a$e$slot==spec$slot,,drop=FALSE]
     if(!nrow(z))return(c(NA_real_,NA_real_))
     starts<-c(z$start_lower,z$start_upper);ends<-c(z$end_lower,z$end_upper)
    } else {
     if(is.null(support))return(c(NA_real_,NA_real_))
     starts<-ends<-support
    }
    if(!is.null(duration)) {
     old_starts<-starts;old_ends<-ends
     starts<-c(max(old_starts[1L],old_ends[1L]-duration[2L]),
       min(old_starts[2L],old_ends[2L]-duration[1L]))
     ends<-c(max(old_ends[1L],old_starts[1L]+duration[1L]),
       min(old_ends[2L],old_starts[2L]+duration[2L]))
    }
    if(spec$endpoint=='start')starts else ends
   }

   b<-switch(q$type,overlap=duration(),recurrence={
    d<-vapply(q$slots,duration,numeric(2));c(lower=min(d[1L,]),upper=min(d[2L,]))
   },time=endpoint(q[c('label','slot','endpoint')]),lag={
    f<-endpoint(q$first);t<-endpoint(q$second);c(t[1L]-f[2L],t[2L]-f[1L])
   })
   unname(b)
  },numeric(2))
  b<-bounds[,index,drop=FALSE];eligible<-is.finite(b[1L,])&is.finite(b[2L,])
  if(any(b[1L,eligible]>b[2L,eligible]+1e-10))stop('Inconsistent public constraints.')
  b[1L,eligible]<-pmin(b[1L,eligible],b[2L,eligible])
  lo<-hi<-rep(FALSE,length(ids))
  if(q$direction=='ge') {lo[eligible]<-b[1L,eligible]>=q$threshold;hi[eligible]<-b[2L,eligible]>=q$threshold}
  else {lo[eligible]<-b[2L,eligible]<=q$threshold;hi[eligible]<-b[1L,eligible]<=q$threshold}
  answers[[name]]<-data.frame(query=name,type=q$type,product=kind,roster_units=length(ids),eligible_units=sum(eligible),
   lower=mean(lo),upper=mean(hi),mean_lower=if(any(eligible))mean(b[1L,eligible]) else NA_real_,
   mean_upper=if(any(eligible))mean(b[2L,eligible]) else NA_real_,width=mean(hi)-mean(lo),
   status=if(any(eligible))'bounded_recorded_statistic' else 'no_eligible_recorded_endpoint')
  if(return_units)units[[name]]<-data.frame(query=name,id=ids,eligible=eligible,lower_stat=b[1L,],upper_stat=b[2L,],
   indicator_lower=lo,indicator_upper=hi)
 }
 list(answers=do.call(rbind,answers),queries=queries,units=if(return_units)do.call(rbind,units) else NULL,
  risk=risk,scope='Public-only conservative recorded-cohort identification; conditional signature model, no sampling CI or DP')
}
