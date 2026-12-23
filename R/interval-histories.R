#' Construct complete units with explicitly paired observed intervals
#'
#' Every input row is one documented start/end pair. No interval is inferred
#' between intermittent measurements. Empty units remain in the roster.
#' Recurrences of a label are assigned ordinal slots by start, end and input
#' row order; they may overlap. Slots retain pairing, not a clinical episode.
#' @param data Exactly id,label,start,end columns; finite nonnegative start < end.
#' @param subjects Exactly id,sensitive columns, complete nonempty unit roster.
#' @param time_unit,protection_unit Explicit nonempty public unit declarations.
#' @return PRIVATE la_interval_cohort with complete roster and paired intervals.
#' @export
#' @examples
#' d <- data.frame(id=rep(letters[1:8],each=2),
#'   label=rep(c("A","B"),8),start=rep(c(0,1),8),end=rep(c(3,4),8))
#' x <- interval_cohort(d,data.frame(id=letters[1:8],
#'   sensitive=rep(c("a","b"),4)))
#' r <- anonymize_intervals(x,k=4,confidence=.8)
#' interval_overlap(r,c("A","B"),window=c(0,5),min_duration=1)
interval_cohort <- function(data,subjects,time_unit='declared_time',
                            protection_unit='declared_unit') {
 if(!is.data.frame(subjects)||!setequal(names(subjects),c('id','sensitive'))||
    anyDuplicated(names(subjects))||!nrow(subjects)) stop('Require a complete id/sensitive roster.')
 s<-data.frame(id=as.character(subjects$id),sensitive=as.character(subjects$sensitive))
 if(anyNA(s)||any(!nzchar(as.matrix(s)))||anyDuplicated(s$id)) stop('Invalid unit roster.')
 if(!is.data.frame(data)||!setequal(names(data),c('id','label','start','end'))||
    anyDuplicated(names(data))) stop('Require exactly paired id,label,start,end columns.')
 e<-data[c('id','label','start','end')];e$id<-as.character(e$id);e$label<-as.character(e$label)
 if(anyNA(e)||any(!nzchar(e$id))||any(!nzchar(e$label))||!all(e$id%in%s$id)||
    !is.numeric(e$start)||!is.numeric(e$end)||is.complex(e$start)||is.complex(e$end)||
    any(!is.finite(c(e$start,e$end)))||any(e$start<0|e$start>=e$end)) stop('Invalid observed interval pairs.')
 for(z in list(time_unit,protection_unit))
  if(!is.character(z)||length(z)!=1L||is.na(z)||!nzchar(z)) stop('Declare explicit units.')
 e$source_row<-seq_len(nrow(e))
 e<-e[order(match(e$id,s$id),e$label,e$start,e$end,e$source_row),,drop=FALSE]
 e$slot<-integer(nrow(e))
 for(id in s$id) for(label in unique(e$label[e$id==id])) {
  at<-which(e$id==id&e$label==label);e$slot[at]<-seq_along(at)
 }
 rownames(e)<-NULL
 structure(list(subjects=s,intervals=e,
   parameters=list(time_unit=time_unit,protection_unit=protection_unit)),
   class='la_interval_cohort')
}

la_interval_key <- function(x) paste(as.integer(serialize(x,NULL,version=2)),collapse=',')

#' Generalise paired intervals with a whole-unit signature contract
#'
#' Units are stratified by their complete label-count vector. Within strata,
#' farthest grouping or actual optional sdcMicro MDAV groups complete endpoint
#' vectors (or summary features). Sensitive-unsafe groups are merged. Each
#' member receives the SAME set of paired endpoint boxes and public counts.
#' Source starts/ends are enclosed on an outward public grid; no midpoint
#' histories or invented observed intervals are produced.
#'
#' Identical complete signatures have at least k units and sensitive-category
#' share at most confidence. Compatibility tests based solely on those profiles
#' match unions of disjoint complete signatures and inherit these bounds.
#' This is not DP, membership protection, a posterior under arbitrary priors,
#' or a repeated-publication guarantee. Endpoint boxes can still expose exact
#' grid boundaries; independent attacks remain relevant.
#'
#' Exact count stratification is restrictive: an ineligible stratum fails rather
#' than dropping units or silently publishing optional/fictional intervals.
#' This is a qualified microaggregation/generalisation construction, not a
#' newly claimed original interval-anonymisation algorithm.
#' @param x PRIVATE interval_cohort.
#' @param k Minimum signature multiplicity, integer at least two.
#' @param confidence Maximum sensitive-category share, in (0,1].
#' @param method Grouping: farthest or actual optional mdav.
#' @param features Complete paired endpoints or per-label summary moments.
#' @param time_width Positive public outward endpoint-grid width.
#' @param return_audit Return separate PRIVATE source correspondences.
#' @return Public la_interval_release, or list(release,audit).
#' @export
anonymize_intervals <- function(x,k=5L,confidence=.8,method=c('farthest','mdav'),
 features=c('endpoints','summary'),time_width=.1,return_audit=FALSE) {
 if(!inherits(x,'la_interval_cohort')) stop('Require a private interval_cohort.')
 # Revalidate the entire source, keeping original row order for pairing maps.
 x<-interval_cohort(x$intervals[c('id','label','start','end')],x$subjects,
   x$parameters$time_unit,x$parameters$protection_unit)
 scalar(k,'k',2,TRUE,FALSE);scalar(confidence,'confidence');scalar(time_width,'time_width')
 method<-match.arg(method);features<-match.arg(features)
 if(confidence>1||k>nrow(x$subjects)) stop('Invalid whole-unit privacy settings.')
 if(!is.logical(return_audit)||length(return_audit)!=1L||is.na(return_audit)) stop('Invalid return_audit flag.')
 s<-x$subjects;e<-x$intervals;labels<-sort(unique(e$label))
 count<-t(vapply(s$id,function(id) as.numeric(table(factor(e$label[e$id==id],levels=labels))),numeric(length(labels))))
 if(!length(labels)) count<-matrix(0,nrow(s),0L)
 strata<-apply(count,1L,la_interval_key)
 groups<-list();version<-NULL
 for(stratum in unique(strata)) {
  at<-which(strata==stratum)
  if(length(at)<k||max(table(s$sensitive[at]))/length(at)>confidence)
   stop('Count stratum is ineligible for complete-unit signature protection; no release returned.')
  f<-do.call(rbind,lapply(s$id[at],function(id) {
   z<-e[e$id==id,,drop=FALSE]
   if(features=='endpoints') {
    v<-as.vector(t(as.matrix(z[c('start','end')])))
   } else {
    v<-unlist(lapply(labels,function(label) {
     b<-z[z$label==label,,drop=FALSE]
     c(nrow(b),if(nrow(b))c(mean(b$start),mean(b$end),sum(b$end-b$start),
       if(nrow(b)>1L)stats::sd(b$start) else 0) else rep(0,4))
    }),use.names=FALSE)
   }
   if(!length(v)) v<-0
   v
  }))
  if(any(!is.finite(f))) stop('Endpoint feature overflow.')
  scale<-apply(f,2L,stats::sd);scale[!is.finite(scale)|scale==0]<-1
  f<-sweep(sweep(f,2L,colMeans(f),'-'),2L,scale,'/')
  if(method=='mdav') {
   if(!requireNamespace('sdcMicro',quietly=TRUE)) stop('Install sdcMicro for actual MDAV; no substitute.')
   z<-as.matrix(sdcMicro::microaggregation(as.data.frame(f),aggr=k,method='mdav')$mx)
   if(!identical(dim(z),dim(f))||any(!is.finite(z))) stop('Invalid actual MDAV output.')
   key<-apply(z,1L,function(v)la_interval_key(as.numeric(v)))
   blocks<-lapply(unique(key),function(q)at[key==q]);version<-as.character(utils::packageVersion('sdcMicro'))
  } else blocks<-lapply(curve_groups(f,k),function(g)at[g])
  if(any(lengths(blocks)<k)) stop('Grouping violated minimum unit count.')
  repeat {
   bad<-which(vapply(blocks,function(g)max(table(s$sensitive[g]))/length(g)>confidence,logical(1)))
   if(!length(bad)) break
   if(length(blocks)<2L) stop('Cannot repair count stratum.')
   i<-bad[1L];others<-setdiff(seq_along(blocks),i)
   center<-colMeans(f[match(blocks[[i]],at),,drop=FALSE])
   distance<-vapply(others,function(j)sum((colMeans(f[match(blocks[[j]],at),,drop=FALSE])-center)^2),numeric(1))
   j<-others[which.min(distance)];blocks[[i]]<-c(blocks[[i]],blocks[[j]]);blocks<-blocks[-j]
  }
  groups<-c(groups,blocks)
 }
 if(anyDuplicated(unlist(groups))||!setequal(unlist(groups),seq_len(nrow(s)))) stop('Invalid complete-unit partition.')
 permutation<-sample.int(nrow(s));old<-s$id[permutation]
 subjects<-data.frame(id=paste0('u',seq_along(old)),sensitive=s$sensitive[permutation])
 public<-maps<-list()
 for(g in groups) {
  template<-e[e$id==s$id[g[1L]],c('label','slot'),drop=FALSE]
  for(j in seq_len(nrow(template))) {
   at<-which(e$id%in%s$id[g]&e$label==template$label[j]&e$slot==template$slot[j])
   if(length(at)!=length(g)) stop('Source count pairing mismatch.')
   down<-function(v) la_cell_bin(min(v),time_width)*time_width
   up<-function(v) (la_cell_bin(max(v),time_width)+1)*time_width
   box<-c(start_lower=down(e$start[at]),start_upper=up(e$start[at]),
          end_lower=down(e$end[at]),end_upper=up(e$end[at]))
   for(i in g) {
    row<-at[e$id[at]==s$id[i]];alias<-subjects$id[match(s$id[i],old)]
    public[[length(public)+1L]]<-data.frame(id=alias,label=template$label[j],
      slot=template$slot[j],as.list(box))
    maps[[length(maps)+1L]]<-data.frame(id=alias,label=template$label[j],
      slot=template$slot[j],source_row=row)
   }
  }
 }
 intervals<-if(length(public))do.call(rbind,public) else data.frame(id=character(),label=character(),slot=integer(),
   start_lower=numeric(),start_upper=numeric(),end_lower=numeric(),end_upper=numeric())
 intervals<-intervals[order(match(intervals$id,subjects$id),intervals$label,intervals$slot),,drop=FALSE]
 rownames(intervals)<-NULL
 out<-structure(list(subjects=subjects,intervals=intervals,
   parameters=list(time_width=time_width,labels=labels,
     time_unit=x$parameters$time_unit,protection_unit=x$parameters$protection_unit,
     method=method,features=features,external_version=version,
     interval_semantics='All observed paired intervals preserved; half-open endpoint boxes; conservative closed analysis hulls'),
   privacy=list(k=k,confidence=confidence,
     model='complete paired-profile signature multiplicity and sensitive composition; not DP or membership protection'),
   verification=list(complete=TRUE,passed=TRUE)),class='la_interval_release')
 a<-audit_intervals(out)
 if(!a$passed) stop('Independent whole-profile audit failed.')
 if(!return_audit) return(out)
 list(release=out,audit=list(subject_map=data.frame(original_id=old,released_id=subjects$id),
   interval_map=if(length(maps))do.call(rbind,maps) else data.frame(id=character(),label=character(),slot=integer(),source_row=integer()),
   source=x,scope='PRIVATE paired-interval correspondence; never publish'))
}

#' Audit complete public paired-interval signatures
#'
#' Recomputes signatures from the actual rows, not the producer's group labels.
#' The verdict concerns identical whole profiles and their sensitive composition,
#' not an arbitrary-prior, membership or repeated-release guarantee.
#' @param x Public la_interval_release only.
#' @return Actual signature sizes, maximum sensitive share and explicit scope.
#' @export
audit_intervals <- function(x) {
 if(!inherits(x,'la_interval_release')||!is.list(x)||anyDuplicated(names(x))||
    !setequal(names(x),c('subjects','intervals','parameters','privacy','verification')))
  stop('Require only the public paired-interval release.')
 s<-x$subjects;e<-x$intervals
 if(!is.data.frame(s)||!identical(names(s),c('id','sensitive'))||!nrow(s)||
    !all(vapply(s,is.character,logical(1)))||anyNA(s)||anyDuplicated(s$id)||
    any(!nzchar(as.matrix(s)))) stop('Invalid complete public roster.')
 columns<-c('id','label','slot','start_lower','start_upper','end_lower','end_upper')
 if(!is.data.frame(e)||!identical(names(e),columns)||anyNA(e)||
    !is.character(e$id)||!is.character(e$label)||!all(e$id%in%s$id)||
    any(!nzchar(e$label))||!all(vapply(e[3:7],is.numeric,logical(1)))||
    any(!is.finite(as.matrix(e[3:7])))||any(e$slot<1|e$slot!=floor(e$slot))||
    any(e$start_lower<0|e$start_lower>=e$start_upper|e$end_lower<0|
        e$end_lower>=e$end_upper|e$start_lower>=e$end_upper)||
    anyDuplicated(e[c('id','label','slot')])) stop('Invalid paired endpoint payload.')
 p<-x$parameters
 if(!is.list(p)||anyDuplicated(names(p))||!setequal(names(p),c('time_width','labels','time_unit','protection_unit',
    'method','features','external_version','interval_semantics'))) stop('Unexpected interval parameter payload.')
 for(v in c('time_unit','protection_unit')) if(!is.character(p[[v]])||length(p[[v]])!=1L||
   is.na(p[[v]])||!nzchar(p[[v]])) stop('Invalid interval units.')
 if(!is.character(p$labels)||anyNA(p$labels)||anyDuplicated(p$labels)||
    !setequal(p$labels,unique(e$label))) stop('Interval label dictionary mismatch.')
 if(!identical(p$interval_semantics,'All observed paired intervals preserved; half-open endpoint boxes; conservative closed analysis hulls')||
    !is.character(p$method)||length(p$method)!=1L||!p$method%in%c('farthest','mdav')||
    !is.character(p$features)||length(p$features)!=1L||!p$features%in%c('endpoints','summary')||
    !(is.null(p$external_version)||(is.character(p$external_version)&&length(p$external_version)==1L&&!is.na(p$external_version))))
  stop('Invalid public interval method metadata.')
 scalar(p$time_width,'time_width')
 if(!is.list(x$privacy)||anyDuplicated(names(x$privacy))||
    !setequal(names(x$privacy),c('k','confidence','model'))) stop('Unexpected privacy payload.')
 scalar(x$privacy$k,'k',2,TRUE,FALSE);scalar(x$privacy$confidence,'confidence')
 if(x$privacy$confidence>1) stop('Invalid category ceiling.')
 if(!identical(x$privacy$model,'complete paired-profile signature multiplicity and sensitive composition; not DP or membership protection')||
    !is.list(x$verification)||!identical(names(x$verification),c('complete','passed'))||
    !isTRUE(x$verification$complete)||!isTRUE(x$verification$passed)) stop('Invalid public interval assurance metadata.')
 keys<-vapply(s$id,function(id) {
  z<-e[e$id==id,-1L,drop=FALSE];z<-z[order(z$label,z$slot),,drop=FALSE]
  for(label in unique(z$label)) if(!identical(as.numeric(z$slot[z$label==label]),
      as.numeric(seq_len(sum(z$label==label))))) stop('Invalid recurrence slots.')
  rownames(z)<-NULL;la_interval_key(z)
 },character(1))
 groups<-split(seq_len(nrow(s)),keys)
 sizes<-lengths(groups)
 share<-vapply(groups,function(g)max(table(s$sensitive[g]))/length(g),numeric(1))
 list(complete=TRUE,passed=all(sizes>=x$privacy$k)&all(share<=x$privacy$confidence),
   signatures=length(groups),minimum_support=min(sizes),maximum_sensitive_proportion=max(share),
   scope='Actual complete paired-profile signatures; no DP, membership, auxiliary-prior or joint-release guarantee')
}

la_span_intersect <- function(a,b) {
 if(!nrow(a)||!nrow(b)) return(matrix(numeric(),ncol=2L))
 i<-j<-1L;out<-list()
 while(i<=nrow(a)&&j<=nrow(b)) {
  lo<-max(a[i,1L],b[j,1L]);hi<-min(a[i,2L],b[j,2L])
  if(lo<hi) out[[length(out)+1L]]<-c(lo,hi)
  if(a[i,2L]<b[j,2L]) i<-i+1L else j<-j+1L
 }
 if(length(out))do.call(rbind,out) else matrix(numeric(),ncol=2L)
}

#' Bound simultaneous occupancy duration from paired-interval releases
#'
#' For each label, the union of guaranteed cores is contained in its original
#' occupancy, itself contained in the union of possible extents. Intersecting
#' these unions across labels and with the window preserves containment.
#' Recurrences and overlapping intervals are not double-counted.
#' Endpoints are conservative analysis hulls, not invented observed intervals.
#'
#' The event is original recorded overlap duration >= min_duration. Finite-cohort
#' frequency bounds use the entire original roster, including empty units.
#' The source-preservation claim requires separate private correspondence checking.
#' This is not a latent-state interpolation, survival model or population CI.
#' @param x Public la_interval_release only.
#' @param labels Distinct observed state labels to intersect.
#' @param window Finite increasing analysis window.
#' @param min_duration Positive overlap threshold.
#' @param return_units Return public anonymous-unit duration bounds.
#' @return Public la_interval_overlap with duration and frequency bounds.
#' @export
interval_overlap <- function(x,labels,window,min_duration=1,return_units=FALSE) {
 a<-audit_intervals(x)
 if(!a$passed) stop('Actual paired-profile audit failed.')
 if(!is.character(labels)||!length(labels)||anyNA(labels)||anyDuplicated(labels)||
    !all(labels%in%x$parameters$labels)) stop('Declare distinct observed interval labels.')
 if(!is.numeric(window)||is.complex(window)||length(window)!=2L||
    any(!is.finite(window))||window[1L]<0||diff(window)<=0) stop('Invalid analysis window.')
 scalar(min_duration,'min_duration')
 if(!is.logical(return_units)||length(return_units)!=1L||is.na(return_units)) stop('Invalid return_units flag.')
 e<-x$intervals
 units<-lapply(x$subjects$id,function(id) {
  core<-possible<-matrix(window,ncol=2L)
  for(label in labels) {
   z<-e[e$id==id&e$label==label,,drop=FALSE]
   c<-la_span_union(cbind(z$start_upper,z$end_lower))
   p<-la_span_union(cbind(z$start_lower,z$end_upper))
   core<-la_span_intersect(core,c);possible<-la_span_intersect(possible,p)
  }
  measure<-function(z)if(nrow(z))sum(z[,2L]-z[,1L]) else 0
  data.frame(id=id,duration_lower=measure(core),duration_upper=measure(possible))
 })
 z<-do.call(rbind,units)
 if(any(z$duration_lower>z$duration_upper)) stop('Inconsistent overlap duration bounds.')
 structure(list(fractions=data.frame(roster_units=nrow(z),
   definitely_matches=sum(z$duration_lower>=min_duration),
   possibly_matches=sum(z$duration_upper>=min_duration),
   lower=mean(z$duration_lower>=min_duration),upper=mean(z$duration_upper>=min_duration)),
   mean_duration=data.frame(lower=mean(z$duration_lower),upper=mean(z$duration_upper)),
   units=if(return_units)z else NULL,
   definition=list(labels=labels,window=window,min_duration=min_duration,
     time_unit=x$parameters$time_unit,protection_unit=x$parameters$protection_unit,
     interpretation='Original observed paired-interval occupancy; conservative finite-cohort identification; no sampling CI'),
   assurance='All source intervals/roles/units preserved by producer contract; actual signature audit passed; no membership or joint-release guarantee'),
   class='la_interval_overlap')
}

#' @rdname interval_overlap
#' @param ... Unused print arguments.
#' @export
print.la_interval_overlap <- function(x,...) {
 cat('Public simultaneous-occupancy identification bounds\n')
 print(x$fractions,row.names=FALSE);invisible(x)
}

#' @rdname audit_intervals
#' @param ... Unused print arguments.
#' @export
print.la_interval_release <- function(x,...) {
 a<-audit_intervals(x)
 cat('Public paired-interval profiles:',nrow(x$subjects),'units,',nrow(x$intervals),'intervals\n')
 cat('Actual minimum signature support:',a$minimum_support,
     '; maximum sensitive share:',a$maximum_sensitive_proportion,'\n')
 invisible(x)
}

#' @rdname interval_cohort
#' @param x Private interval cohort for printing.
#' @param ... Unused print arguments.
#' @export
print.la_interval_cohort <- function(x,...) {
 cat('PRIVATE observed paired intervals:',nrow(x$subjects),'complete units,',
     nrow(x$intervals),'intervals; no protection yet\n')
 invisible(x)
}
