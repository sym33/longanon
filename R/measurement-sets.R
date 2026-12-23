la_cell_bin <- function(t,width) {
 b<-floor(t/width);b[b*width>t]<-b[b*width>t]-1
 at<-(b+1)*width<=t;b[at]<-b[at]+1
 if(any(!is.finite(c(b,b*width,(b+1)*width)))||any(b*width>t|(b+1)*width<=t)) stop('Cell arithmetic overflow/collapse; rescale units.')
 b
}
la_measurement_features <- function(x,features,window) {
 ids<-x$subjects$id;vars<-x$dictionary$variable;m<-x$measurements
 unit<-x$episodes$id[match(m$episode_id,x$episodes$episode_id)]
 rows<-lapply(ids,function(id) {
  answer<-c(episodes=sum(x$episodes$id==id))
  for(v in vars) {
   d<-m[unit==id&m$variable==v,,drop=FALSE];z<-d[d$status=='observed',,drop=FALSE];z<-z[order(z$time),,drop=FALSE]
   value<-z$value;time<-z$time;dt<-time-mean(time)
   stats<-c(count=nrow(z),missing=sum(d$status!='observed'),mean=if(length(value)) mean(value) else 0,
    sd=if(length(value)>1L) stats::sd(value) else 0,min=if(length(value)) min(value) else 0,max=if(length(value)) max(value) else 0)
   if(features=='temporal') {
    slope<-if(length(time)>1L&&sum(dt^2)>0) sum(dt*(value-mean(value)))/sum(dt^2) else 0
    gap<-diff(sort(unique(time)))
    stats<-c(stats,slope=slope,span=if(length(time)) diff(range(time)) else 0,
     mean_gap=if(length(gap)) mean(gap) else 0,roughness=if(length(value)>1L) mean(diff(value)^2) else 0)
    cuts<-seq(window[1L],window[2L],length.out=5L)
    for(j in 1:4) {at<-time>=cuts[j]&time<cuts[j+1L];stats<-c(stats,stats::setNames(c(sum(at),if(any(at)) mean(value[at]) else 0),paste0(c('count','mean'),'_window',j)))}
   }
   answer<-c(answer,stats::setNames(stats,paste(v,names(stats),sep=':')))
  }
  answer
 })
 f<-do.call(rbind,rows)
 if(any(!is.finite(f))) stop('Measurement feature overflow; rescale input units.')
 # Private standardisation changes grouping, not the declared public output
 # domain. No DP claim is made and these source-dependent scales are not emitted.
 spread<-apply(f,2L,stats::sd);spread[!is.finite(spread)|spread==0]<-1
 f<-sweep(sweep(f,2L,colMeans(f),'-'),2L,spread,'/')
 if(any(!is.finite(f))) stop('Measurement feature scaling overflow.')
 f
}

#' Generalise complete native measurement units into truthful interval sets
#'
#' Groups whole declared units, retaining all variables, episodes, repeats and
#' explicit statuses as SETS OF POSSIBLE cells. Cells are not invented observed
#' rows: presence, multiplicity and within-cell association are unspecified.
#' All members of a block receive exactly the same generalized payload. Positive
#' observation-set compatibility therefore matches whole blocks. Each block has
#' at least k units and sensitive proportion at most confidence; unions of
#' disjoint matching blocks preserve both bounds. This is a compatibility-model
#' guarantee, not DP, membership protection or arbitrary external-prior privacy.
#'
#' Actual sdcMicro MDAV or a deterministic farthest-group reference groups on
#' private standardized summary or temporal features without resampling clocks.
#' Attribute-unsafe blocks are merged within public strata until safe. Failure
#' of a complete stratum's category ceiling returns no output. Grouping and
#' merging are not globally optimal. Complete output shares the same blocks
#' across all canonical components. Only the legacy measurements-only route
#' requires explicit event exclusion; excluded payload is not protected.
#'
#' Prespecified numeric tasks publish per-block eligibility COUNTS and ranges
#' of observed unit statistics. Counts permit equal-unit conditional-mean bounds
#' without revealing which members were eligible. Custom/point learners are not
#' converted into interval-set analyses. Raw features, source maps and schedules
#' are kept only in a separate PRIVATE audit.
#' @param x Native longitudinal/clinical history. Complete payloads support mixed
#'   numeric/categorical measurements, events, event attributes and metadata.
#' @param k Minimum whole-block size, integer >=2.
#' @param confidence Maximum sensitive-category proportion in each block.
#' @param sensitive Complete named sensitive categories, or NULL to use the
#'   subjects$sensitive column. Required; no implicit vacuous category is added.
#' @param strata NULL, a public subject column, or complete named public strata.
#'   Grouping stays within strata; each must have at least k units.
#' @param method Actual mdav or deterministic farthest grouping.
#' @param features Summary moments/counts or additional actual-time/within-window
#'   temporal features. These are representations, not new original algorithms.
#' @param time_width Public positive width of time cells in native units.
#' @param value_width Public positive scalar or complete variable-named widths.
#' @param feature_window Finite public lower/upper extent for temporal features.
#' @param tasks Prespecified numeric tasks; default mean task for each variable.
#' @param exclude_events Explicitly exclude event/attribute tables; default error.
#' @param return_audit Return a separate PRIVATE source correspondence when TRUE.
#' @param payload auto uses complete joint sets for categorical/event input,
#'   otherwise the original numeric measurement output. complete retains every
#'   canonical component jointly. measurements selects the legacy numeric route
#'   with explicit event exclusion. anonymize() uses complete for native histories.
#' @param mixed_metric Complete-history grouping geometry: standardized_counts
#'   retains the count-feature Euclidean metric; hellinger uses square-root
#'   within-unit category/event proportions while retaining recording intensity.
#'   Both retain every level exactly in indexed coordinates; neither hashes labels.
#'   Hellinger requires native farthest grouping: actual MDAV restandardizes columns.
#' @param max_dense_bytes Explicit raw dense-table budget for the actual MDAV
#'   backend, before backend copies. Native farthest grouping does not densify
#'   sparse features or allocate an all-pairs distance matrix.
#' @param category_repair Complete-history policy. auto uses native capacity
#'   construction when fixed-k category caps are feasible, otherwise feasible
#'   merging; actual MDAV uses feasible merging. capacity selects that native
#'   rule explicitly. It requires N divisible by k and category counts <=
#'   (N/k)*floor(confidence*k) for fixed-size construction. feasible_first prefers a
#'   partner whose union meets the category ceiling, then minimum feature loss;
#'   if none exists it minimizes the remaining violation first. nearest retains
#'   the earlier distance-only merge reference. Both re-audit the result; neither
#'   claims globally optimal grouping.
#' @return la_measurement_release, or list(release,audit). Only release is the
#'   protected payload. Complete output retains static/episode metadata as shared
#'   possibilities; legacy numeric output excludes it. Original identifiers and
#'   noncanonical measurement/event extra columns remain private.
#' @export
anonymize_measurements <- function(x,k=4L,confidence=.8,sensitive=NULL,strata=NULL,
 method=c('mdav','farthest'),features=c('summary','temporal'),time_width=.1,
 value_width=.25,feature_window=c(0,1),tasks=NULL,exclude_events=FALSE,return_audit=FALSE,
 payload=c('auto','measurements','complete'),mixed_metric=c('standardized_counts','hellinger'),
 max_dense_bytes=256*1024^2,category_repair=c('auto','capacity','feasible_first','nearest')) {
 repair_declared<-!missing(category_repair)
 x<-la_assert_clinical(x);method<-match.arg(method);features<-match.arg(features)
 payload<-match.arg(payload)
 mixed_metric<-match.arg(mixed_metric)
 category_repair<-match.arg(category_repair)
 if(payload=='complete'||payload=='auto'&&(!exclude_events&&(nrow(x$events)||nrow(x$event_attributes))||
    any(x$dictionary$kind=='categorical')||!nrow(x$dictionary))) {
  if(exclude_events)stop('Complete output retains event components; choose payload="measurements" for explicit exclusion.')
  return(la_anonymize_complete(x,k,confidence,sensitive,strata,method,features,time_width,value_width,feature_window,tasks,return_audit,mixed_metric,max_dense_bytes,category_repair))
 }
 if(repair_declared)stop('category_repair selects the complete-history route; use payload="complete".')
 if(mixed_metric!='standardized_counts')stop('mixed_metric="hellinger" requires payload="complete"; no geometry is silently ignored.')
 scalar(k,'k',2,TRUE,FALSE);scalar(confidence,'confidence');scalar(time_width,'time_width')
 if(confidence>1||k>nrow(x$subjects)) stop('Require confidence <= 1 and at least k complete units.')
 for(v in list(exclude_events,return_audit)) if(!is.logical(v)||length(v)!=1L||is.na(v)) stop('Flags must be logical scalars.')
 if((nrow(x$events)||nrow(x$event_attributes))&&!exclude_events) stop('Explicitly exclude events/attributes; they are not protected by measurement sets.')
 if(!nrow(x$dictionary)||any(x$dictionary$kind=='categorical')) stop('Measurement sets require declared numeric variables; no implicit variable projection.')
 if(!is.numeric(feature_window)||length(feature_window)!=2L||any(!is.finite(feature_window))||diff(feature_window)<=0) stop('Declare a finite increasing feature window.')
 ids<-x$subjects$id;vars<-x$dictionary$variable
 if(is.null(sensitive)&&'sensitive'%in%names(x$subjects)) sensitive<-stats::setNames(as.character(x$subjects$sensitive),ids)
 if(!is.atomic(sensitive)||anyNA(sensitive)||is.null(names(sensitive))||anyDuplicated(names(sensitive))||!setequal(names(sensitive),ids)) stop('Require complete named sensitive labels.')
 sensitive<-as.character(sensitive[ids]);if(any(!nzchar(sensitive))) stop('Sensitive labels must be nonempty.')
 s<-la_public_strata(x,strata);if(anyNA(s)||any(!nzchar(s))) stop('Public strata must be complete nonempty labels.')
 if(length(value_width)==1L&&is.null(names(value_width))) value_width<-stats::setNames(rep(value_width,length(vars)),vars)
 value_width<-panel_scales(value_width,vars)
 if(is.null(tasks)) tasks<-lapply(vars,function(v) longitudinal_task('mean',paste0('mean_',v),variable=v))
 tasks<-la_task_list(tasks)
 if(any(!vapply(tasks,function(t) t$kind%in%c('mean','slope','change')&&is.null(t$analysis)&&length(t$options)==0,logical(1)))) stop('Only prespecified numeric mean/slope/change tasks without callbacks/options may enter this payload.')
 # Reconstruct public definitions to avoid carrying arbitrary added source fields.
 tasks<-lapply(tasks,function(t) do.call(longitudinal_task,t[intersect(names(t),names(formals(longitudinal_task)))]))
 values<-lapply(tasks,function(t) la_task_values(x,t));f<-la_measurement_features(x,features,feature_window)
 groups<-list();external_version<-NULL
 for(level in unique(s)) {
  at<-which(s==level)
  if(length(at)<k) stop('A declared public stratum has fewer than k units; no release returned.')
  if(max(table(sensitive[at]))/length(at)>confidence) stop('A complete stratum violates the sensitive ceiling; no feasible full-roster block partition.')
  if(method=='mdav') {
   if(!requireNamespace('sdcMicro',quietly=TRUE)) stop('Install sdcMicro for actual MDAV; no fallback is substituted.')
   z<-sdcMicro::microaggregation(as.data.frame(f[at,,drop=FALSE]),aggr=k,method='mdav')$mx
   if(!identical(dim(as.matrix(z)),dim(f[at,,drop=FALSE]))||any(!is.finite(as.matrix(z)))) stop('Invalid actual MDAV output.')
   key<-apply(as.matrix(z),1L,function(v) paste(as.integer(serialize(as.numeric(v),NULL,version=2)),collapse=','))
   blocks<-lapply(unique(key),function(q) at[key==q]);external_version<-as.character(utils::packageVersion('sdcMicro'))
  } else blocks<-lapply(curve_groups(f[at,,drop=FALSE],k),function(i) at[i])
  if(any(lengths(blocks)<k)) stop('External grouping violates whole-unit minimum size.')
  repeat {
   bad<-which(vapply(blocks,function(g) max(table(sensitive[g]))/length(g)>confidence,logical(1)))
   if(!length(bad)) break
   if(length(blocks)<2L) stop('Cannot repair sensitive block; no release returned.')
   i<-bad[1L];center<-colMeans(f[blocks[[i]],,drop=FALSE]);other<-setdiff(seq_along(blocks),i)
   loss<-vapply(other,function(j) sum((colMeans(f[blocks[[j]],,drop=FALSE])-center)^2),numeric(1))
   j<-other[which.min(loss)];blocks[[i]]<-c(blocks[[i]],blocks[[j]]);blocks<-blocks[-j]
  }
  groups<-c(groups,blocks)
 }
 if(anyDuplicated(unlist(groups))||!setequal(unlist(groups),seq_along(ids))) stop('Grouping lost or duplicated source units.')
 groups<-groups[sample.int(length(groups))];block<-character(length(ids))
 for(j in seq_along(groups)) block[groups[[j]]]<-paste0('b',j)
 permutation<-sample.int(length(ids));subjects<-data.frame(id=paste0('r',seq_along(ids)),block=block[permutation],
  stratum=unname(s[permutation]),sensitive=sensitive[permutation])
 sm<-data.frame(original_id=ids[permutation],released_id=subjects$id,block=subjects$block)
 ep<-x$episodes;ordinal<-integer(nrow(ep))
 for(id in ids) {at<-which(ep$id==id);ordinal[at[order(ep$start[at],ep$end[at],ep$episode_id[at])]]<-seq_along(at)}
 m<-x$measurements;owner<-match(ep$id[match(m$episode_id,ep$episode_id)],ids)
 episode<-ordinal[match(m$episode_id,ep$episode_id)];bin<-la_cell_bin(m$time,time_width)
 cells<-bounds<-list()
 for(j in seq_along(groups)) {
  g<-groups[[j]];name<-paste0('b',j);at<-which(owner%in%g)
  if(length(at)) {
   keys<-unique(data.frame(episode=episode[at],variable=m$variable[at],bin=bin[at],status=m$status[at]))
   for(h in seq_len(nrow(keys))) {
    q<-keys[h,];rows<-at[episode[at]==q$episode&m$variable[at]==q$variable&bin[at]==q$bin&m$status[at]==q$status]
    width<-value_width[q$variable];v<-m$value[rows]
    lo<-if(q$status=='observed') la_cell_bin(min(v),width)*width else NA_real_
    hi<-if(q$status=='observed') (la_cell_bin(max(v),width)+1)*width else NA_real_
    cells[[length(cells)+1L]]<-data.frame(block=name,episode=q$episode,variable=q$variable,status=q$status,
     time_lower=q$bin*time_width,time_upper=(q$bin+1)*time_width,value_lower=lo,value_upper=hi)
   }
  }
  for(task in names(tasks)) {
   v<-values[[task]][g];eligible<-is.finite(v)
   bounds[[length(bounds)+1L]]<-data.frame(block=name,stratum=unname(s[g[1L]]),task=task,eligible=sum(eligible),
    lower=if(any(eligible)) min(v[eligible]) else NA_real_,upper=if(any(eligible)) max(v[eligible]) else NA_real_)
  }
 }
 empty<-data.frame(block=character(),episode=integer(),variable=character(),status=character(),time_lower=numeric(),time_upper=numeric(),value_lower=numeric(),value_upper=numeric())
 r<-structure(list(subjects=subjects,cells=if(length(cells)) do.call(rbind,cells) else empty,
  task_bounds=do.call(rbind,bounds),dictionary=x$dictionary[c('variable','kind','unit')],
  method=paste('whole_unit_measurement_sets',method,features,sep='_'),
  parameters=list(k=k,confidence=confidence,method=method,features=features,feature_window=feature_window,
   time_width=time_width,value_width=value_width,tasks=tasks,external_version=external_version,
   cell_semantics='Optional possible cells; presence, multiplicity and within-cell association unknown'),
  privacy=list(k=k,confidence=confidence,family='whole_unit_positive_set_compatibility',
   scope='Whole identical block payloads; positive measurement/statistic compatibility only; no DP, membership or arbitrary external-prior guarantee'),
  time_unit=x$time_unit,time_reference=x$time_reference,protection_unit=x$protection_unit),class='la_measurement_release')
 check<-audit_measurements(r)
 if(!check$passed) stop('Independent whole-block audit failed; no release returned.')
 r$verification<-list(complete=TRUE,passed=TRUE)
 if(!return_audit) return(r)
 list(release=r,audit=list(subject_map=sm,strata=s,sensitive=stats::setNames(sensitive,ids),source_units=length(ids),excluded_events=nrow(x$events),
  excluded_event_attributes=nrow(x$event_attributes),static_projection=list(input_columns=names(x$subjects),
   output_columns=names(subjects),scope='Only declared stratum and sensitive roles retained; source identifiers and other static fields excluded'),
  scope='PRIVATE source correspondence; source clocks/features are not appended to release'))
}

#' Independently audit generalized measurement blocks and payload validity
#' @param x A la_measurement_release.
#' @return Private minimum block size, maximum sensitive proportion, payload
#'   counts and complete/passed. This does not certify arbitrary external knowledge.
#' @export
audit_measurements <- function(x) {
 if(inherits(x,'la_history_release'))return(la_audit_complete(x))
 allowed<-c('subjects','cells','task_bounds','dictionary','method','parameters','privacy','time_unit','time_reference','protection_unit','verification')
 if(!inherits(x,'la_measurement_release')||!all(names(x)%in%allowed)||!all(setdiff(allowed,'verification')%in%names(x))) stop('Malformed or extended measurement payload.')
 s<-x$subjects;c<-x$cells;b<-x$task_bounds
 if(!is.list(x$parameters)||!setequal(names(x$parameters),c('k','confidence','method','features','feature_window','time_width','value_width','tasks','external_version','cell_semantics'))||
  !is.list(x$privacy)||!setequal(names(x$privacy),c('k','confidence','family','scope'))) stop('Unexpected extended measurement parameters or privacy payload.')
 tt<-la_task_list(x$parameters$tasks)
 if(any(!vapply(tt,function(t) t$kind%in%c('mean','slope','change')&&is.null(t$analysis)&&!length(t$options)&&all(names(t)%in%names(formals(longitudinal_task))),logical(1)))) stop('Invalid public measurement task definitions.')
 if(!is.data.frame(x$dictionary)||!identical(names(x$dictionary),c('variable','kind','unit'))||anyNA(x$dictionary)||anyDuplicated(x$dictionary$variable)||
  any(!x$dictionary$kind%in%c('numeric','integer','ordinal','binary'))) stop('Invalid public numeric dictionary.')
 if(!is.data.frame(s)||!identical(names(s),c('id','block','stratum','sensitive'))||!all(vapply(s,is.character,logical(1)))||!nrow(s)||anyNA(s)||anyDuplicated(s$id)||any(!nzchar(as.matrix(s)))) stop('Invalid complete block roster.')
 if(!is.data.frame(c)||!identical(names(c),c('block','episode','variable','status','time_lower','time_upper','value_lower','value_upper'))||
  anyNA(c[c('block','episode','variable','status','time_lower','time_upper')])||any(!c$block%in%s$block)||
  any(!c$variable%in%x$dictionary$variable)||any(!c$status%in%c('observed','missing','not_measured'))||
  any(!is.finite(c$episode)|c$episode<1|c$episode!=floor(c$episode))||
  any(!is.finite(c$time_lower)|!is.finite(c$time_upper)|c$time_lower>=c$time_upper)||
  anyDuplicated(c[c('block','episode','variable','status','time_lower','time_upper')])) stop('Invalid possible measurement cells.')
 obs<-c$status=='observed'
 if(any(!is.finite(c$value_lower[obs]))||any(!is.finite(c$value_upper[obs]))||any(c$value_lower[obs]>=c$value_upper[obs])||
  any(!is.na(c$value_lower[!obs]))||any(!is.na(c$value_upper[!obs]))) stop('Invalid typed cell value bounds.')
 blocks<-unique(s$block);size<-vapply(blocks,function(g) sum(s$block==g),integer(1))
 q<-vapply(blocks,function(g) max(table(s$sensitive[s$block==g]))/sum(s$block==g),numeric(1))
 if(any(vapply(blocks,function(g) length(unique(s$stratum[s$block==g]))!=1L,logical(1)))) stop('A block spans public strata.')
 if(!is.data.frame(b)||!identical(names(b),c('block','stratum','task','eligible','lower','upper'))||
  nrow(b)!=length(blocks)*length(x$parameters$tasks)||anyNA(b[c('block','stratum','task','eligible')])||
  any(!b$block%in%blocks)||any(!b$task%in%names(x$parameters$tasks))||anyDuplicated(b[c('block','task')])||
  any(!is.finite(b$eligible)|b$eligible<0|b$eligible!=floor(b$eligible)|b$eligible>size[match(b$block,blocks)])) stop('Invalid public task-bound counts.')
 if(any(b$stratum!=s$stratum[match(b$block,s$block)])) stop('Task-bound strata mismatch.')
 good<-b$eligible>0
 if(any(!is.finite(b$lower[good]))||any(!is.finite(b$upper[good]))||any(b$lower[good]>b$upper[good])||
  any(!is.na(b$lower[!good]))||any(!is.na(b$upper[!good]))) stop('Invalid task identification bounds.')
 scalar(x$privacy$k,'k',2,TRUE,FALSE);scalar(x$privacy$confidence,'confidence')
 if(!identical(x$privacy$k,x$parameters$k)||!identical(x$privacy$confidence,x$parameters$confidence)) stop('Conflicting public block privacy parameters.')
 if(x$privacy$confidence>1) stop('Invalid sensitive ceiling.')
 list(complete=TRUE,passed=all(size>=x$privacy$k)&all(q<=x$privacy$confidence),
  minimum_support=min(size),maximum_posterior=max(q),units=nrow(s),blocks=length(blocks),possible_cells=nrow(c),
  scope='Identical complete block payloads; positive set/statistic compatibility; no external-prior or membership certificate')
}

la_validate_measurement_source <- function(x,bundle) {
 if(inherits(bundle$release,'la_history_release'))return(la_validate_complete_source(x,bundle))
 r<-bundle$release;a<-bundle$audit;audit_measurements(r)
 if(!is.list(a)||!is.data.frame(a$subject_map)) stop('Require separate private source correspondence for evaluation.')
 sm<-a$subject_map
 if(!identical(names(sm),c('original_id','released_id','block'))||anyNA(sm)||anyDuplicated(sm$original_id)||anyDuplicated(sm$released_id)||
  !setequal(sm$original_id,x$subjects$id)||!setequal(sm$released_id,r$subjects$id)||
  any(sm$block!=r$subjects$block[match(sm$released_id,r$subjects$id)])) stop('Invalid complete measurement-source map.')
 if(!identical(x$dictionary[c('variable','kind','unit')],r$dictionary)||!identical(x$time_unit,r$time_unit)||
  !identical(x$time_reference,r$time_reference)||!identical(x$protection_unit,r$protection_unit)) stop('Measurement source units/dictionary/clock mismatch.')
 at<-match(sm$released_id,r$subjects$id)
 if(any(r$subjects$stratum[at]!=a$strata[sm$original_id])||any(r$subjects$sensitive[at]!=a$sensitive[sm$original_id])) stop('Source labels do not match measurement roster.')
 ep<-x$episodes;ordinal<-integer(nrow(ep))
 for(id in x$subjects$id) {q<-which(ep$id==id);ordinal[q[order(ep$start[q],ep$end[q],ep$episode_id[q])]]<-seq_along(q)}
 m<-x$measurements;owner<-ep$id[match(m$episode_id,ep$episode_id)];episode<-ordinal[match(m$episode_id,ep$episode_id)]
 block<-sm$block[match(owner,sm$original_id)]
 key<-function(b,e,v,s) vapply(seq_along(b),function(i) paste(as.integer(serialize(list(b[i],as.integer(e[i]),v[i],s[i]),NULL,version=2)),collapse=','),character(1))
 c<-r$cells;groups<-split(seq_len(nrow(c)),key(c$block,c$episode,c$variable,c$status));keys<-key(block,episode,m$variable,m$status)
 for(i in seq_len(nrow(m))) {
  q<-groups[[keys[i]]]
  if(!length(q)) stop('Source measurement/status absent from generalized cell set.')
  hit<-c$time_lower[q]<=m$time[i]&m$time[i]<c$time_upper[q]
  if(m$status[i]=='observed') hit<-hit&c$value_lower[q]<=m$value[i]&m$value[i]<c$value_upper[q]
  if(!any(hit)) stop('Generalized cells do not truthfully contain the source measurement.')
 }
 for(name in names(r$parameters$tasks)) {
  v<-la_task_values(x,r$parameters$tasks[[name]])
  for(g in unique(sm$block)) {
   z<-v[sm$original_id[sm$block==g]];z<-z[is.finite(z)];b<-r$task_bounds[r$task_bounds$block==g&r$task_bounds$task==name,,drop=FALSE]
   if(length(z)!=b$eligible||length(z)&&any(z<b$lower|z>b$upper)) stop('Released task counts/bounds do not describe the original eligible population.')
  }
 }
 invisible(TRUE)
}

#' Print generalized measurement output without showing records
#' @param x Measurement-set release.
#' @param ... Unused.
#' @return Invisibly x.
#' @export
print.la_measurement_release <- function(x,...) {
 if(inherits(x,'la_history_release')) {
  cat('longanon complete-history sets:',nrow(x$subjects),'units;',length(unique(x$subjects$block)),'shared blocks\n')
  cat(nrow(x$cells),'numeric cells;',nrow(x$categorical_cells),'categorical cells;',nrow(x$event_cells),'event cells.\n')
  cat('All components are OPTIONAL possibilities, not reconstructed individual histories.\n')
  return(invisible(x))
 }
 cat('longanon measurement-set release:',nrow(x$subjects),'units;',length(unique(x$subjects$block)),'blocks\n')
 cat(nrow(x$cells),'OPTIONAL possible cells, not observed rows.\n');invisible(x)
}
