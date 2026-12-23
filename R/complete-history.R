# Joint possible-set output for the complete canonical native schema. Every
# component is indexed by the SAME disjoint unit blocks. Separate component
# releases would not, by themselves, establish this joint matching property.
la_history_key <- function(d) {
 if(!nrow(d))return(character())
 do.call(paste,c(lapply(d,function(v) {
  z<-if(is.numeric(v))sprintf('%.17g',v)else as.character(v)
  ifelse(is.na(v),'N',paste0('S',nchar(z),':',z))
 }),sep='|'))
}
la_history_ordinal <- function(x) {
 ep<-x$episodes;ord<-integer(nrow(ep))
 owner<-match(ep$id,x$subjects$id)
 if(nrow(ep))ord[order(owner,ep$start,ep$end,ep$episode_id)]<-sequence(tabulate(owner,nbins=nrow(x$subjects)))
 ord
}
la_history_features <- function(x,features,window,mixed_metric='standardized_counts') {
 la_build_mixed_features(x,features,window,mixed_metric)
}
la_history_groups <- function(f,s,sensitive,k,confidence,method,max_dense_bytes=256*1024^2,category_repair='feasible_first') {
 groups<-list();version<-NULL;routes<-character()
 for(level in unique(s)) {
  at<-which(s==level)
  if(length(at)<k)stop('A declared public stratum has fewer than k units; no release returned.')
  if(max(table(sensitive[at]))/length(at)>confidence)stop('A complete stratum violates the category ceiling; the requested full-roster partition is infeasible.')
  quota<-if(method=='farthest'&&category_repair=='capacity'&&confidence<1)
   la_capacity_groups(f,at,sensitive[at],k,confidence)else NULL
  route<-if(!is.null(quota))'capacity' else if(confidence==1)'none' else if(category_repair=='nearest')'nearest' else 'feasible_first'
  if(!is.null(quota))g<-quota else if(method=='mdav') {
   if(!requireNamespace('sdcMicro',quietly=TRUE))stop('Install sdcMicro for actual MDAV; no backend is silently substituted.')
   dense<-la_mixed_dense(f,at,max_dense_bytes)
   z<-as.matrix(sdcMicro::microaggregation(as.data.frame(dense),aggr=k,method='mdav')$mx)
   if(!identical(dim(z),dim(dense))||any(!is.finite(z)))stop('Invalid actual MDAV output.')
   keys<-la_history_key(as.data.frame(z));g<-lapply(unique(keys),function(q)at[keys==q])
   version<-as.character(utils::packageVersion('sdcMicro'))
  }else g<-la_mixed_curve_groups(f,at,k)
  if(any(lengths(g)<k))stop('Grouping violated the requested minimum block size.')
  repeat {
   bad<-which(vapply(g,function(i)max(table(sensitive[i]))/length(i)>confidence,logical(1)))
   if(!length(bad))break
   if(length(g)<2)stop('No category-safe full-roster block partition found.')
   i<-bad[1];center<-la_mixed_center(f,g[[i]]);other<-setdiff(seq_along(g),i)
   loss<-vapply(other,function(j) {z<-la_mixed_center(f,g[[j]])
    sum((z$dense-center$dense)^2)+sum((z$sparse-center$sparse)^2)},numeric(1))
   if(category_repair%in%c('capacity','feasible_first')) {
    share<-vapply(other,function(j){z<-sensitive[c(g[[i]],g[[j]])];max(table(z))/length(z)},numeric(1))
    feasible<-which(share<=confidence)
    # Once a compliant partner exists, do not merge same-category groups
    # merely because their features are closer. Otherwise prioritize the
    # smallest resulting ceiling violation, with feature distance as tie-break.
    chosen<-if(length(feasible))feasible[which.min(loss[feasible])]else order(share,loss,other)[1L]
    j<-other[chosen]
   }else j<-other[which.min(loss)]
   g[[i]]<-c(g[[i]],g[[j]]);g<-g[-j]
  }
  groups<-c(groups,g);routes<-c(routes,route)
 }
 if(anyDuplicated(unlist(groups))||!setequal(unlist(groups),seq_len(f$n)))stop('Grouping lost or duplicated units.')
 list(groups=groups,external_version=version,category_routes=sort(unique(routes)))
}
la_history_payload <- function(x,map,time_width,value_width) {
 ep<-x$episodes;ord<-la_history_ordinal(x)
 unit_block<-stats::setNames(map$block,map$original_id)
 blocks<-unit_block[ep$id];m<-x$measurements;e<-x$events
 mi<-match(m$episode_id,ep$episode_id);ei<-match(e$episode_id,ep$episode_id)
 numeric<-x$dictionary$kind[match(m$variable,x$dictionary$variable)]!='categorical'
 base<-data.frame(block=unname(blocks[mi]),episode=ord[mi],variable=m$variable,status=m$status,
  time_lower=la_cell_bin(m$time,time_width)*time_width)
 base$time_upper<-base$time_lower+time_width
 cells<-list();idx<-which(numeric)
 for(i in split(idx,la_history_key(base[idx,,drop=FALSE]))) {
  q<-base[i[1],,drop=FALSE];v<-m$value[i];w<-value_width[q$variable]
  q$value_lower<-if(q$status=='observed')la_cell_bin(min(v),w)*w else NA_real_
  q$value_upper<-if(q$status=='observed')(la_cell_bin(max(v),w)+1)*w else NA_real_
  cells[[length(cells)+1L]]<-q
 }
 empty<-data.frame(block=character(),episode=integer(),variable=character(),status=character(),time_lower=numeric(),time_upper=numeric(),value_lower=numeric(),value_upper=numeric())
 numeric_cells<-if(length(cells))do.call(rbind,cells)else empty
 categorical_cells<-base[!numeric,,drop=FALSE];categorical_cells$label<-m$label[!numeric]
 categorical_cells<-unique(categorical_cells)
 event_cells<-data.frame(block=unname(blocks[ei]),episode=ord[ei],event=e$event,
  time_lower=la_cell_bin(e$time,time_width)*time_width,
  time_upper=(la_cell_bin(e$time,time_width)+1)*time_width,source_order=e$source_order)
 event_cells<-unique(event_cells)
 ai<-match(x$event_attributes$event_id,e$event_id)
 attribute_cells<-data.frame(block=unname(blocks[ei[ai]]),episode=ord[ei[ai]],event=e$event[ai],
  time_lower=la_cell_bin(e$time[ai],time_width)*time_width,
  time_upper=(la_cell_bin(e$time[ai],time_width)+1)*time_width,source_order=e$source_order[ai],
  attribute=x$event_attributes$attribute,type=x$event_attributes$type,value=x$event_attributes$value)
 episode_cells<-unique(data.frame(block=unname(blocks),episode=ord,
  start_lower=la_cell_bin(ep$start,time_width)*time_width,start_upper=(la_cell_bin(ep$start,time_width)+1)*time_width,
  end_lower=la_cell_bin(ep$end,time_width)*time_width,end_upper=(la_cell_bin(ep$end,time_width)+1)*time_width))
 metadata<-list()
 add_metadata<-function(d,fields,block,episode,table) {
  for(field in fields) {
   v<-d[[field]]
   if(!is.atomic(v)||!is.null(dim(v)))stop('Native ',table,' metadata column ',field,' must be atomic; expand structured columns explicitly.')
   type<-paste(class(v),collapse='/')
   if(!length(type)||!nzchar(type))type<-typeof(v)
   for(b in unique(block)) {
    at<-which(block==b)
    for(o in unique(episode[at])) {
     z<-v[at[episode[at]==o]];missing<-anyNA(z);z<-z[!is.na(z)]
     row<-function(lo=NA_real_,hi=NA_real_,label=NA_character_,missing=FALSE)
      data.frame(block=b,table=table,episode=o,field=field,type=type,lower=lo,upper=hi,label=label,missing=missing)
     if(is.numeric(z)&&!inherits(z,c('Date','POSIXt','difftime'))&&all(is.finite(z))) {
      if(length(z))metadata[[length(metadata)+1L]]<<-row(min(z),max(z))
     }else for(label in sort(unique(as.character(z))))metadata[[length(metadata)+1L]]<<-row(label=label)
     if(missing)metadata[[length(metadata)+1L]]<<-row(missing=TRUE)
    }
   }
  }
 }
 add_metadata(x$subjects,setdiff(names(x$subjects),c('id','sensitive')),unname(unit_block[x$subjects$id]),rep(0L,nrow(x$subjects)),'subjects')
 add_metadata(ep,setdiff(names(ep),c('id','episode_id','start','end')),unname(blocks),ord,'episodes')
 meta_empty<-data.frame(block=character(),table=character(),episode=integer(),field=character(),type=character(),lower=numeric(),upper=numeric(),label=character(),missing=logical())
 out<-list(cells=numeric_cells,categorical_cells=categorical_cells,event_cells=event_cells,
  event_attribute_cells=unique(attribute_cells),episode_cells=episode_cells,
  metadata_cells=if(length(metadata))do.call(rbind,metadata)else meta_empty)
 lapply(out,function(d){rownames(d)<-NULL;d})
}
la_default_history_tasks <- function(x) {
 out<-list()
 for(v in x$dictionary$variable[x$dictionary$kind!='categorical'])out[[length(out)+1L]]<-longitudinal_task('mean',paste0('mean_',v),variable=v)
 if(nrow(x$measurements)||!nrow(x$events))out[[length(out)+1L]]<-longitudinal_task('record_count','measurement_records',options=list(table='measurements'))
 if(nrow(x$events))out[[length(out)+1L]]<-longitudinal_task('record_count','event_records',options=list(table='events'))
 # Names can collide with a user variable called measurement_records, etc.
 names<-make.unique(vapply(out,function(t)t$name,character(1)))
 for(i in seq_along(out))out[[i]]$name<-names[i]
 out
}
la_anonymize_complete <- function(x,k,confidence,sensitive,strata,method,features,time_width,value_width,feature_window,tasks,return_audit,mixed_metric="standardized_counts",max_dense_bytes=256*1024^2,category_repair='auto') {
 x<-la_assert_clinical(x);mixed_metric<-match.arg(mixed_metric,c('standardized_counts','hellinger'))
 if(method=='mdav'&&mixed_metric=='hellinger')stop('Actual sdcMicro MDAV standardizes columns internally. Use method="farthest" for Hellinger geometry, or mixed_metric="standardized_counts" with MDAV.')
 category_repair<-match.arg(category_repair,c('auto','capacity','feasible_first','nearest'))
 if(category_repair=='auto')category_repair<-if(method=='mdav')'feasible_first'else 'capacity'
 if(category_repair=='capacity'&&method=='mdav')stop('Capacity construction is native. Use farthest, or category_repair="feasible_first" with actual MDAV.')
 scalar(max_dense_bytes,'max_dense_bytes');scalar(k,'k',2,TRUE,FALSE);scalar(confidence,'confidence');scalar(time_width,'time_width')
 if(confidence>1||k>nrow(x$subjects))stop('Require confidence <= 1 and at least k complete units.')
 if(!is.logical(return_audit)||length(return_audit)!=1||is.na(return_audit))stop('return_audit must be TRUE or FALSE.')
 if(!is.numeric(feature_window)||is.complex(feature_window)||length(feature_window)!=2||any(!is.finite(feature_window))||diff(feature_window)<=0)stop('Declare a finite increasing feature_window.')
 ids<-x$subjects$id
 if(is.null(sensitive)&&'sensitive'%in%names(x$subjects))sensitive<-stats::setNames(as.character(x$subjects$sensitive),ids)
 if(is.null(sensitive)&&confidence==1)sensitive<-stats::setNames(rep('unspecified',length(ids)),ids)
 if(!is.atomic(sensitive)||anyNA(sensitive)||is.null(names(sensitive))||anyDuplicated(names(sensitive))||!setequal(names(sensitive),ids))stop('Supply complete named sensitive categories, or confidence=1 without a category declaration.')
 sensitive<-as.character(sensitive[ids]);if(any(!nzchar(sensitive)))stop('Sensitive categories must be nonempty.')
 s<-la_public_strata(x,strata)
 vars<-x$dictionary$variable[x$dictionary$kind!='categorical']
 if(length(vars)) {
  if(length(value_width)==1&&is.null(names(value_width)))value_width<-stats::setNames(rep(value_width,length(vars)),vars)
  value_width<-panel_scales(value_width,vars)
 }else value_width<-stats::setNames(numeric(),character())
 if(is.null(tasks))tasks<-la_default_history_tasks(x)
 tasks<-la_task_list(tasks)
 for(t in tasks) {
  if(!t$kind%in%c('mean','slope','change','category_fraction','record_count')||!is.null(t$analysis))stop('Complete sets support declared mean, slope, change, category_fraction and record_count tasks.')
  if(t$kind%in%c('mean','slope','change')&&length(t$options))stop('Numeric set tasks accept no point-statistic options.')
 }
 tasks<-lapply(tasks,function(t)do.call(longitudinal_task,t[intersect(names(t),names(formals(longitudinal_task)))]))
 values<-lapply(tasks,function(t)la_task_values(x,t))
 f<-la_history_features(x,features,feature_window,mixed_metric);grouping<-la_history_groups(f,unname(s),sensitive,k,confidence,method,max_dense_bytes,category_repair)
 groups<-grouping$groups;groups<-groups[sample.int(length(groups))]
 block<-character(length(ids));for(j in seq_along(groups))block[groups[[j]]]<-paste0('b',j)
 permutation<-sample.int(length(ids))
 subjects<-data.frame(id=paste0('r',seq_along(ids)),block=block[permutation],stratum=unname(s[permutation]),sensitive=sensitive[permutation])
 map<-data.frame(original_id=ids[permutation],released_id=subjects$id,block=subjects$block)
 payload<-la_history_payload(x,map,time_width,value_width)
 bounds<-list()
 for(j in seq_along(groups))for(name in names(tasks)) {
  v<-values[[name]][groups[[j]]];v<-v[is.finite(v)]
  bounds[[length(bounds)+1L]]<-data.frame(block=paste0('b',j),stratum=unname(s[groups[[j]][1]]),task=name,eligible=length(v),
   lower=if(length(v))min(v)else NA_real_,upper=if(length(v))max(v)else NA_real_)
 }
 r<-structure(c(list(subjects=subjects),payload,list(task_bounds=do.call(rbind,bounds),dictionary=x$dictionary[c('variable','kind','unit')],
  method=paste('whole_unit_complete_sets',method,features,mixed_metric,sep='_'),
  parameters=list(k=k,confidence=confidence,method=method,features=features,feature_window=feature_window,time_width=time_width,
   value_width=value_width,tasks=tasks,external_version=grouping$external_version,
   mixed_metric=mixed_metric,feature_engine='indexed_dense_sparse',category_repair=category_repair,
   category_routes=grouping$category_routes,
   cell_semantics='Joint OPTIONAL possible sets; no individual presence, multiplicity, linkage or temporal precedence inferred'),
  privacy=list(k=k,confidence=confidence,family='whole_unit_joint_positive_set_compatibility',
   scope='One shared block for all canonical components; positive set/statistic compatibility only; no DP, membership or arbitrary external-prior protection'),
  time_unit=x$time_unit,time_reference=x$time_reference,protection_unit=x$protection_unit)),class=c('la_history_release','la_measurement_release'))
 if(!la_audit_complete(r)$passed)stop('Joint complete-history content audit failed.')
 r$verification<-list(complete=TRUE,passed=TRUE)
 if(!return_audit)return(r)
 list(release=r,audit=list(subject_map=map,strata=s,sensitive=stats::setNames(sensitive,ids),source_units=length(ids),
  source_rows=c(measurements=nrow(x$measurements),events=nrow(x$events),event_attributes=nrow(x$event_attributes),episodes=nrow(x$episodes)),
  excluded_columns=list(measurements=setdiff(names(x$measurements),c('observation_id','episode_id','variable','time','value','status','label')),
   events=setdiff(names(x$events),c('event_id','episode_id','time','event','source_order'))),
  feature_profile=list(engine='indexed_dense_sparse',mixed_metric=mixed_metric,units=f$n,
   dense_columns=ncol(f$dense),sparse_columns=f$p,nonzeros=length(f$x),bytes=as.numeric(utils::object.size(f))),
  scope='PRIVATE complete-unit correspondence and retention ledger; never publish with release'))
}

la_audit_complete <- function(x) {
 tables<-c('cells','categorical_cells','event_cells','event_attribute_cells','episode_cells','metadata_cells')
 allowed<-c('subjects',tables,'task_bounds','dictionary','method','parameters','privacy','time_unit','time_reference','protection_unit','verification')
 if(!is.list(x)||anyDuplicated(names(x))||!setequal(setdiff(names(x),'verification'),setdiff(allowed,'verification')))
  stop('Malformed or extended joint history payload; private correspondence is not a public component.')
 if(!identical(x$privacy$family,'whole_unit_joint_positive_set_compatibility'))stop('Incorrect joint history protection model.')
 if(!is.character(x$time_unit)||length(x$time_unit)!=1||is.na(x$time_unit)||!nzchar(x$time_unit)||
    !is.character(x$time_reference)||length(x$time_reference)!=1||!x$time_reference%in%c('episode','person')||
    !is.character(x$protection_unit)||length(x$protection_unit)!=1||!x$protection_unit%in%c('person','case'))stop('Invalid joint history clock/unit declarations.')
 tasks<-la_task_list(x$parameters$tasks)
 base_parameters<-c('k','confidence','method','features','feature_window','time_width','value_width','tasks','external_version','cell_semantics')
 feature_parameters<-c(base_parameters,'mixed_metric','feature_engine')
 modern<-any(vapply(list(feature_parameters,c(feature_parameters,'category_repair'),
  c(feature_parameters,'category_repair','category_routes')),setequal,logical(1),y=names(x$parameters)))
 if(!modern&&!setequal(names(x$parameters),base_parameters))stop('Unexpected joint feature/producer parameters.')
 if(modern&&(!is.character(x$parameters$mixed_metric)||length(x$parameters$mixed_metric)!=1L||
    !x$parameters$mixed_metric%in%c('standardized_counts','hellinger')||!identical(x$parameters$feature_engine,'indexed_dense_sparse')))
  stop('Invalid joint grouping geometry or feature engine.')
 if(!is.null(x$parameters$category_repair)&&(!is.character(x$parameters$category_repair)||length(x$parameters$category_repair)!=1L||
    !x$parameters$category_repair%in%c('capacity','feasible_first','nearest')))stop('Invalid declared category repair.')
 if('category_routes'%in%names(x$parameters)) {
  routes<-x$parameters$category_routes
  permitted<-if(isTRUE(x$parameters$confidence==1))'none' else switch(x$parameters$category_repair,
   capacity=c('capacity','feasible_first'),feasible_first='feasible_first',nearest='nearest')
  if(!is.character(routes)||!length(routes)||anyDuplicated(routes)||!all(routes%in%permitted))
   stop('Invalid recorded category construction routes.')
 }
 if(any(!vapply(tasks,function(t) {
  if(!t$kind%in%c('mean','slope','change','category_fraction','record_count')||!is.null(t$analysis))return(FALSE)
  rebuilt<-tryCatch(do.call(longitudinal_task,t),error=function(e)NULL)
  identical(t,rebuilt)&&(!t$kind%in%c('mean','slope','change')||!length(t$options))
 },logical(1))))stop('Invalid or extended joint history task definitions.')
 d<-x$dictionary
 if(!is.data.frame(d)||!identical(names(d),c('variable','kind','unit'))||anyNA(d)||anyDuplicated(d$variable)||
    any(!d$kind%in%c('numeric','integer','ordinal','binary','categorical'))||any(!nzchar(d$variable)))stop('Invalid typed history dictionary.')
 for(t in tasks) {
  if(t$kind!='record_count') {
   i<-match(t$variable,d$variable)
   if(is.na(i)||((d$kind[i]=='categorical')!=(t$kind=='category_fraction')))stop('Task kind and dictionary disagree.')
  }else if(!is.null(t$variable)&&!t$variable%in%d$variable)stop('Unknown count variable.')
 }
 # Reuse the established independent numeric/block structural audit on a
 # projection, after checking the richer task definitions above. Its task
 # placeholders are internal and are never returned or published.
 basic<-x[setdiff(allowed,c(setdiff(tables,'cells'),'verification'))]
 basic$dictionary<-d[d$kind!='categorical',,drop=FALSE]
 basic$parameters<-basic$parameters[base_parameters]
 basic$parameters$tasks<-lapply(tasks,function(t)longitudinal_task('mean',t$name,variable='structural_audit'))
 class(basic)<-'la_measurement_release';a<-audit_measurements(basic)
 blocks<-unique(x$subjects$block)
 schemas<-list(
  categorical_cells=c('block','episode','variable','status','time_lower','time_upper','label'),
  event_cells=c('block','episode','event','time_lower','time_upper','source_order'),
  event_attribute_cells=c('block','episode','event','time_lower','time_upper','source_order','attribute','type','value'),
  episode_cells=c('block','episode','start_lower','start_upper','end_lower','end_upper'),
  metadata_cells=c('block','table','episode','field','type','lower','upper','label','missing'))
 for(name in names(schemas)) {
  z<-x[[name]]
  if(!is.data.frame(z)||!identical(names(z),schemas[[name]])||anyNA(z$block)||any(!z$block%in%blocks)||
     any(!is.finite(z$episode)|z$episode!=floor(z$episode)|z$episode<if(name=='metadata_cells')0 else 1)||anyDuplicated(z))
   stop('Invalid joint component: ',name)
  if(name%in%c('categorical_cells','event_cells','event_attribute_cells')) {
   if(any(!is.finite(z$time_lower)|!is.finite(z$time_upper)|z$time_lower>=z$time_upper))stop('Invalid joint time cells.')
  }
  if(name=='categorical_cells') {
   if(anyNA(z[c('variable','status')])||any(!z$variable%in%d$variable[d$kind=='categorical'])||
      any(!z$status%in%c('observed','missing','not_measured'))||
      any(is.na(z$label[z$status=='observed']))||
      any(!is.na(z$label[z$status!='observed'])))stop('Invalid categorical possible cells.')
  }
  if(name%in%c('event_cells','event_attribute_cells')) {
   if(anyNA(z$event)||any(!nzchar(z$event))||!is.numeric(z$source_order)||
      any(!is.na(z$source_order)&(!is.finite(z$source_order)|z$source_order<1|z$source_order!=floor(z$source_order))))stop('Invalid documentary event cells.')
  }
  if(name=='event_attribute_cells'&&(anyNA(z[c('attribute','type','value')])||any(!nzchar(z$attribute))||any(!nzchar(z$type))))stop('Invalid event attribute cells.')
  if(name=='episode_cells'&&any(!is.finite(as.matrix(z[3:6]))|z$start_lower>=z$start_upper|z$end_lower>=z$end_upper))stop('Invalid episode envelope cells.')
  if(name=='metadata_cells') {
   if(anyNA(z[c('table','field','type','missing')])||any(!z$table%in%c('subjects','episodes'))||
      any(!nzchar(z$field)|!nzchar(z$type))||!is.logical(z$missing)||
      any(z$table=='subjects'&z$episode!=0)||any(z$table=='episodes'&z$episode<1))stop('Invalid metadata possible sets.')
   numeric<-!is.na(z$lower)|!is.na(z$upper)
   if(any(numeric&(!is.finite(z$lower)|!is.finite(z$upper)|z$lower>z$upper|!is.na(z$label)|z$missing))||
      any(!numeric&!z$missing&is.na(z$label))||any(z$missing&(!is.na(z$label)|numeric)))stop('Invalid typed metadata values.')
  }
 }
 if(any(x$task_bounds$eligible==1&x$task_bounds$lower!=x$task_bounds$upper,na.rm=TRUE))stop('An attained singleton statistic needs identical extrema.')
 event_keys<-c('block','episode','event','time_lower','time_upper','source_order')
 if(any(!la_history_key(x$event_attribute_cells[event_keys])%in%la_history_key(x$event_cells[event_keys])))
  stop('An event attribute has no corresponding possible event cell.')
 episode_keys<-la_history_key(x$episode_cells[c('block','episode')])
 for(name in c('cells','categorical_cells','event_cells','event_attribute_cells'))
  if(any(!la_history_key(x[[name]][c('block','episode')])%in%episode_keys))stop('A component has no corresponding possible episode.')
 meta<-x$metadata_cells[x$metadata_cells$table=='episodes',c('block','episode'),drop=FALSE]
 if(any(!la_history_key(meta)%in%episode_keys))stop('Episode metadata has no corresponding possible episode.')
 a$possible_cells<-sum(vapply(x[tables],nrow,integer(1)))
 a$scope<-'One shared whole-unit block across all possible-set components and task information; positive compatibility, not DP or membership'
 a
}

la_validate_complete_source <- function(x,bundle) {
 r<-bundle$release;a<-bundle$audit;la_audit_complete(r)
 if(!is.list(a)||!is.data.frame(a$subject_map))stop('Require the separate private complete-unit source map.')
 m<-a$subject_map
 if(!identical(names(m),c('original_id','released_id','block'))||anyNA(m)||anyDuplicated(m$original_id)||anyDuplicated(m$released_id)||
    !setequal(m$original_id,x$subjects$id)||!setequal(m$released_id,r$subjects$id)||
    any(m$block!=r$subjects$block[match(m$released_id,r$subjects$id)]))stop('Invalid complete-unit source correspondence.')
 if(!identical(x$dictionary[c('variable','kind','unit')],r$dictionary)||!identical(x$time_unit,r$time_unit)||
    !identical(x$time_reference,r$time_reference)||!identical(x$protection_unit,r$protection_unit))stop('Source dictionary/clock mismatch.')
 at<-match(m$released_id,r$subjects$id)
 if(any(r$subjects$stratum[at]!=a$strata[m$original_id])||any(r$subjects$sensitive[at]!=a$sensitive[m$original_id]))stop('Source strata/categories do not match the published roster.')
 expected<-la_history_payload(x,m,r$parameters$time_width,r$parameters$value_width)
 for(name in names(expected)) {
  if(!identical(sort(la_history_key(expected[[name]])),sort(la_history_key(r[[name]]))))stop('Source/payload mismatch in ',name,'.')
 }
 for(name in names(r$parameters$tasks)) {
  v<-la_task_values(x,r$parameters$tasks[[name]])
  for(b in unique(m$block)) {
   z<-v[m$original_id[m$block==b]];z<-z[is.finite(z)]
   q<-r$task_bounds[r$task_bounds$block==b&r$task_bounds$task==name,,drop=FALSE]
   if(length(z)!=q$eligible||length(z)&&(!identical(as.numeric(min(z)),q$lower)||!identical(as.numeric(max(z)),q$upper)))
    stop('Published task counts/extrema do not describe the source population.')
  }
 }
 invisible(TRUE)
}

la_anonymize_table_sets <- function(data,id,sensitive,variables,k,confidence,method,tasks,return_audit,
 mixed_metric='standardized_counts',max_dense_bytes=256*1024^2,category_repair='auto') {
 ids<-if(is.null(id))paste0('private_row_',seq_len(nrow(data)))else as.character(data[[id]])
 subjects<-data.frame(id=ids)
 if(!is.null(sensitive))subjects$sensitive<-as.character(data[[sensitive]])
 ep<-data.frame(id=ids,episode_id=paste0('private_cell_',seq_len(nrow(data))),start=0,end=0)
 rows<-dictionary<-list()
 for(v in variables) {
  z<-data[[v]];numeric<-is.numeric(z)&&!inherits(z,c('Date','POSIXt','difftime'))
  if(!is.atomic(z)||!is.null(dim(z))||is.complex(z))stop('Column ',v,' needs an atomic numeric, categorical or logical representation.')
  if(numeric&&any(!is.na(z)&!is.finite(z)))stop('Non-finite observed numeric values in ',v,'; provide meaningful recorded values or explicit NA cells.')
  missing<-is.na(z)
  dictionary[[length(dictionary)+1L]]<-data.frame(variable=v,kind=if(numeric)'numeric'else 'categorical',
   unit=if(inherits(z,c('Date','POSIXt','difftime')))paste(class(z),collapse='/')else '')
  rows[[length(rows)+1L]]<-data.frame(observation_id=paste0('private_value_',length(rows)+1L,'_',seq_len(nrow(data))),
   episode_id=ep$episode_id,variable=v,time=0,
   value=if(numeric)as.numeric(z)else rep(NA_real_,nrow(data)),
   status=ifelse(missing,'missing','observed'),label=if(numeric)rep(NA_character_,nrow(data))else as.character(z))
 }
 x<-longitudinal_history(subjects,ep,do.call(rbind,rows),dictionary=do.call(rbind,dictionary),
  time_unit='cross_section_index',protection_unit='case')
 if(!is.null(tasks)) {
  tasks<-la_task_list(tasks)
  if(any(!vapply(tasks,function(t)t$kind%in%c('mean','category_fraction','record_count')&&
     identical(as.numeric(t$window),c(0,Inf))&&is.null(t$episode),logical(1))))stop('Cross-sectional sets accept full-column mean, category_fraction and record_count tasks, without episode/time restrictions.')
 }
 z<-la_anonymize_complete(x,k,confidence,NULL,NULL,if(method=='range')'farthest'else 'mdav','summary',1,.25,c(0,1),tasks,return_audit,mixed_metric,max_dense_bytes,category_repair)
 add<-function(r){class(r)<-c('la_tabular_set_release',class(r));r}
 if(return_audit) {
  z$release<-add(z$release)
  z$audit$input_domain<-'one declared row per unit; technical feature cells, no longitudinal time axis'
 }else z<-add(z)
 z
}
