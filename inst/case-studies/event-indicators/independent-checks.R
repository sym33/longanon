# Base-R application verifier. It does not call the production temporal
# auditor, token miner, source validator or indicator assembler.
case_census <- function(release) {
 s<-release$subjects;e<-release$events
 stopifnot(nrow(s)>0,!anyDuplicated(s$id),all(e$id%in%s$id),
   all(is.finite(e$time_lower)),all(is.finite(e$time_upper)),
   all(e$time_lower>=0),all(e$time_lower<e$time_upper))
 for(label in unique(e$event)) {
  b<-unique(e[e$event==label,c('time_lower','time_upper')])
  b<-b[order(b$time_lower,b$time_upper),,drop=FALSE]
  if(nrow(b)>1L) stopifnot(all(head(b$time_upper,-1)<=tail(b$time_lower,-1)))
 }
 for(id in s$id) {
  z<-e[e$id==id,,drop=FALSE];z<-z[order(z$position),,drop=FALSE]
  stopifnot(!anyDuplicated(z$position),all(diff(z$time_lower)>=0),
    all(diff(z$time_upper)>=0))
 }
 # Rank each part of the tuple independently, avoiding numeric formatting or
 # string-label collisions. The resulting dictionary differs from the producer.
 token_key<-paste(match(e$event,sort(unique(e$event))),
   match(e$time_lower,sort(unique(e$time_lower))),
   match(e$time_upper,sort(unique(e$time_upper))),sep='/')
 tokens<-match(token_key,sort(unique(token_key)))
 keys<-categories<-list()
 for(i in seq_len(nrow(s))) {
  at<-which(e$id==s$id[i]);at<-at[order(e$position[at])]
  a<-tokens[at]
  if(!length(a)) next
  one<-paste(a,0,sep='/')
  if(release$privacy$L==2L&&length(a)>1L) {
   pairs<-which(outer(seq_along(a),seq_along(a),'<'),arr.ind=TRUE)
   one<-c(one,paste(a[pairs[,1]],a[pairs[,2]],sep='/'))
  }
  one<-unique(one)
  keys[[length(keys)+1L]]<-one
  categories[[length(categories)+1L]]<-rep(as.character(s$sensitive[i]),length(one))
 }
 counts<-table(unlist(keys,use.names=FALSE),unlist(categories,use.names=FALSE))
 support<-rowSums(counts)
 ceiling<-if(length(support)) apply(counts/support,1,max) else numeric()
 list(patterns=length(support),minimum_support=if(length(support))min(support) else NA_real_,
   maximum_sensitive_proportion=if(length(ceiling))max(ceiling) else NA_real_,
   passed=length(support)>0&&all(support>=release$privacy$k)&all(ceiling<=release$privacy$confidence),
   support=support,ceiling=ceiling)
}

case_source_check <- function(original,bundle,event,public,thresholds,probabilities) {
 r<-bundle$release;sm<-bundle$audit$subject_map;em<-bundle$audit$event_map
 a<-original$events;b<-r$events
 stopifnot(setequal(sm$original_id,original$subjects$id),
   setequal(sm$released_id,r$subjects$id),
   !anyDuplicated(sm$original_id),!anyDuplicated(sm$released_id),
   nrow(original$subjects)==nrow(r$subjects),
   nrow(em)==nrow(b),!anyDuplicated(em$source_row),
   all(em$source_row>=1&em$source_row<=nrow(a)))
 expected_sensitive<-original$subjects$sensitive[match(
   sm$original_id[match(r$subjects$id,sm$released_id)],original$subjects$id)]
 stopifnot(identical(as.character(r$subjects$sensitive),
                     as.character(expected_sensitive)))
 key<-function(id,position) paste(id,position,sep='/')
 map<-match(key(b$id,b$position),key(em$released_id,em$position))
 stopifnot(!anyNA(map))
 rows<-em$source_row[map]
 owner<-sm$released_id[match(a$id[rows],sm$original_id)]
 relative<-original$origin_times-as.numeric(ave(original$origin_times,a$id,FUN=min))
 stopifnot(identical(as.character(owner),as.character(b$id)),
   identical(as.character(a$event[rows]),as.character(b$event)),
   all(relative[rows]>=b$time_lower),all(relative[rows]<b$time_upper),
   all(which(a$event==event)%in%rows))
 for(id in original$subjects$id) {
  selected<-rows[owner==sm$released_id[match(id,sm$original_id)]]
  stopifnot(all(diff(a$position[selected])>0))
 }
 original_first<-which(a$event==event)
 original_first<-original_first[!duplicated(a$id[original_first])]
 t<-relative[original_first];n<-nrow(original$subjects);m<-length(t)
 stopifnot(public$counts$roster_units==n,
   public$counts$units_with_recorded_target==m,
   public$counts$preserved_target_events==sum(a$event==event))
 mean_value<-if(m)mean(t) else NA_real_
 if(m) stopifnot(public$mean$lower<=mean_value,mean_value<public$mean$upper)
 quantiles<-if(m) as.numeric(quantile(t,probabilities,type=1)) else rep(NA_real_,length(probabilities))
 if(m) stopifnot(all(public$quantiles$lower<=quantiles),
                  all(quantiles<public$quantiles$upper))
 conditional<-if(m) vapply(thresholds,function(cut)mean(t<cut),numeric(1)) else rep(NA_real_,length(thresholds))
 full<-vapply(thresholds,function(cut)sum(t<cut)/n,numeric(1))
 stopifnot(all(public$fractions$lower_full_roster<=full),
   all(public$fractions$upper_full_roster>=full))
 if(m) stopifnot(all(public$fractions$lower_conditional<=conditional),
                all(public$fractions$upper_conditional>=conditional))
 list(mean=mean_value,quantiles=quantiles,
   fractions=data.frame(threshold=thresholds,original_full_roster=full,
     original_conditional=conditional),complete_source_check=TRUE)
}
