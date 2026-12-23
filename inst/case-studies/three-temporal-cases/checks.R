# Independent literal-source estimators, not the public bound assemblers.
case_exact_pattern <- function(labels,time,q) {
 search<-function(step,previous) {
  at<-which(seq_along(labels)>previous&labels==q$pattern[step]&
    time>=q$window[1]&time<q$window[2])
  if(previous) at<-at[time[at]-time[previous]>=q$min_gap[step-1]&
                      time[at]-time[previous]<=q$max_gap[step-1]]
  if(!length(at))return(FALSE)
  if(step==length(q$pattern))return(TRUE)
  any(vapply(at,function(i)search(step+1L,i),logical(1)))
 }
 search(1L,0L)
}
case_event_truth <- function(x,queries) {
 e<-x$events
 t<-x$origin_times-as.numeric(ave(x$origin_times,e$id,FUN=min))
 out<-sapply(queries,function(q)vapply(x$subjects$id,function(id) {
  at<-which(e$id==id);at<-at[order(e$position[at])]
  case_exact_pattern(e$event[at],t[at],q)
 },logical(1)))
 matrix(as.numeric(out),nrow=nrow(x$subjects),dimnames=list(NULL,names(queries)))
}
case_exact_overlap <- function(e,labels,window) {
 points<-sort(unique(c(window,e$start,e$end)))
 points<-points[points>=window[1]&points<=window[2]]
 if(length(points)<2L)return(0)
 mid<-head(points,-1)+diff(points)/2
 occupied<-vapply(mid,function(t)all(vapply(labels,function(label)
   any(e$label==label&e$start<=t&t<e$end),logical(1))),logical(1))
 sum(diff(points)*occupied)
}
case_interval_truth <- function(x,queries) {
 out<-sapply(queries,function(q)vapply(x$subjects$id,function(id) {
  e<-x$intervals[x$intervals$id==id,]
  case_exact_overlap(e,q$labels,q$window)>=q$min_duration
 },logical(1)))
 matrix(as.numeric(out),nrow=nrow(x$subjects),dimnames=list(NULL,names(queries)))
}
case_check_events <- function(x,b) {
 r<-b$release;sm<-b$audit$subject_map;em<-b$audit$event_map
 canonical<-order(match(x$events$id,x$subjects$id),x$events$position)
 e<-x$events[canonical,,drop=FALSE];v<-r$events
 key<-function(id,pos)paste(id,pos,sep='/')
 at<-match(key(v$id,v$position),key(em$released_id,em$position))
 stopifnot(!anyNA(at),!anyDuplicated(em$source_row))
 rows<-em$source_row[at]
 clock<-x$origin_times[canonical]
 t<-clock-as.numeric(ave(clock,e$id,FUN=min))
 stopifnot(setequal(sm$original_id,x$subjects$id),setequal(sm$released_id,r$subjects$id),
   nrow(r$subjects)==nrow(x$subjects),
   all(e$event[rows]==v$event),all(t[rows]>=v$time_lower),all(t[rows]<v$time_upper),
   all(which(e$event%in%c('A','B','C'))%in%rows),
   all(sm$released_id[match(e$id[rows],sm$original_id)]==v$id),
   identical(as.character(r$subjects$sensitive),
     as.character(x$subjects$sensitive[match(sm$original_id[match(r$subjects$id,sm$released_id)],x$subjects$id)])))
 for(id in r$subjects$id)stopifnot(all(diff(e$position[rows[v$id==id]])>0))
 TRUE
}
case_check_intervals <- function(x,b) {
 r<-b$release;sm<-b$audit$subject_map
 stopifnot(nrow(x$subjects)==nrow(r$subjects),nrow(x$intervals)==nrow(r$intervals),
   setequal(sm$original_id,x$subjects$id),setequal(sm$released_id,r$subjects$id))
 profiles<-lapply(r$subjects$id,function(id) {
  z<-r$intervals[r$intervals$id==id,-1,drop=FALSE]
  z<-z[order(z$label,z$slot),,drop=FALSE];rownames(z)<-NULL;z
 })
 used<-rep(FALSE,length(profiles));size<-share<-numeric()
 for(i in seq_along(profiles))if(!used[i]) {
  g<-which(vapply(profiles,function(z)identical(z,profiles[[i]]),logical(1)))
  used[g]<-TRUE;size<-c(size,length(g))
  share<-c(share,max(table(r$subjects$sensitive[g]))/length(g))
 }
 stopifnot(min(size)>=r$privacy$k,max(share)<=r$privacy$confidence)
 for(id in x$subjects$id) {
  alias<-sm$released_id[match(id,sm$original_id)]
  a<-x$intervals[x$intervals$id==id,];a<-a[order(a$label,a$slot),]
  z<-r$intervals[r$intervals$id==alias,];z<-z[order(z$label,z$slot),]
  stopifnot(identical(a$label,z$label),identical(a$slot,z$slot),
    all(a$start>=z$start_lower),all(a$start<z$start_upper),
    all(a$end>=z$end_lower),all(a$end<z$end_upper),
    x$subjects$sensitive[match(id,x$subjects$id)]==r$subjects$sensitive[match(alias,r$subjects$id)])
 }
 list(minimum_support=min(size),maximum_sensitive_proportion=max(share))
}
