library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
s<-data.frame(id=letters[1:8],sensitive=rep(c('a','b'),4))
d<-do.call(rbind,lapply(seq_len(8),function(i)data.frame(id=s$id[i],
 time=c(0,i/10,1+i/10,2+i/10),value=c('origin','A','B','A'))))
x<-event_cohort(d,s)
r<-anonymize_recurrent_events(x,seq(0,4,by=.1),k=4,L=2,confidence=.8,
 return_audit=TRUE)
stopifnot(audit_temporal_events(r$release)$passed,
 nrow(r$release$events)==nrow(x$events),r$audit$merges>0,
 setequal(r$release$parameters$preserve,c('origin','A','B')))
em<-r$audit$event_map;sm<-r$audit$subject_map
canonical<-order(match(x$events$id,x$subjects$id),x$events$position)
source<-x$events[canonical,];clock<-x$origin_times[canonical]
for(i in seq_len(nrow(em))) {
 z<-r$release$events[r$release$events$id==em$released_id[i]&
   r$release$events$position==em$position[i],]
 row<-em$source_row[i]
 stopifnot(nrow(z)==1,z$event==source$event[row],
   clock[row]>=z$time_lower,clock[row]<z$time_upper)
}
err(anonymize_recurrent_events(x,seq(0,4,by=.1),k=4,confidence=.8,max_merges=0))
bad<-x;bad$events$event[1]<-'unique_label'
err(anonymize_recurrent_events(bad,c(0,4),k=4,confidence=.8))
cat('Recurrent joint-grid merging: all-event containment, exact-point final audit, finite merge rejection and untimed infeasibility passed.\n')

# event_cohort can store rows in lexical id order; maps refer to roster-canonical rows.
s$id<-c('source1','source2','source10','source11','source3','source4','source12','source13')
d$id<-rep(s$id,each=4);z<-event_cohort(d,s)
b<-anonymize_recurrent_events(z,seq(0,4,by=.1),k=4,return_audit=TRUE)
e<-z$events[order(match(z$events$id,z$subjects$id),z$events$position),]
for(j in seq_len(nrow(b$audit$event_map))) {
 m<-b$audit$event_map[j,];v<-b$release$events
 q<-v[v$id==m$released_id&v$position==m$position,]
 stopifnot(identical(q$event,e$event[m$source_row]),
  m$released_id==b$audit$subject_map$released_id[match(e$id[m$source_row],b$audit$subject_map$original_id)])
}
