args<-commandArgs(TRUE)
if(length(args)!=6L)stop('Use SOURCE_RDS BUNDLE_RDS TRUTH_RDS ANALYSIS_RDS CENSUS_R NEW_OUTPUT.')
library(longanon);source(args[5])
if(file.exists(args[6]))stop('Output must be new.')
dir.create(args[6],recursive=TRUE)
x<-readRDS(args[1]);b<-readRDS(args[2]);truth<-readRDS(args[3]);a<-readRDS(args[4])
r<-b$release;s<-b$audit$subject_map;em<-b$audit$event_map
stopifnot(nrow(r$subjects)==nrow(x$subjects),nrow(r$events)==nrow(x$events),
 setequal(s$original_id,x$subjects$id),setequal(s$released_id,r$subjects$id),
 !anyDuplicated(s$original_id),!anyDuplicated(s$released_id),
 nrow(em)==nrow(x$events),!anyDuplicated(em$source_row),
 setequal(em$source_row,seq_len(nrow(x$events))))
key<-function(id,position)paste(id,position,sep='/')
map<-match(key(r$events$id,r$events$position),key(em$released_id,em$position))
stopifnot(!anyNA(map));rows<-em$source_row[map]
owner<-s$released_id[match(x$events$id[rows],s$original_id)]
stopifnot(identical(as.character(owner),r$events$id),
 identical(as.character(x$events$event[rows]),r$events$event),
 all(x$origin_times[rows]>=r$events$time_lower),all(x$origin_times[rows]<r$events$time_upper))
for(id in r$subjects$id) {
 at<-which(r$events$id==id);stopifnot(all(diff(x$events$position[rows[at]])>0))
}
census<-case_census(r);audit<-audit_temporal_events(r)
stopifnot(census$passed,audit$passed,census$patterns==audit$checked_patterns,
 census$minimum_support==audit$minimum_support,
 census$maximum_sensitive_proportion==audit$maximum_posterior)
u<-a$units;original_id<-s$original_id[match(u$id,s$released_id)]
score<-truth$indicators[cbind(match(original_id,rownames(truth$indicators)),
 match(u$query,colnames(truth$indicators)))]
stopifnot(length(score)==nrow(x$subjects)*8L,all(!u$lower|score),all(!score|u$upper))
z<-a$fractions;z$original<-unname(truth$rates[z$query]);z$width<-z$upper-z$lower
stopifnot(all(z$lower<=z$original+1e-12),all(z$upper>=z$original-1e-12))
write.csv(z,file.path(args[6],'source-checked-answers.csv'),row.names=FALSE)
write.csv(data.frame(source_units=nrow(x$subjects),source_events=nrow(x$events),
 released_events=nrow(r$events),event_retention=1,minimum_support=census$minimum_support,
 maximum_category_share=census$maximum_sensitive_proportion,patterns=census$patterns,
 unit_query_checks=length(score),source_checked=TRUE,public_checked=TRUE),
 file.path(args[6],'checks.csv'),row.names=FALSE)
cat('Independent invoice containment, complete point census and',length(score),'unit-query bounds passed.\n')
