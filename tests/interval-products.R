library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
s<-data.frame(id=paste0('s',1:16),sensitive=rep(c('a','b'),8))
d<-do.call(rbind,lapply(1:16,function(i)do.call(rbind,lapply(1:2,function(w)
 data.frame(id=s$id[i],label=c('A','B','C'),start=rep((w-1)*10,3),
 end=rep((w-1)*10+if(i<=8).9 else 2,3))))))
x<-interval_cohort(d,s)
b<-anonymize_interval_envelopes(x,k=4,method='farthest',return_audit=TRUE)
full<-b$release;compact<-interval_synopsis(full)
stopifnot(audit_interval_synopsis(compact)$passed,
 !any(c('intervals','events','audit')%in%names(compact)),
 object.size(compact)<object.size(full))
q<-list(total=list(type='overlap',labels=c('A','B','C'),window=c(0,20),threshold=3),
 both=list(type='recurrence',labels=c('A','B','C'),window=c(0,20),threshold=1,slots=1:2),
 first=list(type='time',label='A',slot=1,endpoint='start',threshold=.5,direction='le'),
 missing=list(type='time',label='A',slot=3,endpoint='start',threshold=30),
 lag=list(type='lag',first=list(label='A',slot=1,endpoint='start'),
  second=list(label='A',slot=2,endpoint='start'),threshold=10))
a<-evaluate_interval_product(full,q,TRUE);z<-evaluate_interval_product(compact,q,TRUE)
old<-interval_envelope_overlap(full,c('A','B','C'),c(0,20),3,TRUE)
stopifnot(z$answers$lower[1]==old$fractions$lower,z$answers$upper[1]==old$fractions$upper,
 a$answers$mean_upper[a$answers$query=='lag']-a$answers$mean_lower[a$answers$query=='lag']<
 z$answers$mean_upper[z$answers$query=='lag']-z$answers$mean_lower[z$answers$query=='lag'],
 a$answers$lower[a$answers$query=='first']==1,
 z$answers$lower[z$answers$query=='first']==0,
 a$answers$eligible_units[a$answers$query=='missing']==0,
 is.na(a$answers$mean_lower[a$answers$query=='missing']))
# Literal subject-wise source values; no public bound assembler is reused.
for(name in names(q)) {
 values<-switch(name,total=ifelse(1:16<=8,1.8,4),both=ifelse(1:16<=8,.9,2),
  first=rep(0,16),missing=rep(NA_real_,16),lag=rep(10,16))
 for(out in list(a,z))for(i in seq_len(16)) {
  alias<-b$audit$subject_map$released_id[match(s$id[i],b$audit$subject_map$original_id)]
  row<-out$units[out$units$query==name&out$units$id==alias,]
  if(is.na(values[i]))stopifnot(!row$eligible) else stopifnot(
   row$lower_stat<=values[i]+1e-12,row$upper_stat>=values[i]-1e-12)
 }
}
# Duplicate dictionary identifiers do not create artificial privacy groups.
dup<-compact;first_profile<-dup$subjects$profile[1]
copy<-dup$profiles[dup$profiles$profile==first_profile,];copy$profile<-'different_key'
dup$profiles<-rbind(dup$profiles,copy);dup$subjects$profile[1]<-'different_key'
stopifnot(audit_interval_synopsis(dup)$minimum_support==audit_interval_synopsis(compact)$minimum_support)
bad<-compact;bad$subjects$original_id<-s$id;err(audit_interval_synopsis(bad))
bad<-compact;bad$profiles<-bad$profiles[-1,];err(audit_interval_synopsis(bad))
err(interval_synopsis(b));err(evaluate_interval_product(b,q))
badq<-q;badq$total$labels<-'unobserved';err(evaluate_interval_product(compact,badq))
cat('Compact projection, actual signature coalescing, full/compact source containment, timing information and explicit eligibility passed.\n')

# The old paired family can retain complete empty units. The public adapter
# must keep those units in predicate denominators and label mean eligibility.
ss<-rbind(s,data.frame(id=paste0('empty',1:4),sensitive=rep(c('a','b'),2)))
legacy<-anonymize_intervals(interval_cohort(d,ss),k=4,confidence=.8,method='farthest')
empty_result<-evaluate_interval_product(legacy,q,TRUE)
first<-empty_result$answers[empty_result$answers$query=='first',]
stopifnot(first$roster_units==20,first$eligible_units==16,
 first$lower==.8,first$upper==.8,
 sum(!empty_result$units$eligible[empty_result$units$query=='lag'])==4)
cat('Legacy paired output: full original denominator and endpoint mean eligibility passed.\n')
