library(longanon)
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L,!file.exists(args[1]))
dir.create(args[1],recursive=TRUE);base<-normalizePath(args[1])
s<-data.frame(id=paste0('s',1:16),sensitive=rep(c('a','b'),8))
flat<-do.call(rbind,lapply(1:16,function(i)do.call(rbind,lapply(1:2,function(w)
 data.frame(id=s$id[i],label=c('A','B','C'),start=rep((w-1)*10,3),
  end=rep((w-1)*10+if(i<=8).9 else 2,3))))))
same_bits<-interval_cohort(flat,s)
set.seed(22001)
r<-anonymize_interval_envelopes(same_bits,k=4,method='farthest')
q<-list(total3=list(type='overlap',labels=c('A','B','C'),window=c(0,20),threshold=3))
a<-evaluate_interval_product(r,q)$answers
stopifnot(a$lower==0,a$upper==1,audit_interval_envelopes(r)$minimum_support==16)
write.csv(data.frame(known_profile='all subset/wave indicators identical',units=16,
 original_rate=.5,lower=a$lower,upper=a$upper,
 explanation='Binary proxy collapses quantitative within-pattern duration variation; increasing N does not distinguish these profiles'),
 file.path(base,'binary-collapse-witness.csv'),row.names=FALSE)

make<-function(reflect=FALSE) {
 d<-do.call(rbind,lapply(s$id,function(id)do.call(rbind,lapply(1:2,function(w) {
  starts<-c(0,1,2);ends<-starts+2
  if(reflect){a<-4-ends;ends<-4-starts;starts<-a}
  data.frame(id=id,label=c('A','B','C'),start=starts+(w-1)*10,end=ends+(w-1)*10)
 }))))
 set.seed(22002)
 anonymize_interval_envelopes(interval_cohort(d,s),k=4,method='farthest')
}
x<-make(FALSE);y<-make(TRUE);sx<-interval_synopsis(x);sy<-interval_synopsis(y)
stopifnot(identical(sx,sy))
query<-list(A_after1=list(type='time',label='A',slot=1,endpoint='start',threshold=1))
ax<-evaluate_interval_product(x,query)$answers;ay<-evaluate_interval_product(y,query)$answers
as<-evaluate_interval_product(sx,query)$answers
stopifnot(ax$lower==ax$upper,ay$lower==ay$upper,ax$lower==0,ay$lower==1,
 as$lower==0,as$upper==1)
write.csv(data.frame(source=c('original_order','time_reflection'),same_compact_product=TRUE,
 full_lower=c(ax$lower,ay$lower),full_upper=c(ax$upper,ay$upper),
 compact_lower=as$lower,compact_upper=as$upper),file.path(base,'synopsis-information-witness.csv'),row.names=FALSE)

controls<-list()
valid<-interval_cohort(flat,s)
unbalanced<-valid$intervals[!(valid$intervals$id==s$id[1]&valid$intervals$label=='C'&valid$intervals$slot==2),c('id','label','start','end')]
overlap<-do.call(rbind,lapply(s$id,function(id)data.frame(id=id,label=rep(c('A','B','C'),2),
 start=c(0,.1,.2,1,1.1,1.2),end=c(2,2.1,2.2,3,3.1,3.2))))
empty_s<-rbind(s,data.frame(id=paste0('empty',1:4),sensitive=rep(c('a','b'),2)))
inputs<-list(unbalanced=interval_cohort(unbalanced,s),overlapping_waves=interval_cohort(overlap,s),
 empty_units=interval_cohort(flat,empty_s))
for(name in names(inputs)) {
 message<-tryCatch({anonymize_interval_envelopes(inputs[[name]],k=4,method='farthest');'UNEXPECTED_ACCEPT'},error=conditionMessage)
 stopifnot(message!='UNEXPECTED_ACCEPT')
 controls[[name]]<-data.frame(case=name,enriched_status='explicitly_unsupported',reason=message)
}
write.csv(do.call(rbind,controls),file.path(base,'unsupported-input-controls.csv'),row.names=FALSE)


cat('Binary-collapse, intrinsic product-information and unsupported-input diagnostics passed.\n')
