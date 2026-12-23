library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
s<-data.frame(id=paste0('s',1:16),sensitive=rep(c('a','b'),8))
make<-function(which) {
 D<-if(which==0)rbind(cbind(rep(2.02,8),rep(.96,8)),cbind(rep(.96,8),rep(2.02,8))) else
  rbind(cbind(rep(.96,4),rep(2.08,4)),cbind(rep(2.08,4),rep(.96,4)),matrix(2.08,8,2))
 rows<-do.call(rbind,lapply(1:16,function(i)do.call(rbind,lapply(1:2,function(w)
  data.frame(id=s$id[i],label=c('A','B','C'),start=rep((w-1)*10,3),end=rep((w-1)*10+D[i,w],3))))))
 interval_cohort(rows,s)
}
q<-list(total3=list(type='overlap',labels=c('A','B','C'),window=c(0,20),threshold=3))
a<-anonymize_interval_profiles(make(0),k=4,return_audit=TRUE)
b<-anonymize_interval_profiles(make(1),k=4,return_audit=TRUE)
stopifnot(identical(sort(lengths(a$audit$groups)),c(8L,8L)),
 identical(sort(lengths(b$audit$groups)),c(4L,4L,8L)),
 !identical(a$release$envelopes,b$release$envelopes),
 audit_interval_envelopes(a$release)$passed,audit_interval_synopsis(interval_synopsis(b$release))$passed)
# Finer PUBLIC rounding separates the literal zero/one rates without new grouping.
for(kind in 0:1) {
 r<-anonymize_interval_profiles(make(kind),k=4,time_width=.001,duration_width=.001)
 ans<-evaluate_interval_product(r,q)$answers
 stopifnot(ans$lower==kind,ans$upper==kind)
}
# Locking a safe exact class may leave fewer than k units. Reopen it rather than
# dropping the remainder or returning an invalid class.
partition<-getFromNamespace('la_profile_groups','longanon')
f<-matrix(c(rep(0,4),1,2),ncol=1);cat<-rep(c('a','b'),3)
g<-partition(f,cat,4,.8)
stopifnot(identical(sort(unlist(g)),1:6),all(lengths(g)>=4))
err(partition(matrix(1:6,ncol=1),rep('a',6),4,.8))
err(anonymize_interval_profiles(make(0),max_cells=1))
bad<-make(0);bad$intervals<-bad$intervals[-1,];err(anonymize_interval_profiles(bad,k=4))
bad<-make(0);bad$intervals$start[bad$intervals$slot==2]<-1;err(anonymize_interval_profiles(bad,k=4))
cat('Continuous source classes, rounded zero/one witness, eligible remainder, composition and unsupported shapes passed.\n')
