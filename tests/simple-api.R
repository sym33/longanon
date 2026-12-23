library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
d<-data.frame(private_id=paste0('PRIVATE_',1:24),age=seq_len(24),income=100+2*seq_len(24),sex=rep(c('a','b'),12),ignored=letters[1:24])
set.seed(13);r<-anonymize(d,id='private_id',variables=c('age','income'),sensitive='sex',k=4)
out<-extract_anon(r);a<-audit_anonymized(r)
stopifnot(a$passed,a$minimum_support>=4,a$maximum_sensitive_proportion<=.8,
 identical(names(out),c('.anon_id','sex','age','income')),identical(as.data.frame(r),out),
 max(abs(colMeans(out[c('age','income')])-colMeans(d[c('age','income')])))<1e-12,
 !grepl('PRIVATE_|ignored',paste(rawToChar(serialize(r,NULL),multiple=TRUE),collapse=''),useBytes=TRUE))
# Independent complete numeric-row census, ignoring aliases and not trusting groups.
key<-apply(out[c('age','income')],1,paste,collapse='|')
stopifnot(min(table(key))>=4,all(vapply(split(out$sex,key),function(z)max(table(z))/length(z)<=.8,logical(1))))
stopifnot(summary(r)$audit$passed)
invisible(capture.output(print(r)))
plain<-anonymize(d,variables='age',k=4)
stopifnot(plain$privacy$confidence==1,!'.sensitive'%in%names(extract_anon(plain)))
categorical<-anonymize(d,variables='ignored',k=4)
stopifnot(inherits(categorical,'la_tabular_set_release'),audit_anonymized(categorical)$passed)
bad<-d;bad$age[1]<-NA;missing<-anonymize(bad,variables='age',k=4)
stopifnot(audit_anonymized(missing)$passed,analyse_anon(missing)$answers$eligible_units[1]==23)
bad<-d;bad$private_id[2]<-bad$private_id[1];err(anonymize(bad,id='private_id',variables='age'))
bad<-r;bad$data$income[1]<-999;stopifnot(!audit_anonymized(bad)$passed)
bad<-r;bad$parameters$external_version<-list(private=d);err(audit_anonymized(bad))
err(extract_anon(list(release=r,audit=d)))
err(anonymize(d,id='private_id',sensitive='private_id',variables='age'))
# Actionable errors name columns/counts without printing private record values.
message_of<-function(x)tryCatch({force(x);''},error=function(e)conditionMessage(e))
stopifnot(grepl('typo',message_of(anonymize(d,id='typo',variables='age')),fixed=TRUE))
bad<-d;bad$income[1:2]<-c(Inf,-Inf)
diagnostic<-message_of(anonymize(bad,variables='income'))
stopifnot(grepl('income (2)',diagnostic,fixed=TRUE),!grepl('PRIVATE_',diagnostic,fixed=TRUE))
stopifnot(grepl('unknown',message_of(anonymize(d,variables='unknown')),fixed=TRUE))
# The interval data-frame route must give the same audited numerical product as
# explicit construction under the same seed, without importing discarded fields.
z<-data.frame(person=rep(1:12,each=2),state=rep(c('A','B'),12),begin=rep(c(0,1),12),
 finish=rep(c(3,4),12),category=rep(rep(c('a','b'),6),each=2),secret='DROP')
set.seed(3);i<-anonymize(z,id='person',label='state',start='begin',end='finish',sensitive='category',k=4)
x<-interval_cohort(data.frame(id=z$person,label=z$state,start=z$begin,end=z$finish),
 data.frame(id=1:12,sensitive=rep(c('a','b'),6)))
set.seed(3);explicit<-anonymize(x,k=4)
stopifnot(identical(i,explicit),audit_anonymized(i)$passed,'start_lower'%in%names(extract_anon(i)))
compact<-anonymize(x,k=4,product='synopsis');stopifnot(audit_anonymized(compact)$passed,is.list(extract_anon(compact)))
stopifnot(inherits(summary(r),'la_anon_summary'),inherits(summary(i),'la_anon_summary'),
 inherits(summary(compact),'la_anon_summary'),summary(i)$audit$passed,summary(compact)$audit$passed)
z$category[2]<-'other';err(anonymize(z,id='person',label='state',start='begin',end='finish',sensitive='category',k=4))
if(requireNamespace('sdcMicro',quietly=TRUE)) {
 md<-anonymize(d,variables=c('age','income'),sensitive='sex',k=4,method='mdav')
 stopifnot(audit_anonymized(md)$passed)
}
cat('Simple frame entry, independent actual-content audit, public extraction, original ID rejection and interval parity passed.\n')
