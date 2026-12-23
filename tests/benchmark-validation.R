library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
good<-function(a,b) mean((a-b)^2)
a<-audit_utility_metric(1:8,good,equivalent=1:8,adverse=list(shuffled=c(8:1),coarsened=rep(0,8)))
stopifnot(a$passed);require_utility_audit(a)
blind<-audit_utility_metric(1:8,function(a,b) (mean(a)-mean(b))^2,equivalent=1:8,adverse=list(shuffled=8:1))
stopifnot(!blind$passed);err(require_utility_audit(blind))
summary<-audit_utility_metric(1:8,function(a,b) (mean(a)-mean(b))^2,equivalent=1:8,adverse=list(shuffled=8:1),role='summary')
require_utility_audit(summary,temporal=FALSE);err(require_utility_audit(summary))
identity_loss<-audit_utility_metric(1:8,function(a,b) good(a,b)+1,equivalent=1:8,adverse=list(shuffled=8:1))
stopifnot(!identity_loss$passed);err(require_utility_audit(identity_loss))
warn<-audit_utility_metric(1:8,function(a,b) {warning('calculation warning');good(a,b)},equivalent=1:8,adverse=list(shuffled=8:1))
stopifnot(!warn$passed,any(nzchar(warn$values$warnings)))
undefined<-audit_utility_metric(1:8,function(a,b) if(identical(b,8:1)) NA_real_ else 0,equivalent=1:8,adverse=list(shuffled=8:1))
stopifnot(!undefined$passed,nzchar(undefined$values$error[3]))
err(audit_utility_metric(1:8,good,adverse=list(shuffled=8:1)))
err(audit_utility_metric(1:8,good,equivalent=1:8,adverse=list(identity=8:1)))

r<-expand.grid(method=c('a','b'),profile=c('p1','p2'),risk=c('membership','attribute'),stringsAsFactors=FALSE)
r$population<-'cohort';r$threat<-'full-own-history';r$estimate<-.08;r$lower<-.06;r$upper<-.11
r$upper[r$method=='a'&r$profile=='p1']<-.09
r$estimate[r$method=='b'&r$profile=='p2']<-.2;r$lower[r$method=='b'&r$profile=='p2']<-.15;r$upper[r$method=='b'&r$profile=='p2']<-.25
s<-risk_budget_profiles(r,c(membership=.1,attribute=.1))
stopifnot(s$status[s$method=='a'&s$profile=='p1']=='admissible',
 s$status[s$method=='a'&s$profile=='p2']=='uncertain',
 s$status[s$method=='b'&s$profile=='p2']=='over_budget')
missing<-r[!(r$method=='a'&r$profile=='p1'&r$risk=='attribute'),]
s<-risk_budget_profiles(missing,c(membership=.1,attribute=.1))
stopifnot(s$status[s$method=='a'&s$profile=='p1']=='missing_risk')
wrong<-r;wrong$threat[1]<-'different';err(risk_budget_profiles(wrong,c(membership=.1,attribute=.1)))
err(risk_budget_profiles(rbind(r,r[1,]),c(membership=.1,attribute=.1)))
bad<-r;bad$lower[1]<-.9;err(risk_budget_profiles(bad,c(membership=.1,attribute=.1)))
# Method/profile punctuation cannot accidentally merge distinct profiles.
collision<-r[1:2,];collision$method<-c('a.b','a');collision$profile<-c('c','b.c');collision$risk<-'membership'
stopifnot(nrow(risk_budget_profiles(collision,c(membership=.1)))==2)
cat('Executed metric controls, blind-metric rejection, role/warning/error checks and uncertain multi-risk budget screening passed.\n')
