library(longanon)
expect_error <- function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
# Independent combinatorial oracle, intentionally unlike prefix projection.
brute <- function(x,sensitive,k,L,beta,width) {
  d <- x$data
  key <- paste(d$value,floor(d$time/width),sep="@"); tokens <- match(key,unique(key))
  ids <- unique(d$id); seqs <- lapply(ids,function(id) tokens[d$id==id])
  patterns <- list()
  for(i in seq_along(seqs)) {
    s <- seqs[[i]]; seen <- character()
    for(len in seq_len(min(L,length(s)))) {
      indices <- combn(seq_along(s),len,simplify=FALSE)
      seen <- c(seen,vapply(indices,function(j) paste(s[j],collapse=":"),character(1)))
    }
    for(p in unique(seen)) patterns[[p]] <- c(patterns[[p]],i)
  }
  sa <- as.character(sensitive[ids]); levels <- sort(unique(sa)); prior <- table(factor(sa,levels=levels))/length(sa)
  bad <- vapply(patterns,function(i) {
    q <- table(factor(sa[i],levels=levels))/length(i)
    length(i)<k || any((q-prior)/prior > pmin(beta,-log(prior)))
  },logical(1))
  list(count=length(patterns),bad=sort(names(patterns)[bad]))
}
d <- do.call(rbind,lapply(1:8,function(i)
  data.frame(id=paste0("patient_",i),time=c(.1,.2,1.1,1.2),
             value=if(i==1) c("A","A","B","Z") else c("A","A","B","B"))))
x <- la_data(d,"events")
sensitive <- setNames(rep(c("s1","s2"),4),paste0("patient_",1:8))
for(L in 1:3) {
  a <- audit_event_patterns(x,sensitive,k=2,L=L,beta=1,time_width=1)
  b <- brute(x,sensitive,2,L,1,1)
  observed <- sort(vapply(a$violations,function(v) paste(v$pattern,collapse=":"),character(1)))
  stopifnot(a$complete,a$checked_patterns==b$count,identical(observed,b$bad))
}
r <- anonymize_event_patterns(x,sensitive,k=2,L=3,beta=1,time_width=1)
a <- audit_event_patterns(r)
stopifnot(a$passed,a$complete,nrow(r$subjects)==8,nrow(r$events)<nrow(x$data),
          !any(r$subjects$id %in% names(sensitive)),!any(rownames(r$subjects) %in% names(sensitive)),
          identical(sort(r$subjects$sensitive),sort(unname(sensitive))))
# Attribute disclosure can fail even when support >= k: event known only in s1.
d <- do.call(rbind,lapply(1:8,function(i)
  data.frame(id=paste0("p",i),time=c(.1,1.1),value=c("entry",if(i<=4) "sensitive_marker" else "other"))))
y <- la_data(d,"events"); sa <- setNames(rep(c("s1","s2"),each=4),paste0("p",1:8))
a <- audit_event_patterns(y,sa,k=2,L=1,beta=.5,time_width=1)
stopifnot(any(vapply(a$violations,function(z) z$attribute_violation&&!z$identity_violation,logical(1))))
ry <- anonymize_event_patterns(y,sa,2,2,.5,1)
stopifnot(audit_event_patterns(ry)$passed)
# Complete suppression retains the subject/sensitive roster and verifies empty histories.
z <- la_data(data.frame(id=paste0("p",1:4),time=.1,value=paste0("unique",1:4)),"events")
rz <- anonymize_event_patterns(z,setNames(paste0("s",1:4),paste0("p",1:4)),2,2,0,1)
stopifnot(nrow(rz$events)==0,nrow(rz$subjects)==4,audit_event_patterns(rz)$passed)
# Budget failures do not produce partially checked releases.
expect_error(audit_event_patterns(x,sensitive,2,3,1,1,max_patterns=1))
safe <- la_data(data.frame(id=rep(paste0("p",1:8),each=2),time=rep(c(.1,1.1),8),value=rep(c("A","B"),8)),"events")
expect_error(anonymize_event_patterns(safe,sa,2,2,1,1,max_patterns=1))
expect_error(anonymize_event_patterns(x,sensitive,k=20,L=2,beta=1,time_width=1))
expect_error(anonymize_event_patterns(x,sensitive[-1],2,2,1,1))
# A forged passed flag cannot fool the actual verifier.
forged <- r; forged$events$event[1] <- "unique_new_marker"
stopifnot(!audit_event_patterns(forged)$passed)
cat("Arbitrary subsequence oracle, attribute bounds, suppression and fail-closed verification passed.\n")
# Common-prior checking prevents a selected cohort from redefining away disclosure.
selected <- r
selected$subjects$sensitive[] <- "s1"
a <- audit_event_patterns(selected,reference=c(s1=.5,s2=.5))
stopifnot(!a$passed,any(vapply(a$violations,function(z) !length(z$pattern),logical(1))))
# The same typed event problem supports the main benchmark/study interfaces.
problem <- event_problem(x,sensitive,time_width=1)
fn <- function(z) anonymize_event_patterns(z,k=2,L=2,beta=1)
bench <- benchmark_methods(problem,list(pattern=fn),analyses=list(
  events=function(d) sum(d$observed)/length(unique(d$id))))
stopifnot(bench$runs$status=="ok",nrow(bench$metrics)==4)
study <- study_methods(function(i) problem,list(pattern=fn),
  list(cohort=function(d) length(unique(d$id))),truth=c(cohort=8),repetitions=2)
stopifnot(all(study$summary$bias==0),all(study$runs$subjects==8))
# Structural zero-history rows preserve cohort denominators in analysis views.
pz <- event_problem(z,setNames(paste0("s",1:4),paste0("p",1:4)),1)
rz <- anonymize_event_patterns(pz,k=2,L=2,beta=0)
ez <- evaluate_event_patterns(pz,rz,list(cohort=function(d) length(unique(d$id)),
  events=function(d) sum(d$observed)))
stopifnot(ez$analyses$released[ez$analyses$analysis=="cohort"]==4,
          ez$analyses$released[ez$analyses$analysis=="events"]==0)
