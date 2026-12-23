# Standalone changed-policy boundary case. NEW output dir is the only argument.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,!file.exists(args[1]))
library(longanon)
base<-system.file('case-studies','three-temporal-cases',package='longanon')
dir.create(args[1],recursive=TRUE);out<-normalizePath(args[1])
set.seed(381007)
ids<-paste0('private-',1:40);stable<-setNames(paste0('linked-',sample.int(40)),ids)
s<-data.frame(id=ids,sensitive=rep(c('a','b'),20))
d<-data.frame(id=rep(ids,each=2),time=as.vector(rbind(rep(0,40),1:40)),
 value=rep(c('start','target'),40))
source<-event_cohort(d,s)
make<-function(grid) {
 b<-anonymize_temporal_events(source,grid,k=10,L=2,confidence=.8,
   preserve='target',suppression='local',return_audit=TRUE)
 map<-setNames(unname(stable[b$audit$subject_map$original_id]),b$audit$subject_map$released_id)
 r<-b$release;r$subjects$id<-unname(map[r$subjects$id]);r$events$id<-unname(map[r$events$id])
 stopifnot(audit_temporal_events(r)$passed);r
}
files<-list(first=make(c(0,10.5,20.5,30.5,41)),second=make(c(0,19.5,29.5,41)))
payload<-list(releases=files,knowledge=list(known_point=list(event='target',time=20)),
 interpretation='Changed stable-key policy for requested longitudinal linkage; default random per-file aliases are not asserted stable.')
file<-file.path(out,'public-linked-files.rds');saveRDS(payload,file)
status<-system2(file.path(R.home('bin'),'Rscript'),
 c('--vanilla',shQuote(file.path(base,'public-history.R')),shQuote(file),shQuote(file.path(out,'analysis'))),
 env=paste0('R_LIBS=',shQuote(paste(.libPaths(),collapse=.Platform$path.sep))),
 stdout=file.path(out,'public-process.log'),stderr=file.path(out,'public-process-errors.log'))
stopifnot(status==0)
z<-readRDS(file.path(out,'analysis/audit.rds'))
stopifnot(all(z$per_release$candidates==10),z$joint$candidates==1,
 z$decision=='reject_declared_joint_knowledge_check')
# Independent direct interval containment intersection, without the new auditor.
sets<-lapply(files,function(r)unique(r$events$id[r$events$event=='target'&
 r$events$time_lower<=20&20<r$events$time_upper]))
stopifnot(length(Reduce(intersect,sets))==1L)
writeLines(c('Two independently passing outputs, explicit stable-key policy.',
 'Public-only joint candidates: 10,10 -> 1. This is a diagnostic counterexample,',
 'not a general serial protection method or an attack on default fresh aliases.'),
 file.path(out,'scope.txt'))
cat('Qualified linkage boundary case completed and independently checked.\n')
