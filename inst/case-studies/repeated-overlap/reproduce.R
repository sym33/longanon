# Local actual-backend six-cohort follow-up. Only a NEW output directory argument.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)%in%c(1L,4L),!file.exists(args[1]))
N<-if(length(args)==4L)as.integer(args[2]) else 240L
R<-if(length(args)==4L)as.integer(args[3]) else 6L
seed_base<-if(length(args)==4L)as.integer(args[4]) else 410000L
stopifnot(N>=40,N%%2==0,R>=1,is.finite(seed_base))
library(longanon);stopifnot(packageVersion('longanon')>='0.21.0',requireNamespace('sdcMicro',quietly=TRUE))
base<-system.file('case-studies','repeated-overlap',package='longanon')
source(system.file('case-studies','three-temporal-cases','generate.R',package='longanon'))
source(system.file('case-studies','three-temporal-cases','checks.R',package='longanon'))
dir.create(args[1],recursive=TRUE);out<-normalizePath(args[1]);dir.create(file.path(out,'private'));dir.create(file.path(out,'public'))
sets<-list(AB=c('A','B'),AC=c('A','C'),BC=c('B','C'),ABC=c('A','B','C'))
queries<-list()
for(th in c(3,1,2.75,3.25))for(name in names(sets))
 queries[[paste0(name,'_',th)]]<-list(labels=sets[[name]],window=c(0,16),min_duration=th)
rows<-answers<-list()
source_check<-function(x,b) {
 r<-b$release;sm<-b$audit$subject_map
 stopifnot(nrow(r$subjects)==nrow(x$subjects),nrow(r$intervals)==nrow(x$intervals))
 for(id in x$subjects$id) {
  alias<-sm$released_id[match(id,sm$original_id)]
  a<-x$intervals[x$intervals$id==id,];v<-r$intervals[r$intervals$id==alias,]
  at<-match(paste(a$label,a$slot),paste(v$label,v$slot));v<-v[at,]
  stopifnot(!anyNA(at),all(a$start>=v$start_lower),all(a$start<v$start_upper),
   all(a$end>=v$end_lower),all(a$end<v$end_upper))
  if(!is.null(r$envelopes))for(w in unique(a$slot))for(j in names(r$subsets)) {
   z<-a[a$slot==w&a$label%in%r$subsets[[j]],]
   # Independent endpoint-grid integration, NOT min(end)-max(start).
   value<-case_exact_overlap(z,r$subsets[[j]],c(0,16))
   e<-r$envelopes[r$envelopes$id==alias&r$envelopes$slot==w&r$envelopes$subset==j,]
   stopifnot(nrow(e)==1,value>=e$lower-1e-12,value<=e$upper+1e-12)
  }
 }
 # Full actually published enriched signatures, independently serialized.
 ids<-r$subjects$id;v<-if(is.null(r$envelopes))NULL else r$envelopes
 signatures<-lapply(ids,function(id) {
  a<-r$intervals[r$intervals$id==id,-1,drop=FALSE];a<-a[order(a$label,a$slot),];rownames(a)<-NULL
  e<-if(is.null(v))NULL else v[v$id==id,-1,drop=FALSE]
  if(!is.null(e)){e<-e[order(e$slot,e$subset),];rownames(e)<-NULL};list(a,e)
 })
 used<-rep(FALSE,length(ids));sizes<-shares<-numeric()
 for(i in seq_along(ids))if(!used[i]) {
  g<-which(vapply(signatures,function(z)identical(z,signatures[[i]]),logical(1)));used[g]<-TRUE
  sizes<-c(sizes,length(g));shares<-c(shares,max(table(r$subjects$sensitive[g]))/length(g))
 }
 stopifnot(min(sizes)>=5,max(shares)<=.8)
 c(minimum_support=min(sizes),maximum_sensitive=max(shares))
}
for(rep in seq_len(R)) {
 x<-case_interval_source(N,2,seed_base+rep);truth<-colMeans(case_interval_truth(x,queries))
 saveRDS(list(source=x,truth=truth,seed=seed_base+rep),file.path(out,'private',paste0('source-',rep,'.rds')))
 bundles<-list(endpoint_mdav=anonymize_intervals(x,k=5,confidence=.8,method='mdav',return_audit=TRUE),
  enriched=anonymize_interval_envelopes(x,k=5,confidence=.8,method='mdav',return_audit=TRUE))
 for(method in c('endpoint_mdav','same_groups_boxes','enriched')) {
  b<-bundles[[if(method=='same_groups_boxes')'enriched' else method]]
  risk<-source_check(x,b);key<-paste0(rep,'-',method)
  saveRDS(b,file.path(out,'private',paste0(key,'.rds')))
  file<-file.path(out,'public',paste0(key,'.rds'))
  saveRDS(list(release=b$release,queries=queries,mode=if(method=='enriched')'enriched' else 'boxes'),file)
  target<-file.path(out,'public',paste0(key,'-analysis'))
  status<-system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(file.path(base,'public.R')),shQuote(file),shQuote(target)),
   env=paste0('R_LIBS=',shQuote(paste(.libPaths(),collapse=.Platform$path.sep))),
   stdout=file.path(out,paste0(key,'.log')),stderr=file.path(out,paste0(key,'-errors.log')))
  stopifnot(status==0)
  a<-read.csv(file.path(target,'answers.csv'));a$original<-truth[match(a$query,names(truth))]
  stopifnot(all(a$lower<=a$original+1e-12),all(a$upper>=a$original-1e-12))
  primary<-a$query%in%paste0(names(sets),'_3');secondary<-a$query%in%paste0(names(sets),'_1')
  rows[[key]]<-data.frame(replicate=rep,seed=seed_base+rep,method=method,
   minimum_support=risk[1],maximum_sensitive=risk[2],rows_retained=nrow(b$release$intervals),
   primary_width=mean((a$upper-a$lower)[primary]),primary_useful=mean((a$upper-a$lower)[primary]<=.10),
   secondary_width=mean((a$upper-a$lower)[secondary]),decoder_check_width=mean((a$upper-a$lower)[!primary&!secondary]),
   bytes=file.info(file)$size,source_checked=TRUE,public_only=TRUE)
  answers[[key]]<-cbind(replicate=rep,method=method,a)
  write.csv(do.call(rbind,rows),file.path(out,'runs.csv'),row.names=FALSE)
  cat(key,'verified primary width',rows[[key]]$primary_width,'\n');flush.console()
 }
}
write.csv(do.call(rbind,answers),file.path(out,'answers.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session-info.txt'))
cat(R,'repeated cohorts;',3*R,'alternatives;',48*R,'literal source-answer comparisons completed.\n')
