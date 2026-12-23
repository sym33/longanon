library(longanon)
sum_index<-longanon:::la_index_sum
build<-longanon:::la_history_features
dense<-longanon:::la_mixed_dense
center<-longanon:::la_mixed_center
distance<-longanon:::la_mixed_distances
err<-function(x)stopifnot(inherits(tryCatch({force(x);NULL},error=identity),'error'))
ids<-paste0('u',1:16);subjects<-data.frame(id=ids)
episodes<-data.frame(id=ids,episode_id=ids,start=0,end=4)
set.seed(122)
m<-do.call(rbind,lapply(seq_along(ids),function(i)data.frame(
 observation_id=paste0('v',i,'_',1:6),episode_id=ids[i],variable=c('score','score',rep('code',4)),
 time=c(0,3,0,1,2,3),value=c(rnorm(2),rep(NA_real_,4)),status='observed',
 label=c(NA,NA,sample(c('','x|y','S1:x','rare'),4,replace=TRUE)))))
at<-which(m$variable=='code');m$label[at[seq(4,length(at),by=4)]]<-paste0('private_code_',1:16)
e<-data.frame(event_id=paste0('e',1:32),episode_id=rep(ids,each=2),time=rep(c(.2,2.5),16),
 event=sample(c('visit','test','other'),32,replace=TRUE))
dict<-data.frame(variable=c('score','code'),kind=c('numeric','categorical'),unit=c('points',''))
x<-longitudinal_history(subjects,episodes,m,e,dict,time_unit='hours')
# Dense oracle: use ordinary contingency tables on this deliberately small
# case, with the former numerical reference implementation and explicit scaling.
numeric<-x;numeric$dictionary<-dict[1,,drop=FALSE];numeric$measurements<-m[m$variable=='score',]
for(features in c('summary','temporal')) {
 original<-longanon:::la_measurement_features(numeric,features,c(0,4))
 z<-m[m$variable=='code',];who<-factor(z$episode_id,levels=ids)
 extra<-cbind(as.numeric(table(who)),rep(0,16),as.matrix(table(who,factor(z$label,levels=sort(unique(z$label))))))
 labels<-sort(unique(e$event))
 for(label in labels) {
  extra<-cbind(extra,as.numeric(table(factor(e$episode_id[e$event==label],levels=ids))))
  if(features=='temporal')for(j in 1:4)
   extra<-cbind(extra,as.numeric(table(factor(e$episode_id[e$event==label&e$time>=j-1&e$time<j],levels=ids))))
 }
 oracle<-cbind(original,extra);s<-apply(oracle,2,sd);s[!is.finite(s)|s==0]<-1
 oracle<-sweep(sweep(oracle,2,colMeans(oracle),'-'),2,s,'/')
 f<-build(x,features,c(0,4),'standardized_counts')
 stopifnot(f$p>0)
 observed<-dense(f,1:16)
 stopifnot(isTRUE(all.equal(as.numeric(dist(observed)),as.numeric(dist(oracle)),tolerance=1e-11)))
 for(rows in list(1:16,c(2,4,7,11),1)) {
  c<-colMeans(oracle[rows,,drop=FALSE]);expected<-rowSums(sweep(oracle,2,c)^2)
  stopifnot(isTRUE(all.equal(as.numeric(distance(f,1:16,center(f,rows))),as.numeric(expected),tolerance=1e-11)))
 }
 # Bijective category renaming does not alter distances or impose numeric codes.
 renamed<-x;at<-which(renamed$measurements$variable=='code')
 levels<-sort(unique(renamed$measurements$label[at]))
 renamed$measurements$label[at]<-paste0('new_',match(renamed$measurements$label[at],rev(levels)))
 r<-build(renamed,features,c(0,4),'standardized_counts')
 stopifnot(isTRUE(all.equal(as.numeric(dist(dense(r,1:16))),as.numeric(dist(observed)),tolerance=1e-11)))
 err(dense(f,1:16,max_dense_bytes=1))
}
# Root-proportion distances have a separate exact oracle; no column variance
# weighting is applied to the categorical histogram block.
cat_x<-longitudinal_history(subjects,episodes,m[m$variable=='code',],dictionary=dict[2,,drop=FALSE],time_unit='hours')
f<-build(cat_x,'summary',c(0,4),'hellinger')
counts<-table(factor(cat_x$measurements$episode_id,levels=ids),cat_x$measurements$label)
root<-sqrt(counts/rowSums(counts))
stopifnot(isTRUE(all.equal(as.numeric(dist(dense(f,1:16))),as.numeric(dist(root)),tolerance=1e-11)))
# Nearly constant large counts are centered explicitly, retaining tiny contrasts
# that an uncentered raw-norm identity could cancel away.
v<-1e9+rep(0:3,4)
packed<-longanon:::la_pack_features(matrix(0,16,1),list(i=1:16,j=rep(1L,16),x=v,p=1L),'standardized_counts')
stopifnot(isTRUE(all.equal(as.numeric(dist(dense(packed,1:16))),as.numeric(dist(matrix(scale(v),16))),tolerance=1e-11)))
q<-longitudinal_task('category_fraction','rare',variable='code',options=list(level='rare'))
for(metric in c('standardized_counts','hellinger')) {
 out<-anonymize(x,k=4,confidence=1,tasks=q,control=list(mixed_metric=metric),return_audit=TRUE)
 stopifnot(audit_anonymized(out$release)$passed,
  out$release$parameters$mixed_metric==metric,
  !'feature_profile'%in%names(out$release),all(evaluate_longitudinal_tasks(x,out,q)$status=='ok'))
}
tab<-data.frame(id=ids,value=seq_along(ids),code=rep(c('one','two'),8))
out<-anonymize(tab,id='id',k=4,control=list(mixed_metric='hellinger'))
stopifnot(audit_anonymized(out)$passed,out$parameters$mixed_metric=='hellinger')
# A known counterexample to distance-only attribute repair: strongly separated
# categories offer a feasible opposite-category partner, while repeated nearest
# same-category unions can collapse an entire cohort unnecessarily.
f<-longanon:::la_pack_features(matrix(c(seq(0,.07,length.out=8),seq(10,10.07,length.out=8)),16,1),
 list(i=integer(),j=integer(),x=numeric(),p=0L),'standardized_counts')
label<-rep(c('A','B'),each=8)
old<-longanon:::la_history_groups(f,rep('all',16),label,2,.75,'farthest',category_repair='nearest')$groups
new<-longanon:::la_history_groups(f,rep('all',16),label,2,.75,'farthest',category_repair='feasible_first')$groups
stopifnot(max(lengths(new))<max(lengths(old)),min(lengths(new))>=2,
 all(vapply(new,function(i)max(table(label[i]))/length(i)<=.75,logical(1))),
 setequal(unlist(new),1:16),!anyDuplicated(unlist(new)))
# Exhaustive small category-count vectors check the constructive fixed-size
# feasibility certificate independently of a particular clustering outcome.
for(k in c(2L,3L,4L))for(C in c(.5,.75,1))for(a in 0:12)for(b in 0:(12-a)) {
 counts<-c(a,b,12-a-b);label<-rep(LETTERS[1:3],counts)
 small<-longanon:::la_pack_features(matrix(seq_len(12),12,1),list(i=integer(),j=integer(),x=numeric(),p=0L),'standardized_counts')
 groups<-longanon:::la_capacity_groups(small,1:12,label,k,C)
 feasible<-floor(C*k)>=1&&all(counts<=(12/k)*floor(C*k))
 if(feasible)stopifnot(!is.null(groups),all(lengths(groups)==k),setequal(unlist(groups),1:12),
  !anyDuplicated(unlist(groups)),all(vapply(groups,function(i)max(table(label[i]))/length(i)<=C,logical(1))))
 else stopifnot(is.null(groups))
}
cat('Indexed mixed geometry: dense and centroid oracles, category relabelling, Hellinger, cancellation, budgets and public source bounds passed.\n')

# The external backend restandardizes columns: do not mislabel that as Hellinger.
z<-try(anonymize(x,k=4,confidence=1,method="mdav",tasks=q,
 control=list(mixed_metric="hellinger")),silent=TRUE)
stopifnot(inherits(z,"try-error"),grepl("standardizes columns",as.character(z)))

# A non-divisible stratum uses the fallback, while a divisible stratum in
# the same release can use capacity. Old public objects retain their reader.
tab <- data.frame(id=paste0("route",1:21),score=1:21,
                  code=rep(c("x","y","z"),7),sensitive=rep(c("A","B"),length.out=21))
# The explicit strata are carried by the native route.
roster <- data.frame(id=tab$id,sensitive=tab$sensitive,
                     stratum=rep(c("fixed","remainder"),c(8,13)))
ep <- data.frame(id=tab$id,episode_id=tab$id,start=0,end=1)
m <- data.frame(observation_id=tab$id,episode_id=tab$id,variable="score",
                time=0,value=tab$score,status="observed")
d <- data.frame(variable="score",kind="numeric",unit="points")
source_history <- longitudinal_history(roster,ep,m,dictionary=d,time_unit="days")
mixed_routes <- anonymize(source_history,k=4,confidence=.75,control=list(strata="stratum"))
stopifnot(identical(mixed_routes$parameters$category_repair,"capacity"),
          identical(mixed_routes$parameters$category_routes,c("capacity","feasible_first")),
          audit_anonymized(mixed_routes)$passed,
          grepl("capacity / feasible_first",analyse_anon(mixed_routes)$protection$grouping,fixed=TRUE))
fallback <- anonymize(tab[1:13,],id="id",sensitive="sensitive",k=4,confidence=.75)
stopifnot(identical(fallback$parameters$category_routes,"feasible_first"),
          identical(sort(as.integer(table(fallback$subjects$block))),c(4L,4L,5L)))
older <- mixed_routes
older$parameters$category_routes <- NULL
stopifnot(identical(analyse_anon(older)$answers,analyse_anon(mixed_routes)$answers),
          grepl("unrecorded",analyse_anon(older)$protection$grouping),
          identical(anonymize(tab,id="id",sensitive="sensitive",k=4,confidence=1)$parameters$category_routes,"none"))
