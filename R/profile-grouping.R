# Shared continuous-profile partitioner. Source indices never enter a release.
la_profile_groups <- function(f,sensitive,k,confidence,method='range',weights=NULL) {
 f<-as.matrix(f);n<-nrow(f)
 scalar(k,'k',2,TRUE,FALSE);scalar(confidence,'confidence')
 if(!n||!ncol(f)||any(!is.finite(f))||length(sensitive)!=n||anyNA(sensitive)||
   confidence>1||n<k||!method%in%c('range','mdav'))stop('Invalid continuous profile partition.')
 ok<-function(g)length(g)>=k&&max(table(sensitive[g]))<=confidence*length(g)+1e-12
 if(!ok(seq_len(n)))stop('Profile stratum is ineligible for k/category protection.')
 scale<-apply(f,2,stats::sd);scale[!is.finite(scale)|scale==0]<-1
 z<-sweep(f,2,scale,'/')
 if(is.null(weights))weights<-rep(1/ncol(f),ncol(f))
 if(length(weights)!=ncol(f)||any(!is.finite(weights))||any(weights<0)||!any(weights>0))stop('Invalid range weights.')
 bounds<-function(g)rbind(apply(z[g,,drop=FALSE],2,min),apply(z[g,,drop=FALSE],2,max))
 cost<-function(g) {b<-bounds(g);length(g)*sum((b[2,]-b[1,])*weights)}
 keys<-apply(f,1,function(v)la_interval_key(as.numeric(v)))
 exact<-unname(split(seq_len(n),factor(keys,levels=unique(keys))))
 locked<-exact[vapply(exact,ok,logical(1))]
 remaining<-setdiff(seq_len(n),unlist(locked,use.names=FALSE))
 # Preserve safe exact classes unless needed to make the remainder feasible.
 while(length(remaining)&&!ok(remaining)&&length(locked)) {
  j<-which.min(vapply(locked,function(g)cost(c(remaining,g))-cost(remaining),numeric(1)))
  remaining<-c(remaining,locked[[j]]);locked<-locked[-j]
 }
 blocks<-list()
 if(length(remaining)) {
  if(method=='mdav') {
   if(!requireNamespace('sdcMicro',quietly=TRUE))stop('Install sdcMicro for actual MDAV.')
   if(any(z[remaining,,drop=FALSE]== -999))stop('MDAV sentinel -999 occurs in standardized values.')
   v<-as.matrix(sdcMicro::microaggregation(as.data.frame(z[remaining,,drop=FALSE]),aggr=k,method='mdav')$mx)
   if(!identical(dim(v),dim(z[remaining,,drop=FALSE]))||any(!is.finite(v)))stop('Invalid actual MDAV result.')
   key<-apply(v,1,function(a)la_interval_key(as.numeric(a)))
   blocks<-unname(split(remaining,factor(key,levels=unique(key))))
  } else {
   left<-remaining
   while(length(left)>=2*k) {
    center<-colMeans(z[left,,drop=FALSE])
    d<-rowSums(sweep(sweep(z[left,,drop=FALSE],2,center,'-')^2,2,weights,'*'))
    g<-left[which.max(d)];left<-setdiff(left,g);b<-bounds(g)
    while(length(g)<k) {
     candidates<-z[left,,drop=FALSE]
     newlo<-t(pmin(t(candidates),b[1,]));newhi<-t(pmax(t(candidates),b[2,]))
     delta<-rowSums(sweep(newhi-newlo,2,weights,'*'))
     j<-which.min(delta);g<-c(g,left[j]);left<-left[-j];b<-bounds(g)
    }
    blocks[[length(blocks)+1L]]<-g
   }
   if(length(left))blocks[[length(blocks)+1L]]<-left
  }
  if(any(lengths(blocks)<k))stop('Actual grouping violates k.')
  repeat {
   bad<-which(!vapply(blocks,ok,logical(1)))
   if(!length(bad))break
   if(length(blocks)<2L)stop('Cannot repair profile composition.')
   i<-bad[1];b<-bounds(blocks[[i]]);others<-setdiff(seq_along(blocks),i)
   delta<-vapply(others,function(j) {
    a<-bounds(blocks[[j]]);u<-pmax(b[2,],a[2,])-pmin(b[1,],a[1,])
    (length(blocks[[i]])+length(blocks[[j]]))*sum(u*weights)-cost(blocks[[i]])-cost(blocks[[j]])
   },numeric(1))
   j<-others[which.min(delta)];blocks[[i]]<-c(blocks[[i]],blocks[[j]]);blocks<-blocks[-j]
  }
 }
 groups<-c(locked,blocks)
 stopifnot(identical(sort(unlist(groups,use.names=FALSE)),seq_len(n)),all(vapply(groups,ok,logical(1))))
 groups
}
