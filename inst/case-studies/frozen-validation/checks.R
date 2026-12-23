# Literal grid-integration oracle. It never invokes a public analysis routine.
fv_overlap<-function(e,labels,window) {
 points<-sort(unique(c(window,e$start,e$end)))
 points<-points[points>=window[1]&points<=window[2]]
 if(length(points)<2L)return(0)
 mid<-utils::head(points,-1)+diff(points)/2
 hit<-vapply(mid,function(t)all(vapply(labels,function(a)
  any(e$label==a&e$start<=t&t<e$end),logical(1))),logical(1))
 sum(diff(points)*hit)
}
fv_truth<-function(x,queries) {
 values<-vapply(queries,function(q)vapply(x$subjects$id,function(id) {
  e<-x$intervals[x$intervals$id==id,]
  point<-function(z) {
   r<-e[e$label==z$label&e$slot==z$slot,]
   if(!nrow(r))NA_real_ else r[[z$endpoint]][1L]
  }
  switch(q$type,overlap=fv_overlap(e,q$labels,q$window),
   recurrence=min(vapply(q$slots,function(w)fv_overlap(e[e$slot==w,],q$labels,q$window),numeric(1))),
   time=point(q[c('label','slot','endpoint')]),lag=point(q$second)-point(q$first))
 },numeric(1)),numeric(nrow(x$subjects)))
 indicator<-matrix(0,nrow(values),ncol(values),dimnames=dimnames(values))
 for(j in seq_along(queries)) {
  at<-is.finite(values[,j]);q<-queries[[j]]
  indicator[at,j]<-if(is.null(q$direction)||q$direction=='ge')values[at,j]>=q$threshold else values[at,j]<=q$threshold
 }
 list(values=values,indicator=indicator,rates=colMeans(indicator))
}
fv_signature_audit<-function(r) {
 compact<-inherits(r,'la_interval_synopsis');s<-r$subjects
 keys<-lapply(s$id,function(id) {
  e<-if(compact)NULL else r$intervals[r$intervals$id==id,-1,drop=FALSE]
  if(!is.null(e)){e<-e[order(e$label,e$slot),];rownames(e)<-NULL}
  if(compact) {
   p<-s$profile[match(id,s$id)];v<-r$profiles[r$profiles$profile==p,-1,drop=FALSE]
  } else v<-if(is.null(r$envelopes))NULL else r$envelopes[r$envelopes$id==id,-1,drop=FALSE]
  if(!is.null(v)){v<-v[order(v$slot,v$subset),];rownames(v)<-NULL}
  serialize(list(e,v),NULL,version=2)
 })
 # No reuse of producer/auditor signature helpers or dictionary identifiers.
 groups<-list();used<-rep(FALSE,nrow(s))
 for(i in seq_len(nrow(s)))if(!used[i]) {
  g<-which(vapply(keys,function(z)identical(z,keys[[i]]),logical(1)))
  used[g]<-TRUE;groups[[length(groups)+1L]]<-g
 }
 sizes<-lengths(groups);share<-vapply(groups,function(g)max(table(s$sensitive[g]))/length(g),numeric(1))
 stopifnot(min(sizes)>=r$privacy$k,max(share)<=r$privacy$confidence)
 c(minimum_support=min(sizes),maximum_sensitive=max(share),signatures=length(groups))
}
fv_source_check<-function(x,b) {
 r<-b$release;map<-b$audit$subject_map
 stopifnot(nrow(r$subjects)==nrow(x$subjects),nrow(r$intervals)==nrow(x$intervals),
  setequal(map$original_id,x$subjects$id),setequal(map$released_id,r$subjects$id))
 envelope_checks<-0L
 for(id in x$subjects$id) {
  alias<-map$released_id[match(id,map$original_id)];a<-x$intervals[x$intervals$id==id,]
  z<-r$intervals[r$intervals$id==alias,]
  at<-match(paste(a$label,a$slot),paste(z$label,z$slot));stopifnot(!anyNA(at))
  z<-z[at,]
  stopifnot(all(a$start>=z$start_lower),all(a$start<z$start_upper),all(a$end>=z$end_lower),all(a$end<z$end_upper),
   r$subjects$sensitive[match(alias,r$subjects$id)]==x$subjects$sensitive[match(id,x$subjects$id)])
  waves<-sort(unique(a$slot));span<-vapply(waves,function(w)c(min(a$start[a$slot==w]),max(a$end[a$slot==w])),numeric(2))
  if(length(waves)>1L)stopifnot(all(span[2,-ncol(span)]<=span[1,-1]))
  if(!is.null(r$envelopes))for(w in waves)for(j in names(r$subsets)) {
   source<-a[a$slot==w&a$label%in%r$subsets[[j]],]
   d<-fv_overlap(source,r$subsets[[j]],c(0,30))
   v<-r$envelopes[r$envelopes$id==alias&r$envelopes$slot==w&r$envelopes$subset==j,]
   stopifnot(nrow(v)==1L,d>=v$lower-1e-12,d<=v$upper+1e-12,
    all(source$start>=v$time_lower),all(source$end<v$time_upper))
   envelope_checks<-envelope_checks+1L
  }
 }
 c(fv_signature_audit(r),envelope_checks=envelope_checks)
}
fv_check_answers<-function(x,b,truth,result) {
 map<-b$audit$subject_map;u<-result$units;totals<-result$answers
 for(name in colnames(truth$values)) {
  z<-u[u$query==name,];source_id<-map$original_id[match(z$id,map$released_id)]
  rows<-match(source_id,x$subjects$id);v<-truth$values[rows,name];at<-is.finite(v)
  stopifnot(all(z$eligible==at),all(z$lower_stat[at]<=v[at]+1e-10),all(z$upper_stat[at]>=v[at]-1e-10),
   all(z$indicator_lower<=truth$indicator[rows,name]),all(z$indicator_upper>=truth$indicator[rows,name]))
  a<-totals[totals$query==name,]
  stopifnot(a$lower<=truth$rates[name]+1e-12,a$upper>=truth$rates[name]-1e-12)
 }
 TRUE
}
