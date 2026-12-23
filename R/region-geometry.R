#' Canonicalise temporal rectangles and quantify geometric coarsening
#'
#' Preserves the exact closed rectangle union in union mode. Hull mode fills
#' vertical gaps only where rectangles overlap in time, an explicit further
#' generalisation. Redundant endpoint rows and harmless subdivisions do not
#' create extra observations. Isolated zero-duration rectangles are retained.
#' Area is a geometric precision diagnostic in the supplied units, not a
#' scientific utility or privacy certificate. Zero-time regions have zero area
#' even when they contain considerable information.
#' @param regions Numeric data frame or matrix with tl, tu, vl, vu columns.
#' @param combine Exact union or vertical hull generalisation.
#' @return Canonical regions, input/output union area and added area.
#' @export
#' @examples
#' b <- data.frame(tl = c(0, 1), tu = c(3, 2), vl = c(0, 3), vu = c(1, 4))
#' exact <- temporal_region_geometry(b, "union")
#' hull <- temporal_region_geometry(b, "hull")
#' c(exact_area = exact$area, hull_area = hull$area, added_area = hull$added_area)
temporal_region_geometry <- function(regions,combine=c('union','hull')) {
 combine<-match.arg(combine);x<-la_region_matrix(regions)
 before<-la_region_area(x)
 y<-la_region_sweep(x,combine)
 after<-la_region_area(y)
 list(regions=as.data.frame(y),input_area=before,area=after,
      added_area=max(0,after-before),combine=combine,
      scope='Geometry in supplied units only; no observation count, clinical utility or privacy guarantee')
}
la_region_matrix <- function(x) {
 cols<-c('tl','tu','vl','vu')
 if(!is.data.frame(x)&&!is.matrix(x)||is.null(colnames(x))||!all(cols%in%colnames(x))) stop('Require tl, tu, vl, vu regions.')
 if(is.data.frame(x)&&!all(vapply(x[cols],is.numeric,logical(1)))) stop('Region coordinates must be numeric.')
 x<-as.matrix(x[,cols,drop=FALSE])
 if(!is.numeric(x)||is.complex(x)||any(!is.finite(x))||any(x[,'tl']>x[,'tu'])||any(x[,'vl']>x[,'vu'])) stop('Invalid finite rectangle bounds.')
 if(nrow(x)&&any(!is.finite(c(x[,'tu']-x[,'tl'],x[,'vu']-x[,'vl'])))) stop('Region range overflow; rescale units.')
 x
}
la_interval_union <- function(lo,hi) {
 if(!length(lo)) return(matrix(numeric(),ncol=2))
 at<-order(lo,hi);lo<-lo[at];hi<-hi[at];out<-list();l<-lo[1];u<-hi[1]
 if(length(lo)>1) for(i in 2:length(lo)) {
  if(lo[i]<=u) u<-max(u,hi[i]) else {out[[length(out)+1L]]<-c(l,u);l<-lo[i];u<-hi[i]}
 }
 do.call(rbind,c(out,list(c(l,u))))
}
la_region_area <- function(x) {
 if(!nrow(x)) return(0)
 cuts<-sort(unique(c(x[,'tl'],x[,'tu'])));area<-0
 if(length(cuts)>1) for(i in seq_len(length(cuts)-1L)) {
  # Avoid midpoint overflow for large coordinate offsets.
  active<-x[,'tl']<=cuts[i]&x[,'tu']>=cuts[i+1]
  if(any(active)) {
   v<-la_interval_union(x[active,'vl'],x[active,'vu'])
   area<-area+(cuts[i+1]-cuts[i])*sum(v[,2]-v[,1])
  }
 }
 if(!is.finite(area)) stop('Area overflow; rescale units.')
 area
}
la_region_sweep <- function(x,combine) {
 empty<-matrix(numeric(),nrow=0,ncol=4,dimnames=list(NULL,c('tl','tu','vl','vu')))
 if(!nrow(x)) return(empty)
 cuts<-sort(unique(c(x[,'tl'],x[,'tu'])));parts<-list()
 vertical<-function(active) {
  if(combine=='hull') matrix(c(min(x[active,'vl']),max(x[active,'vu'])),nrow=1) else
   la_interval_union(x[active,'vl'],x[active,'vu'])
 }
 if(length(cuts)>1) for(i in seq_len(length(cuts)-1L)) {
  active<-x[,'tl']<=cuts[i]&x[,'tu']>=cuts[i+1]
  if(!any(active)) next
  v<-vertical(active)
  parts[[length(parts)+1L]]<-cbind(tl=cuts[i],tu=cuts[i+1],vl=v[,1],vu=v[,2])
 }
 positive<-if(length(parts)) do.call(rbind,parts) else empty
 # Endpoint-only content is retained only when not already covered.
 for(t in cuts) {
  active<-x[,'tl']<=t&x[,'tu']>=t;v<-vertical(active)
  hit<-positive[,'tl']<=t&positive[,'tu']>=t
  covered<-la_interval_union(positive[hit,'vl'],positive[hit,'vu'])
  for(j in seq_len(nrow(v))) {
   if(nrow(covered)&&any(covered[,1]<=v[j,1]&covered[,2]>=v[j,2])) next
   parts[[length(parts)+1L]]<-matrix(c(t,t,v[j,]),nrow=1,dimnames=list(NULL,colnames(empty)))
  }
 }
 y<-unique(do.call(rbind,parts));out<-list()
 # Merge contiguous equal vertical bands; no redundant breakpoints remain.
 bands<-unique(y[,c('vl','vu'),drop=FALSE])
 for(i in seq_len(nrow(bands))) {
  z<-y[y[,'vl']==bands[i,1]&y[,'vu']==bands[i,2],,drop=FALSE]
  times<-la_interval_union(z[,'tl'],z[,'tu'])
  out[[i]]<-cbind(tl=times[,1],tu=times[,2],vl=bands[i,1],vu=bands[i,2])
 }
 y<-do.call(rbind,out);y<-y[order(y[,'tl'],y[,'tu'],y[,'vl'],y[,'vu']),,drop=FALSE]
 rownames(y)<-NULL;y
}
