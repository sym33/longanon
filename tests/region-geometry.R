library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
one<-data.frame(tl=0,tu=1,vl=0,vu=1)
stopifnot(identical(temporal_region_geometry(one)$regions,one),temporal_region_geometry(one)$area==1)
split<-data.frame(tl=c(0,0,.5),tu=c(1,.5,1),vl=0,vu=1)
stopifnot(identical(temporal_region_geometry(split)$regions,one))
overlap<-data.frame(tl=c(0,1),tu=c(3,2),vl=c(0,3),vu=c(1,4))
u<-temporal_region_geometry(overlap);h<-temporal_region_geometry(overlap,'hull')
stopifnot(u$area==4,u$added_area==0,h$area==6,h$added_area==2)
stopifnot(identical(temporal_region_geometry(u$regions)$regions,u$regions),
 identical(temporal_region_geometry(h$regions,'hull')$regions,h$regions))
point<-rbind(one,data.frame(tl=2,tu=2,vl=3,vu=4))
p<-temporal_region_geometry(point)$regions
stopifnot(any(p$tl==2&p$tu==2&p$vl==3&p$vu==4),temporal_region_geometry(point)$area==1)
# A point has information even though its two-dimensional area is zero.
zero<-temporal_region_geometry(data.frame(tl=0,tu=0,vl=-1,vu=1))
stopifnot(nrow(zero$regions)==1,zero$area==0)
inside<-function(box,t,v) any(box$tl<=t&box$tu>=t&box$vl<=v&box$vu>=v)
# Independent membership-grid oracle; includes point-only content and closures.
b<-rbind(overlap,data.frame(tl=1,tu=1,vl=-2,vu=-1))
u<-temporal_region_geometry(b)$regions;h<-temporal_region_geometry(b,'hull')$regions
for(t in seq(0,3,by=.25)) for(v in seq(-2,4,by=.25)) {
 old<-inside(b,t,v);stopifnot(identical(old,inside(u,t,v)))
 if(old) stopifnot(inside(h,t,v))
}
# Canonicalisation depends on covered content, not row order or duplicated rows.
stopifnot(identical(temporal_region_geometry(rbind(b,b[nrow(b):1,]))$regions,u))
err(temporal_region_geometry(data.frame(tl=2,tu=1,vl=0,vu=1)))
err(temporal_region_geometry(data.frame(tl=0,tu=Inf,vl=0,vu=1)))
cat('Exact union and hull-area oracles, no-overlap invariance, redundant splits, isolated points, idempotence and independent coverage grid passed.\n')

# Generated coverage checks use a cell-area oracle independent of the sweep.
set.seed(130000071L)
for(i in 1:60) {
 m<-matrix(sample(-2:4,24,replace=TRUE),ncol=4)
 b<-data.frame(tl=pmin(m[,1],m[,2]),tu=pmax(m[,1],m[,2]),vl=pmin(m[,3],m[,4]),vu=pmax(m[,3],m[,4]))
 u<-temporal_region_geometry(b);h<-temporal_region_geometry(b,'hull')
 stopifnot(identical(temporal_region_geometry(u$regions)$regions,u$regions),
  identical(temporal_region_geometry(h$regions,'hull')$regions,h$regions))
 for(t in seq(-2,4,by=.5)) for(v in seq(-2,4,by=.5)) {
  old<-inside(b,t,v);stopifnot(identical(old,inside(u$regions,t,v)))
  if(old) stopifnot(inside(h$regions,t,v))
 }
 # Independent fine-cell area integration on integer boundaries.
 area<-sum(vapply(seq(-1.75,3.75,by=.5),function(t)
  sum(vapply(seq(-1.75,3.75,by=.5),function(v) inside(b,t,v),logical(1))),integer(1)))*.25
 stopifnot(u$area==area)
 a<-b;c<-b;a$tu<-(b$tl+b$tu)/2;c$tl<-a$tu
 stopifnot(isTRUE(all.equal(temporal_region_geometry(rbind(a,c,b))$regions,u$regions)))
}
cat('Sixty generated coverage/area/subdivision oracle fixtures passed.\n')
