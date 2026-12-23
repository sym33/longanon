# Directly combine scores before quantization/noise; no private fitted weights.
la_prepare_direct_contrast <- function(x,estimands,epsilon,public_n,confidence=.95,resolution=1e-4) {
 p<-la_prepare_estimates(x,estimands,epsilon,public_n,confidence,resolution)
 if(is.null(p$group)) return(p)
 original<-longitudinal_contributions(x,p$specs)
 n<-sum(public_n);weights<-n/public_n[p$contrast];maximum<-max(weights)
 Q<-sum(vapply(original,function(s) ncol(s$values),integer(1)))
 allocation<-epsilon/Q*(1-1e-12);queries<-index<-scores<-list();j<-0L
 for(name in names(p$specs)) {
  s<-original[[name]];sign<-ifelse(s$groups==p$contrast[1L],1,-1)
  w<-unname((n/public_n)[s$groups]);v<-s$values
  if(ncol(v)==2L) v[sign<0,]<-v[sign<0,c('upper','lower'),drop=FALSE]
  v<-sweep(v,2L,mean(s$bounds),'-')*(w*sign)
  bounds<-c(-1,1)*maximum*diff(s$bounds)/2
  for(component in colnames(v)) {
   j<-j+1L;queries[[j]]<-la_integer_query(v[,component],bounds,resolution,n,allocation)
   index[[j]]<-data.frame(task=name,stratum='contrast',component=component,public_n=n)
  }
  scores[[name]]<-list(bounds=bounds,target=paste(s$target,'; direct centered public-stratum contrast'),reference=list(colMeans(v)))
 }
 p$queries<-queries;p$index<-index;p$scores<-scores;p$aggregation<-'direct'
 p
}
