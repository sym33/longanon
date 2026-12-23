customer_queries<-function()list(
 repeat90=temporal_query(c('purchase','purchase'),c(0,90)),
 late_activity=temporal_query('purchase',c(180,270)),
 burst14=temporal_query(rep('purchase',3),c(0,300),max_gap=14),
 recovery_order=temporal_query(c('cancellation','purchase'),c(0,300)),
 repeat30=temporal_query(c('purchase','purchase'),c(0,30)),
 quarter2_activity=temporal_query('purchase',c(90,180)),
 cancellation30=temporal_query(c('purchase','cancellation'),c(0,300),max_gap=30),
 triple90=temporal_query(rep('purchase',3),c(0,90)))
customer_requirements<-function()data.frame(query=names(customer_queries()),
 role=c(rep('primary',4),rep('reuse',4)),max_width=.05,decision_threshold=.20)

# Literal point-time source oracle: no production interval matcher or miner.
customer_point_match<-function(labels,times,q) {
 available<-times>=q$window[1]&times<q$window[2]
 reachable<-available&labels==q$pattern[1]
 if(length(q$pattern)>1)for(step in 2:length(q$pattern)) {
  next_reachable<-rep(FALSE,length(times))
  for(i in which(available&labels==q$pattern[step]))if(i>1L) {
   earlier<-seq_len(i-1L);gap<-times[i]-times[earlier]
   next_reachable[i]<-any(reachable[earlier]&gap>=q$min_gap[step-1]&gap<=q$max_gap[step-1])
  }
  reachable<-next_reachable
 }
 any(reachable)
}
customer_truth<-function(x,queries) {
 indicators<-vapply(queries,function(q)vapply(x$subjects$id,function(id) {
  at<-which(x$events$id==id);at<-at[order(x$events$position[at])]
  customer_point_match(x$events$event[at],x$origin_times[at],q)
 },logical(1)),logical(nrow(x$subjects)))
 rownames(indicators)<-x$subjects$id
 list(indicators=indicators,rates=colMeans(indicators))
}
