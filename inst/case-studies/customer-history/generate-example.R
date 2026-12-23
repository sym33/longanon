# Independent artificial teaching histories; not fitted to UCI or copied rows.
library(longanon)
schedules<-list(
 data.frame(time=c(0,20,100,200,210,220),value=c(rep('purchase',4),'cancellation','purchase')),
 data.frame(time=c(0,40,80,250),value='purchase'),
 data.frame(time=c(0,50,60,65,70,190,195),value=c('purchase','cancellation',rep('purchase',5))),
 data.frame(time=0,value='purchase'))
ids<-paste0('artificial',seq_len(40))
rows<-lapply(seq_along(ids),function(i)data.frame(id=ids[i],schedules[[(i-1L)%%4L+1L]]))
customer_histories<-event_cohort(do.call(rbind,rows),
 data.frame(id=ids,sensitive='not_assessed'),time_width=1)
customer_histories$time_unit<-'model_days';customer_histories$protection_unit<-'artificial_account'
args<-commandArgs(TRUE)
if(length(args)!=1L||file.exists(args[1]))stop('Use NEW_ARTIFICIAL_RDS_PATH.')
saveRDS(customer_histories,args[1])
