args<-commandArgs(TRUE)
if(length(args)!=2L)stop('Use LOCAL_EXTRACT_DIRECTORY NEW_OUTPUT_DIRECTORY.')
library(longanon)
script<-sub('^--file=','',commandArgs(FALSE)[startsWith(commandArgs(FALSE),'--file=')][1])
source(file.path(dirname(normalizePath(script)),'definitions.R'))
if(file.exists(args[2]))stop('Output must be new.')
dir.create(args[2],recursive=TRUE)
d<-read.csv(file.path(args[1],'events.csv'),colClasses=c('character','numeric','character'))
s<-read.csv(file.path(args[1],'subjects.csv'),colClasses='character')
episodes<-data.frame(id=s$id,episode_id=s$id,start=0,end=300)
events<-data.frame(event_id=paste0('posting',seq_len(nrow(d))),episode_id=d$id,
 time=d$time,event=d$value,source_order=as.integer(ave(seq_len(nrow(d)),d$id,FUN=seq_along)))
native<-longitudinal_history(s,episodes,events=events,time_unit='recorded_calendar_days',
 protection_unit='case')
projection<-longitudinal_events(native,setNames(s$sensitive,s$id),time_width=1/1440,
 ties='source_order')
x<-projection$cohort
saveRDS(projection$audit,file.path(args[2],'PRIVATE-native-projection-audit.rds'))
x$time_unit<-'recorded_calendar_days';x$protection_unit<-'customer_account'
stopifnot(all(x$origin_times>=0),all(x$origin_times<300),
 all(tapply(x$origin_times,x$events$id,min)==0),nrow(x$events)==nrow(d))
queries<-customer_queries();truth<-customer_truth(x,queries)
saveRDS(x,file.path(args[2],'source.rds'));saveRDS(truth,file.path(args[2],'truth.rds'))
saveRDS(queries,file.path(args[2],'queries.rds'))
write.csv(customer_requirements(),file.path(args[2],'requirements.csv'),row.names=FALSE)
write.csv(data.frame(query=names(queries),original=truth$rates),file.path(args[2],'original-rates.csv'),row.names=FALSE)
saveRDS(list(subjects=x$subjects,events=data.frame(x$events[c('id','position','event')],
 time_lower=floor(x$origin_times),time_upper=floor(x$origin_times)+1),
 privacy=list(k=5L,L=2L,confidence=1)),file.path(args[2],'negative-grid.rds'))
cat('Prepared complete cohort:',nrow(s),'accounts,',nrow(d),'invoice events.\n')
