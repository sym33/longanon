# A complete own-data workflow: mixed measurements, repeated episodes, events,
# event attributes, static metadata and a person with no recorded observations.
# Everything here is artificial. The private input/bundle stay with the producer.
library(longanon)
people <- data.frame(person=paste0('p',1:12),age=30:41,
                     category=rep(c('A','B'),6),region=rep(c('east','west'),6))
episodes <- data.frame(person=rep(people$person,each=2),stay=paste0('e',1:24),
                      from=rep(c(0,10),12),to=rep(c(9,19),12),end_status='complete')
measurements <- do.call(rbind,lapply(1:11,function(i)data.frame(
 stay=episodes$stay[(i-1)*2+c(1,1,1,2)],channel=c('score','score','state','state'),
 hour=c(1,1,4,11),reading=c(i,i+2,NA_real_,NA_real_),recording_status='observed',
 category=c(NA,NA,if(i%%2)'stable'else 'active','stable'))))
events <- data.frame(record=paste0('event',1:22),
 stay=rep(episodes$stay[seq(1,21,2)],each=2),hour=2,
 activity=rep(c('arrival','test'),11),position=rep(1:2,11))
attributes <- data.frame(record=events$record,field='site',storage='character',text='room1')
dictionary <- data.frame(variable=c('score','state'),kind=c('numeric','categorical'),unit=c('points',''))

private <- prepare_longitudinal(measurements,'irregular',
 columns=c(episode_id='stay',variable='channel',time='hour',value='reading',status='recording_status',label='category'),
 subjects=people,subject_columns=c(id='person',sensitive='category'),
 episodes=episodes,episode_columns=c(id='person',episode_id='stay',start='from',end='to'),
 dictionary=dictionary,time_unit='hours',protection_unit='person',time_reference='person',
 events=events,event_columns=c(event_id='record',episode_id='stay',time='hour',event='activity',source_order='position'),
 event_attributes=attributes,attribute_columns=c(event_id='record',attribute='field',type='storage',value='text'))

questions <- list(
 longitudinal_task('mean','mean_score',variable='score'),
 longitudinal_task('category_fraction','stable_fraction',variable='state',options=list(level='stable')),
 longitudinal_task('record_count','event_records',options=list(table='events')))
bundle <- anonymize(private,k=3,confidence=.75,tasks=questions,return_audit=TRUE)
public <- bundle$release
stopifnot(audit_anonymized(public)$passed)
print(analyse_anon(public))
# Recipient use needs only public, never private or bundle$audit.
# saveRDS(public,'public.rds'); analyse_anon(readRDS('public.rds'))
