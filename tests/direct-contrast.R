library(longanon)
ids<-letters[1:6];group<-c(rep('0',4),rep('1',2))
m<-data.frame(observation_id=paste0('o',1:12),episode_id=rep(ids,each=2),variable='v',
 time=rep(c(0,1),6),value=as.vector(rbind(rep(.2,6),ifelse(group=='1',.8,.4))),status='observed')
x<-longitudinal_history(data.frame(id=ids,group=group),data.frame(id=ids,episode_id=ids,start=0,end=2),m,
 dictionary=data.frame(variable='v',kind='numeric',unit='bounded'),time_unit='units')
t<-longitudinal_estimand('change',variable='v',baseline=c(0,.5),window=c(1,1.5),group='group',contrast=c('1','0'))
prepare<-getFromNamespace('la_prepare_direct_contrast','longanon')
p<-prepare(x,t,1,c('1'=2,'0'=4))
# Independent scalar calculation on two different group sizes/changes.
v<-c(rep(.2,4),rep(.6,2));expected<-mean(v[group=='1'])-mean(v[group=='0'])
stopifnot(abs(expected-.4)<1e-12,abs(p$scores[[1L]]$reference[[1L]]-expected)<1e-12,
 length(p$queries)==1L,p$queries[[1L]]$public_n==6L)
decoded<-p$queries[[1L]]$offset+p$queries[[1L]]$resolution*p$queries[[1L]]$sum/6
stopifnot(abs(decoded-expected)<=p$queries[[1L]]$quantization_bound)
# Lower/upper must swap in the negative group before taking the contrast.
e<-longitudinal_history(data.frame(id=letters[1:4],group=c('0','0','1','1')),
 data.frame(id=letters[1:4],episode_id=letters[1:4],start=0,end=c(2,.5,2,.5)),
 events=data.frame(event_id=c('e1','e2'),episode_id=c('a','d'),time=c(.7,.3),event='done'),time_unit='units')
s<-longitudinal_estimand('completion',event='done',deadline=1,ascertainment='complete_until_episode_end',group='group',contrast=c('1','0'))
q<-prepare(e,s,1,c('1'=2,'0'=2))
stopifnot(max(abs(q$scores[[1L]]$reference[[1L]]-c(-.5,0)))<1e-12)
