source('inst/core/workflows.R')
le_event_generate<-function(n,prefix) {
 group<-rep(0:1,length.out=n);sensitive<-sample(rep(c('s','t'),length.out=n))
 parts<-lapply(seq_len(n),function(i) {
  time<-0;state<-'L';times<-0;states<-'L'
  while(time<16&&length(times)<10) {
   rate<-switch(state,L=.25,M=.22,H=.18)*exp(log(1.5)*group[i]+if(state=='M') .4*(sensitive[i]=='s') else 0)
   time<-time+rexp(1,rate);if(time>=16) break
   state<-switch(state,L='M',M='H',H='L');times<-c(times,time);states<-c(states,state)
  }
  data.frame(id=sprintf('%s%03d',prefix,i),time=times,value=states,group=group[i])
 })
 list(events=do.call(rbind,parts),subjects=data.frame(id=sprintf('%s%03d',prefix,seq_len(n)),group=group,sensitive=sensitive))
}
le_event_configs<-function() data.frame(config=c('original','lda_k2','lda_k4','tlkc_relative_k2','tlkc_relative_k4','tlkc_sequence_k4','flex_linked','sdc_counts'),
 method=c('original','lda','lda','tlkc_relative','tlkc_relative','tlkc_sequence','flex','sdc_counts'),k=c(NA,2,4,2,4,4,NA,4),stringsAsFactors=FALSE)
le_event_release<-function(x,cfg) {
 parts<-lapply(0:1,function(g) {
  sub<-x$subjects[x$subjects$group==g,];e<-x$events[x$events$group==g,c('id','time','value')]
  if(cfg$method=='original') {z<-core_sequence(e,sub);z$exact_points<-e;return(list(objects=list(z)))}
  if(cfg$method=='sdc_counts') {
   count<-tabulate(match(e$id,sub$id),nbins=nrow(sub));fit<-sdcMicro::microaggregation(data.frame(count=count),aggr=cfg$k,method='mdav')
   return(list(counts=as.matrix(fit$mx)[,1]))
  }
  if(cfg$method=='flex') {
   core_register_flex_guard()
   child<-data.frame(id=e$id,visit=as.integer(ave(e$time,e$id,FUN=seq_along)),time=e$time,state=factor(e$value,levels=c('L','M','H')))
   parent<-data.frame(id=sub$id,sensitive=factor(sub$sensitive))
   fit<-flexsynth::synth_linked(list(patients=parent,events=child),structures=list(patients=~id,events=~id/visit),
    keys=list(patients='id',events=c('id','visit')),m=3,method='cart_singleton_guard',tuning=flexsynth::synth_control(proper=TRUE))
   syn<-lapply(fit$syn,function(tables) {
    point<-data.frame(id=tables$events$id,time=tables$events$time,value=as.character(tables$events$state))
    z<-core_sequence(point,data.frame(id=tables$patients$id));z$exact_points<-point;z
   })
   return(list(objects=syn))
  }
  z<-core_event_release(e,sub,cfg$method,cfg$k)
  list(objects=list(z),points=list(NULL))
 })
 if(cfg$method=='sdc_counts') return(list(counts=data.frame(group=rep(0:1,each=24),count=unlist(lapply(parts,`[[`,'counts')))))
 objects<-lapply(seq_along(parts[[1]]$objects),function(j) {
  aa<-lapply(0:1,function(g) {
   z<-parts[[g+1]]$objects[[j]];z$data$id<-paste0('g',g,'_',z$data$id);z$subjects$id<-paste0('g',g,'_',z$subjects$id)
   z$subjects$group<-g
   if(!is.null(z$exact_points)) {z$exact_points$id<-paste0('g',g,'_',z$exact_points$id);z$exact_points$group<-g}
   z
  });z<-aa[[1]];z$data<-rbind(aa[[1]]$data,aa[[2]]$data);z$subjects<-rbind(aa[[1]]$subjects,aa[[2]]$subjects)
  if(!is.null(aa[[1]]$exact_points)) z$exact_points<-rbind(aa[[1]]$exact_points,aa[[2]]$exact_points)
  z
 })
 list(objects=objects)
}
le_event_targets<-function(objects,raw=FALSE) {
 out<-list()
 for(draw in seq_along(objects)) {
  x<-objects[[draw]];hs<-x$hierarchies$state;ht<-x$hierarchies$year
  for(id in x$subjects$id) {
   p<-x$data[x$data$id==id,]
   rows<-if(!is.null(x$exact_points)) {
    point<-x$exact_points[x$exact_points$id==id,];point<-point[order(point$time),]
    lapply(seq_len(nrow(point)),function(i) list(state=point$value[i],lower=point$time[i],upper=point$time[i]))
   } else lapply(seq_len(nrow(p)),function(i) {
    years<-as.numeric(ht$descendants[[as.character(p$year[i])]])
    list(state=hs$descendants[[as.character(p$state[i])]],lower=min(years),upper=max(years)+1)
   })
   out[[paste(draw,id,sep='_')]]<-list(rows=rows,group=x$subjects$group[match(id,x$subjects$id)])
  }
 }
 out
}
le_event_distance<-function(q,target) {
 rows<-target$rows;nq<-nrow(q);nt<-length(rows);prev<-rep(0,nt+1)
 for(i in seq_len(nq)) {
  if(!nt) {prev<-i;next}
  cost<-vapply(rows,function(r) {
   state<-as.numeric(!q$value[i] %in% r$state)
   timing<-min(1,max(r$lower-q$time[i],q$time[i]-r$upper,0)/2)
   (state+timing)/2
  },numeric(1))
  prev<-c(i,cummin(pmin(i,prev[-1]+1,head(prev,-1)+cost)))
 }
 prev[nt+1]/nq
}
le_event_features<-function(x,targets,q=2,spread='prefix',quantum=0) {
 parts<-le_parts(x$events);nq<-length(parts);nr<-length(targets)
 queries<-lapply(parts,function(p) {
  n<-min(q,nrow(p));at<-if(spread=='prefix') seq_len(n) else unique(round(seq(1,nrow(p),length.out=n)))
  p<-p[at,];if(quantum>0) p$time<-round(p$time/quantum)*quantum;p
 })
 qn<-vapply(queries,nrow,integer(1));mt<-max(c(0,lengths(lapply(targets,`[[`,'rows'))))
 lo<-hi<-matrix(NA_real_,nr,mt);mask<-matrix(0L,nr,mt)
 bit<-function(v) sum(c(L=1L,M=2L,H=4L)[unique(v)])
 for(j in seq_along(targets)) for(k in seq_along(targets[[j]]$rows)) {
  z<-targets[[j]]$rows[[k]];lo[j,k]<-z$lower;hi[j,k]<-z$upper;mask[j,k]<-bit(z$state)
 }
 np<-nq*nr;prev<-matrix(0,np,mt+1L);pair_n<-rep(qn,each=nr)
 for(i in seq_len(max(qn))) {
  active<-rep(qn>=i,each=nr)
  value<-rep(vapply(queries,function(p) if(nrow(p)>=i) bit(p$value[i]) else 0L,integer(1)),each=nr)
  time<-rep(vapply(queries,function(p) if(nrow(p)>=i) p$time[i] else 0,numeric(1)),each=nr)
  current<-prev;current[active,1]<-i
  for(j in seq_len(mt)) {
   state<-as.numeric(bitwAnd(value,rep(mask[,j],nq))==0)
   timing<-pmin(pmax(rep(lo[,j],nq)-time,time-rep(hi[,j],nq),0)/2,1)
   cost<-(state+timing)/2;cost[!is.finite(cost)]<-Inf
   current[active,j+1L]<-pmin(current[active,j],prev[active,j+1L]+1,prev[active,j]+cost[active])
  }
  prev<-current
 }
 distance<-matrix(prev[,mt+1L]/pair_n,nrow=nq,byrow=TRUE)
 rg<-vapply(targets,`[[`,numeric(1),'group');qg<-vapply(parts,function(p) p$group[1],numeric(1))
 out<-matrix(NA_real_,nq,4,dimnames=list(names(parts),c('nearest','mean5','exact_fraction','mean_distance')))
 for(i in seq_len(nq)) {
  v<-sort(distance[i,rg==qg[i]])
  out[i,]<-c(min(v),mean(head(v,5)),mean(v==0),mean(v))
 }
 out
}

le_event_utility<-function(objects) {
 values<-lapply(objects,function(x) {
  p<-core_progression(x)
  r<-generalized_residence_bounds(x,'state','year','H',data.frame(code=as.character(0:15),lower=0:15,upper=1:16),16,'L')
  out<-c(p,residence_lower=mean(r$lower),residence_upper=mean(r$upper),residence_width=mean(r$width))
  if(!is.null(x$exact_points)) {
   ep<-x$exact_points
   residence<-vapply(x$subjects$id,function(id) {
    pp<-ep[ep$id==id,];pp<-pp[order(pp$time),]
    if(!nrow(pp)) return(0)
    sum((c(tail(pp$time,-1),16)-pp$time)*(pp$value=='H'))
   },numeric(1))
   out<-c(out,exact_residence=mean(residence),exact_progression=core_raw_progression(ep,x$subjects),
     exact_two_year_progression=core_raw_progression(ep,x$subjects,2))
  } else out<-c(out,exact_residence=NA,exact_progression=NA,exact_two_year_progression=NA)
  out
 });Reduce('+',values)/length(values)
}
le_event_analysis<-function(x) {
 counts<-data.frame(id=x$subjects$id,count=tabulate(match(x$data$id,x$subjects$id),nbins=nrow(x$subjects)),exposure=16,group=x$subjects$group)
 rate<-analyse_event_rates(counts)
 result<-c(count_log_rate=rate['estimate'],mean_count=mean(counts$count))
 if(!is.null(x$exact_points)) {
  p<-x$exact_points
  endpoint<-do.call(rbind,lapply(x$subjects$id,function(id) {
   tt<-p$time[p$id==id&p$value=='M']
   data.frame(id=id,duration=if(length(tt)) min(tt) else 16,event=length(tt)>0,group=x$subjects$group[match(id,x$subjects$id)])
  }))
  fit<-tryCatch(analyse_first_passage(endpoint),error=identity)
  if(inherits(fit,'error')) {
    result<-c(result,first_passage_estimate=NA,first_passage_se=NA,first_passage_lower=NA,first_passage_upper=NA,first_passage_p_value=NA)
    attr(result,'first_passage_error')<-conditionMessage(fit)
  } else result<-c(result,setNames(fit,paste0('first_passage_',names(fit))))
 } else {
  # Suppression can remove earlier target states: retained first M is not an
  # uncensored original event time. Do not fit a fake point Cox model.
  result<-c(result,first_passage_estimate=NA,first_passage_se=NA,first_passage_lower=NA,first_passage_upper=NA,first_passage_p_value=NA)
 }
 result
}
le_event_inference<-function(query,aux,objects) {
 targets<-le_event_targets(objects);auxobjects<-list(core_sequence(aux$events,aux$subjects));auxobjects[[1]]$subjects$group<-aux$subjects$group
 auxobjects[[1]]$exact_points<-aux$events
 baseline<-le_event_targets(auxobjects)
 rows<-lapply(le_parts(query$events),function(p) {
  if(nrow(p)<2) return(NULL)
  known<-head(p,2);truth<-as.numeric(any(p$value=='H'&p$time<=8))
  predict<-function(refs) {
   refs<-Filter(function(t) t$group==p$group[1],refs)
   distance<-vapply(refs,function(t) le_event_distance(known,t),numeric(1));at<-which.min(distance)
   r<-refs[[at]]$rows
   lower<-any(vapply(r,function(z) identical(z$state,'H')&&z$upper<=8,logical(1)))
   upper<-any(vapply(r,function(z) 'H' %in% z$state&&z$lower<=8,logical(1)))
   c(lower=as.numeric(lower),upper=as.numeric(upper))
  }
  a<-predict(baseline);b<-predict(c(baseline,targets))
  data.frame(truth=truth,baseline=(truth-a[1])^2,
    best=min((truth-b)^2),worst=max((truth-b)^2),width=b[2]-b[1])
 });z<-do.call(rbind,rows)
 if(is.null(z)) return(c(eligible=0,baseline_brier=NA,assisted_best_brier=NA,assisted_worst_brier=NA,prediction_width=NA))
 c(eligible=nrow(z),baseline_brier=mean(z$baseline),assisted_best_brier=mean(z$best),assisted_worst_brier=mean(z$worst),prediction_width=mean(z$width))
}
