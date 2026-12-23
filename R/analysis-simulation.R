#' Simulate task-defined longitudinal histories from independent public laws
#'
#' Regular histories have bounded correlated measurements and a group-by-period
#' change. Irregular histories use an unequal public grid with known observation
#' probabilities depending on PREVIOUS observed responses; these probabilities
#' are recorded, not inferred from latent current outcomes. Event histories
#' retain recurrent context activities, a first target and possibly informative
#' right censoring. All units remain in the roster. These are artificial laws,
#' not fitted clinical, economic or engineering models.
#' @param type regular, irregular or events.
#' @param n Even number of original units, at least four.
#' @param seed Independent-law RNG seed; caller RNG restored.
#' @param points Public number of numeric grid nodes, even and >=8.
#' @param memory AR coefficient from 0 to .85; innovations preserve node variance.
#' @param effect Regular population difference of observed changes, from 0 to .4.
#' @param informative Nonnegative irregular history-dependence coefficient <=3.
#' @param probability_floor Public minimum observation probability from .1 to .8.
#' @param probability Population first-event probability by the deadline.
#' @param censor none, independent or informative; applies to 25 percent of units.
#' @param deadline Event analysis horizon in model days.
#' @param return_truth Include separate evaluator-only truth, default FALSE.
#' @param id_prefix Public namespace, not an independence claim.
#' @return List(data,estimand,public_n,metadata, optional truth). Methods receive
#'   observed data, the public estimand and count, never truth or seed metadata.
#' @export
simulate_analysis_history <- function(type=c('regular','irregular','events'),n=800L,seed=1L,
 points=32L,memory=.5,effect=.3,informative=3,probability_floor=.2,
 probability=.75,censor=c('none','independent','informative'),deadline=14,
 return_truth=FALSE,id_prefix='analysis_') {
 type<-match.arg(type);censor<-match.arg(censor)
 scalar(n,'n',4,TRUE,FALSE);scalar(points,'points',8,TRUE,FALSE)
 if(n%%2||points%%2||n*points>2e6) stop('Require even n/grid size within the simulation allocation budget.')
 scalar(memory,'memory',0,FALSE,FALSE);scalar(effect,'effect',0,FALSE,FALSE)
 scalar(informative,'informative',0,FALSE,FALSE);scalar(probability_floor,'probability_floor')
 scalar(probability,'probability');scalar(deadline,'deadline')
 if(memory>.85||effect>.4||informative>3||probability_floor<.1||probability_floor>.8||probability>=1) stop('Analysis law parameter outside its public bounded domain.')
 if(!is.logical(return_truth)||length(return_truth)!=1L||is.na(return_truth)||!is.character(id_prefix)||length(id_prefix)!=1L||is.na(id_prefix)||!nzchar(id_prefix)) stop('Invalid truth flag or namespace.')
 parameters<-list(type=type,n=n,seed=seed,points=points,memory=memory,effect=effect,
  informative=informative,probability_floor=probability_floor,probability=probability,censor=censor,deadline=deadline,id_prefix=id_prefix)
 la_rng_simulation(seed,function() {
  ids<-paste0(id_prefix,seq_len(n));group<-as.character(rep(0:1,length.out=n))
  subjects<-data.frame(id=ids,group=group,sensitive=paste0('s',stats::rbinom(n,1,.5)))
  if(type=='events') {
   rate<--log1p(-probability)/deadline;target<-stats::rexp(n,rate)
   end<-rep(deadline,n);at<-stats::runif(n)<.25
   if(censor=='independent') end[at]<-stats::runif(sum(at),0,deadline)
   if(censor=='informative') end[at]<-pmin(deadline,target[at]*stats::runif(sum(at),.2,.8))
   ev<-vector('list',n)
   for(i in seq_len(n)) {
    t<-c(0,end[i]*c(.15,.3,.5,.7,.85),if(target[i]<=end[i])target[i] else numeric(),end[i])
    label<-c('begin','review','check','review','check','review',if(target[i]<=end[i])'done' else character(),'close')
    ord<-order(t,seq_along(t));ev[[i]]<-data.frame(event_id=paste0(ids[i],'_e',seq_along(t)),episode_id=ids[i],time=t[ord],event=label[ord],source_order=seq_along(t))
   }
   x<-longitudinal_history(subjects,data.frame(id=ids,episode_id=ids,start=0,end=end),events=do.call(rbind,ev),time_unit='model_days')
   task<-longitudinal_estimand('completion','completion_by_deadline',event='done',deadline=deadline,ascertainment='complete_until_episode_end')
   truth<-list(population=probability,full_cohort=mean(target<=deadline),target_time=target)
   public_n<-as.integer(n)
  } else {
   time<-if(type=='regular') seq(0,1,length.out=points) else seq(0,1,length.out=points)^1.3
   z<-matrix(0,n,points);z[,1L]<-stats::runif(n,-.015,.015)
   for(j in 2:points) z[,j]<-memory*z[,j-1L]+sqrt(1-memory^2)*stats::runif(n,-.015,.015)
   intercept<-stats::runif(n,-.08,.08)
   y<-matrix(if(type=='regular') .5 else .35,n,points)+intercept+z+
    matrix(stats::runif(n*points,-.03,.03),n,points)+matrix(.05*sin(2*pi*time),n,points,byrow=TRUE)
   if(type=='regular') y<-y+outer(as.numeric(group),ifelse(time<.5,-effect/2,effect/2)) else y<-y+matrix(.2*time,n,points,byrow=TRUE)
   if(any(y<0|y>1)) stop('Bounded artificial law construction failed.')
   observed<-matrix(TRUE,n,points);p<-matrix(1,n,points)
   if(type=='irregular') {
    last<-rep(.45,n)
    for(j in seq_len(points)) {
     p[,j]<-pmax(probability_floor,pmin(.95,stats::plogis(stats::qlogis(.45)+informative*5*(last-.45)+.5*sin(2*pi*time[j]))))
     observed[,j]<-stats::runif(n)<p[,j];last[observed[,j]]<-y[observed[,j],j]
    }
   }
   index<-which(observed,arr.ind=TRUE);ord<-order(index[,1L],index[,2L]);index<-index[ord,,drop=FALSE]
   m<-data.frame(observation_id=paste0(id_prefix,'m',seq_len(nrow(index))),episode_id=ids[index[,1L]],
    variable='signal',time=time[index[,2L]],value=y[index],status='observed',observation_probability=p[index])
   x<-longitudinal_history(subjects,data.frame(id=ids,episode_id=ids,start=0,end=1),m,
    dictionary=data.frame(variable='signal',kind='numeric',unit='model_value'),time_unit='model_time')
   if(type=='regular') {
    task<-longitudinal_estimand('change','group_change',variable='signal',baseline=c(0,.5),window=c(.5,1.01),group='group',contrast=c('1','0'))
    v<-rowMeans(y[,time>=.5,drop=FALSE])-rowMeans(y[,time<.5,drop=FALSE])
    truth<-list(population=effect,full_cohort=mean(v[group=='1'])-mean(v[group=='0']))
    public_n<-c('1'=n/2,'0'=n/2)
   } else {
    dt<-diff(time);weights<-c(dt[1L]/2,(utils::head(dt,-1L)+utils::tail(dt,-1L))/2,utils::tail(dt,1L)/2)
    task<-longitudinal_estimand('design_mean','design_corrected_mean',variable='signal',window=c(0,1.01),grid=time,weights=weights,probability_floor=probability_floor)
    truth<-list(population=sum(weights*(.35+.2*time+.05*sin(2*pi*time))),full_cohort=mean(as.vector(y%*%weights)))
    public_n<-as.integer(n)
   }
  }
  result<-list(data=x,estimand=task,public_n=public_n,metadata=list(parameters=parameters,model_version='longanon-analysis-1.0',
   source='Own bounded laws; no real records, fitted summaries or copied observation plans',licence='GPL-3',
   observation_model=if(type=='irregular') 'Known predictable sequential sampling probabilities on a finite public unequal grid; no dropout' else 'Declared independent-unit bounded analysis law'))
  if(return_truth) result$truth<-truth
  result
 })
}
