#' Specify independent longitudinal simulation mechanisms
#'
#' A fully specified artificial law, with no fitted patient data or resampled
#' schedules. Mechanisms are separate axes, not an ordered complexity score.
#' Numeric latent paths are linear interpolants of stationary Gaussian Markov
#' nodes with exact OU node transitions; they are NOT exact continuous OU paths.
#' Irregular clocks have piecewise-constant Cox intensities on those nodes.
#' State changes have gamma dwell times; event waits are Weibull. None is a
#' validated clinical model or a confidential-data synthesis guarantee.
#' @param type Regular multichannel measurements, irregular measurements, or events.
#' @param horizon Positive length of each episode in arbitrary time units.
#' @param episodes Positive integer number of episodes per unit.
#' @param points At least eight common regular observations per episode.
#' @param nodes At least sixteen latent nodes per episode for irregular data.
#' @param memory Positive numeric-process OU correlation time; changing the observation grid
#'   preserves the declared node-transition time scale and stationary variance.
#' @param coupling Numeric shared-factor variance fraction between zero and one.
#' @param regime_strength Nonnegative alternating semi-Markov state displacement.
#' @param rare_motif Probability of a rare shared signed pulse pattern per episode.
#' @param visit_rate Positive baseline observations per unit time and channel.
#' @param informative_visits Nonnegative within-episode clock dependence on the
#'   latent common factor. Intensities are normalised to keep each channel's
#'   conditional expected count equal to visit_rate times observed duration.
#' @param dropout Nonnegative constant dropout hazard for irregular/event data;
#'   independent of latent state. Regular data use a fixed common episode window.
#' @param missing,replicates,batch,rare_order,empty_units Probabilities: explicit
#'   missing status, repeated measurements, shared channel clocks/event ties,
#'   reversed target/activity order, completely unobserved units.
#' @param noise Nonnegative independent measurement-noise standard deviation.
#' @param trend_effect Group difference in latent signal1 time slope. This is not
#'   generally the observed-slope estimand under censoring/informative observation.
#' @return A public la_longitudinal_design with model version and parameters.
#' @export
longitudinal_design <- function(type=c('regular','irregular','events'),horizon=1,
 episodes=1L,points=48L,nodes=128L,memory=.25,coupling=.5,regime_strength=.4,
 rare_motif=.05,visit_rate=18,informative_visits=0,dropout=.15,missing=.05,
 replicates=.08,batch=.2,rare_order=.03,empty_units=.03,noise=.15,trend_effect=.3) {
 type<-match.arg(type)
 for(name in c('horizon','memory','visit_rate')) scalar(get(name),name)
 for(name in c('episodes','points','nodes')) scalar(get(name),name,if(name=='episodes')1 else if(name=='points')8 else 16,TRUE,FALSE)
 for(name in c('coupling','rare_motif','missing','replicates','batch','rare_order','empty_units')) {
  scalar(get(name),name,0,FALSE,FALSE);if(get(name)>1) stop(paste(name,'must be <= 1.'))
 }
 for(name in c('regime_strength','informative_visits','dropout','noise')) scalar(get(name),name,0,FALSE,FALSE)
 scalar(trend_effect,'trend_effect',-Inf)
 if(informative_visits>8||episodes>20||points>10000||nodes>10000||visit_rate*horizon>10000) stop('Simulation design exceeds finite resource bounds.')
 params<-mget(names(formals(longitudinal_design)),envir=environment())
 structure(c(params,list(model_version='longanon-independent-1.0',
  active_parameters=switch(type,regular=c('memory','coupling','regime_strength','rare_motif','noise','trend_effect','points','empty_units'),
   irregular=c('memory','coupling','regime_strength','rare_motif','noise','trend_effect','nodes','visit_rate','informative_visits','dropout','missing','replicates','batch','empty_units'),
   events=c('episodes','horizon','rare_order','batch','dropout','empty_units')),
  source='Own specified laws; no real observations, fitted summaries or reused schedules',
  time_unit='model_time')),class='la_longitudinal_design')
}

la_sim_nodes <- function(grid,memory) {
 z<-numeric(length(grid));z[1L]<-stats::rnorm(1)
 for(j in 2:length(grid)) {phi<-exp(-(grid[j]-grid[j-1L])/memory);z[j]<-phi*z[j-1L]+sqrt(-expm1(-2*(grid[j]-grid[j-1L])/memory))*stats::rnorm(1)}
 z
}
la_sim_regime <- function(t,horizon) {
 state<-stats::rbinom(1,1,.5);change<-0;times<-0;states<-state
 repeat {change<-change+stats::rgamma(1,shape=2,scale=horizon/8);if(change>=horizon) break
  state<-1L-state;times<-c(times,change);states<-c(states,state)}
 states[findInterval(t,times)]
}

#' Generate independent native longitudinal histories
#'
#' All clocks, values, statuses, episode windows and identifiers are generated
#' from the declared law. No real person's trajectory or schedule is used.
#' Provenance metadata describe the generator's operations, not independent
#' certification of where a caller obtained numerical parameter values.
#' Numeric channels share factors and subject effects; latent and observation
#' processes remain distinct. Event paths repeat activities, may reverse a rare
#' order, and can be censored before the target. Repeated episodes share a unit
#' effect. Empty units retain their roster and episode rows.
#' @param design A longitudinal_design.
#' @param n Number of conditionally independent protection units, at least four.
#' @param seed Nonnegative integer seed. Caller RNG kind and state are restored.
#' @param return_truth Include separately stored evaluator-only latent truth.
#' @param id_prefix Unique namespace; default includes type and seed. Different
#'   namespace does not itself make reused seeds independent.
#' @return List(data,metadata,truth if requested). data is a private native
#'   longitudinal_history. Truth must not be passed to protection or attackers.
#' @export
simulate_longitudinal <- function(design=longitudinal_design(),n=48L,seed=1L,
 return_truth=FALSE,id_prefix=paste0(design$type,'_',seed,'_')) {
 if(!inherits(design,'la_longitudinal_design')) stop('Require longitudinal_design.')
 if(!identical(design$model_version,'longanon-independent-1.0')) stop('Unsupported simulation-law version; use its archived implementation.')
 design<-do.call(longitudinal_design,design[intersect(names(formals(longitudinal_design)),names(design))])
 scalar(n,'n',4,TRUE,FALSE)
 if(n*design$episodes*max(design$points,design$nodes,design$visit_rate*design$horizon)>5e6) stop('Simulation allocation budget exceeded.')
 if(!is.logical(return_truth)||length(return_truth)!=1L||is.na(return_truth)) stop('return_truth must be logical.')
 if(!is.character(id_prefix)||length(id_prefix)!=1L||is.na(id_prefix)||!nzchar(id_prefix)) stop('Require a nonempty id namespace.')
 la_rng_simulation(seed,function() {
  d<-design;ids<-paste0(id_prefix,seq_len(n));group<-rep(0:1,length.out=n)
  sensitive<-stats::rbinom(n,1,.5);frailty<-stats::rnorm(n);empty<-stats::runif(n)<d$empty_units
  subjects<-data.frame(id=ids,group=group,sensitive=paste0('s',sensitive))
  ep<-ms<-ev<-truth<-list();nm<-ne<-0L
  for(i in seq_len(n)) for(j in seq_len(d$episodes)) {
   episode<-paste0(ids[i],'_e',j);offset<-(j-1L)*1.25*d$horizon
   end<-if(d$type=='regular') d$horizon else min(d$horizon,if(d$dropout>0) stats::rexp(1,d$dropout) else Inf)
   ep[[length(ep)+1L]]<-data.frame(id=ids[i],episode_id=episode,start=offset,end=offset+end,
    end_status=if(end<d$horizon) 'simulated_dropout' else 'administrative_end')
   if(d$type=='events') {
    labels<-c('begin','activity_A','activity_B');reverse<-FALSE
    if(stats::runif(1)<.85) labels<-c(labels,'target')
    if(stats::runif(1)<.55) labels<-append(labels,rep('activity_B',stats::rpois(1,2)+1L),after=2L)
    if('target'%in%labels&&stats::runif(1)<d$rare_order) {
     a<-match('activity_A',labels);b<-match('target',labels);labels[c(a,b)]<-labels[c(b,a)];reverse<-TRUE
    }
    speed<-exp(.15*frailty[i]+.1*sensitive[i]-.1*group[i])
    waits<-stats::rweibull(length(labels)-1L,shape=1.7,scale=d$horizon/(5*speed))
    times<-c(0,cumsum(waits));batching<-if(length(times)>2L) stats::runif(length(times)-2L)<d$batch else logical()
    if(length(batching)) for(a in which(batching)+2L) if(labels[a]=='activity_B') times[a]<-times[a-1L]
    # Monotonicity can only improve by reducing a wait; never reorder source rows.
    times<-cummax(times);observed<-times<end
    full<-data.frame(time=offset+times,event=labels)
    if(!empty[i]) {
     labels<-c(labels[observed],'close');times<-c(times[observed],end)
     ne<-ne+length(labels);ev[[length(ev)+1L]]<-data.frame(event_id=paste0(episode,'_v',seq_along(labels)),
      episode_id=episode,time=offset+times,event=labels,source_order=seq_along(labels))
    }
    if(return_truth) truth[[episode]]<-list(unit=ids[i],frailty=frailty[i],uncensored_path=full,
     rare_reversal=reverse,observed_end=offset+end,unobserved=empty[i])
    next
   }
   grid<-seq(0,d$horizon,length.out=if(d$type=='regular') d$points else d$nodes)
   common<-la_sim_nodes(grid,d$memory);slow<-la_sim_nodes(grid,4*d$memory)
   a<-la_sim_nodes(grid,d$memory);b<-la_sim_nodes(grid,d$memory/3)
   regime<-la_sim_regime(grid,d$horizon);rare<-stats::runif(1)<d$rare_motif
   pulse<-if(rare) vapply(grid,function(t) sum(exp(-.5*((t/d$horizon-c(.2,.55,.8))/.025)^2)),numeric(1)) else rep(0,length(grid))
   latent<-cbind(.4*frailty[i]+.3*(sensitive[i]-.5)+sqrt(d$coupling)*common+sqrt(1-d$coupling)*a+
     .2*slow+d$regime_strength*(regime-.5)+1.5*pulse+(.1+d$trend_effect*group[i])*grid,
    -.2*frailty[i]+sqrt(d$coupling)*common+sqrt(1-d$coupling)*b+.2*slow-
     .5*d$regime_strength*(regime-.5)-pulse-.1*grid)
   clocks<-vector('list',2L)
   if(d$type=='regular') clocks<-list(grid,grid) else {
    left<-grid[-length(grid)];right<-pmin(grid[-1L],end);dt<-pmax(0,right-left)
    logw<-d$informative_visits*common[-length(common)];w<-exp(logw-max(logw))
    norm<-sum(w*dt)
    intensity<-if(norm>0) d$visit_rate*end*w/norm else rep(0,length(w))
    for(v in 1:2) {
     counts<-stats::rpois(length(dt),(1-d$batch)*intensity*dt)
     clocks[[v]]<-as.numeric(unlist(lapply(which(counts>0),function(k) stats::runif(counts[k],left[k],right[k])),use.names=FALSE))
    }
    counts<-stats::rpois(length(dt),d$batch*intensity*dt)
    shared<-unlist(lapply(which(counts>0),function(k) stats::runif(counts[k],left[k],right[k])),use.names=FALSE)
    for(v in 1:2) clocks[[v]]<-c(clocks[[v]],shared)
    clocks<-lapply(clocks,function(t) sort(t))
   }
   if(!empty[i]) for(v in 1:2) {
    t<-clocks[[v]]
    if(d$type=='irregular'&&length(t)) t<-sort(c(t,t[stats::runif(length(t))<d$replicates]))
    signal<-if(length(t)) stats::approx(grid,latent[,v],xout=t,rule=2)$y else numeric()
    status<-if(d$type=='regular') rep('observed',length(t)) else ifelse(stats::runif(length(t))<d$missing,'missing','observed')
    value<-signal+stats::rnorm(length(t),sd=d$noise);value[status!='observed']<-NA_real_
    obs<-paste0(episode,'_m',v,'_',seq_along(t));nm<-nm+length(t)
    if(length(t)) ms[[length(ms)+1L]]<-data.frame(observation_id=obs,episode_id=episode,variable=paste0('signal',v),
      time=offset+t,value=value,status=status)
   }
   if(return_truth) truth[[episode]]<-list(unit=ids[i],frailty=frailty[i],grid=offset+grid,
    latent=latent,common=common,regime=regime,rare_motif=rare,observed_end=offset+end,unobserved=empty[i])
  }
  dict<-if(d$type=='events') NULL else data.frame(variable=c('signal1','signal2'),kind='numeric',unit='model_value')
  x<-longitudinal_history(subjects,do.call(rbind,ep),if(length(ms)) do.call(rbind,ms) else NULL,
   if(length(ev)) do.call(rbind,ev) else NULL,dict,time_unit='model_time',time_reference='person')
  out<-list(data=x,metadata=list(design=d,seed=seed,n=n,id_prefix=id_prefix,
   law='Own specified independent law; linear-interpolated OU nodes, gamma dwell regimes, Weibull event waits',
   source='No real data or empirical schedule templates',licence='GPL-3',
   truth_scope='Latent trend coefficient is not the observed conditional-statistic estimand'))
  if(return_truth) out$truth<-list(episodes=truth,latent_group_slope=d$trend_effect,
   scope='Evaluator-only; never give latent truth to methods or attackers')
  out
 })
}

#' Diagnose native simulated structure without inventing an irregular lag ACF
#' @param x Native longitudinal history, or simulate_longitudinal result.
#' @return Private roster, clock, repeat, status and common-grid dependence
#'   diagnostics. Latent sampling enrichment is computed only when truth exists.
#' @export
diagnose_longitudinal <- function(x) {
 truth<-if(is.list(x)&&!is.null(x$data)&&inherits(x$data,'la_clinical_history')) x$truth else NULL
 if(!is.null(x$data)&&inherits(x$data,'la_clinical_history')) x<-x$data
 x<-la_assert_clinical(x);m<-x$measurements;e<-x$events;observed<-m[m$status=='observed',,drop=FALSE]
 lag<-cross<-enrichment<-numeric();pairs<-list()
 for(ep in x$episodes$episode_id) {
  d<-observed[observed$episode_id==ep,,drop=FALSE]
  for(v in unique(d$variable)) {
   z<-d[d$variable==v,,drop=FALSE];z<-z[order(z$time),,drop=FALSE];dt<-diff(z$time)
   if(nrow(z)>3L&&all(dt>0)&&max(abs(dt-mean(dt)))<1e-8&&stats::sd(z$value)>0)
    lag<-c(lag,stats::cor(utils::head(z$value,-1L),utils::tail(z$value,-1L)))
  }
  vars<-unique(d$variable)
  if(length(vars)>=2L) {
   a<-d[d$variable==vars[1],c('time','value')];b<-d[d$variable==vars[2],c('time','value')]
   same<-length(unique(a$time))==nrow(a)&&length(unique(b$time))==nrow(b)&&identical(a$time,b$time)
   if(same&&nrow(a)>3&&stats::sd(a$value)>0&&stats::sd(b$value)>0) cross<-c(cross,stats::cor(a$value,b$value))
  }
  if(!is.null(truth$episodes[[ep]])&&length(truth$episodes[[ep]]$common)&&nrow(d)) {
   z<-truth$episodes[[ep]];at<-d$time[d$variable=='signal1'];end<-z$observed_end
   cells<-utils::head(z$grid,-1L);dt<-pmax(0,pmin(utils::tail(z$grid,-1L),end)-cells)
   if(length(at)&&sum(dt)>0) enrichment<-c(enrichment,mean(z$common[pmin(length(z$common)-1L,findInterval(at,z$grid))])-sum(utils::head(z$common,-1L)*dt)/sum(dt))
  }
 }
 counts<-clinical_profile(x)$summary
 list(summary=c(counts,missing_rows=sum(m$status!='observed'),measurement_replicates=sum(duplicated(m[c('episode_id','variable','time')])),
  common_grid_lag1=if(length(lag)) mean(lag) else NA_real_,common_grid_cross_correlation=if(length(cross)) mean(cross) else NA_real_,
  latent_sampling_enrichment=if(length(enrichment)) mean(enrichment) else NA_real_),
  scope='Descriptive structure checks; irregular gaps are not relabelled as a regular lag; latent enrichment is evaluator-only')
}
