#' Calibrate an empirical clinical observation design for controlled simulation
#'
#' Retains whole-unit observation schedules, native co-measurement panels,
#' replicates, missing statuses and episode windows. Values are summarized on a
#' declared empirical link scale; source values and identifiers are not templates
#' for generated marks. This object remains PRIVATE: exact schedules and fitted
#' summaries from confidential input are not anonymised. Use an explicitly
#' identified public reference for the public-reference workflow.
#' @param x Private numeric clinical_history used as the reference design.
#' @param variables At least two numeric/binary/ordinal variables to model.
#' @return A private empirical design with whole-unit templates and marginal
#'   reference parameters. This is not a validated causal health model.
#' @export
calibrate_clinical_design <- function(x,variables) {
 x<-la_assert_clinical(x)
 if(!is.character(variables)||length(variables)<2||anyNA(variables)||anyDuplicated(variables)||any(!variables%in%x$dictionary$variable)) stop('Choose at least two distinct declared variables.')
 dictionary<-x$dictionary[match(variables,x$dictionary$variable),,drop=FALSE]
 if(any(dictionary$kind=='categorical')) stop('Categorical simulation requires a separately specified model.')
 m<-x$measurements[x$measurements$variable%in%variables,,drop=FALSE]
 summaries<-lapply(variables,function(v) {
  d<-m$value[m$variable==v&m$status=='observed']
  if(length(d)<2) stop('Every selected variable requires at least two observed reference values.')
  kind<-dictionary$kind[dictionary$variable==v]
  link<-if(kind=='binary') 'logit' else if(all(d>=0)) 'log1p' else 'identity'
  z<-if(link=='log1p') log1p(d) else d
  center<-if(link=='logit') stats::qlogis(max(.01,min(.99,mean(d)))) else stats::median(z)
  scale<-if(link=='logit') 1 else stats::mad(z)
  if(!is.finite(scale)||scale<1e-8) scale<-stats::sd(z)
  if(!is.finite(scale)||scale<1e-8) scale<-.1
  data.frame(variable=v,kind=kind,link=link,center=center,scale=scale,lower=min(d),upper=max(d))
 })
 schedules<-split(m[c('episode_id','variable','time','status')],m$episode_id)
 templates<-lapply(x$subjects$id,function(id) {
  ep<-x$episodes[x$episodes$id==id,c('episode_id','start','end'),drop=FALSE]
  pieces<-lapply(seq_len(nrow(ep)),function(j) {
   d<-schedules[[ep$episode_id[j]]]
   if(is.null(d)) d<-data.frame(episode_id=character(),variable=character(),time=numeric(),status=character())
   data.frame(episode_index=rep(j,nrow(d)),variable=d$variable,time=d$time,status=d$status)
  })
  list(episodes=ep[c('start','end')],schedule=if(length(pieces)) do.call(rbind,pieces) else data.frame(episode_index=integer(),variable=character(),time=numeric(),status=character()))
 })
 density<-vapply(templates,function(a) sum(a$schedule$status=='observed'),integer(1))
 templates<-templates[order(density,seq_along(density))]
 structure(list(dictionary=dictionary,parameters=do.call(rbind,summaries),templates=templates,
  time_unit=x$time_unit,time_reference=x$time_reference,reference_units=nrow(x$subjects),
  reference_protection_unit=x$protection_unit,
  scope='PRIVATE empirical observation-design calibration; no privacy protection or validated clinical/causal model'),class='la_clinical_design')
}

#' Simulate asynchronous clinical measurements and a controlled treatment process
#'
#' Draws whole public-reference observation templates and new marks under a
#' specified continuous-time factor/OU model. Gaussian-copula template selection
#' couples health frailty to schedule density while preserving the marginal
#' uniform template law. Treatment is reconsidered on a prespecified policy grid;
#' OU transitions between decision/observation times are exact conditional on the
#' piecewise-constant treatment. This is a declared experimental law, not an
#' estimated clinical treatment effect, disease model or confidential synthesiser.
#' Empirical support clipping is not a clinical plausibility certificate.
#' @param design Object returned by calibrate_clinical_design.
#' @param n Number of newly simulated independent units.
#' @param seed Nonnegative integer simulation seed.
#' @param observation_coupling Copula correlation between health frailty and
#'   observation-template density, strictly between minus one and one.
#' @param memory Positive OU memory scale in the design time unit.
#' @param policy_step Positive interval between treatment decisions.
#' @param treatment_effect Nonnegative structural treatment force on severity.
#' @param id_prefix Nonempty synthetic identifier namespace. Its default uses
#'   the simulation seed so independent draws can be evaluated without rekeying.
#' @param return_truth Include private latent link-scale values and simulation
#'   parameters separately from observed data. No truth is passed to methods.
#' @return A list with data (private clinical_history), metadata and optional
#'   evaluator-only truth. Generated ids do not carry reference source ids.
#' @export
simulate_clinical_histories <- function(design,n=64L,seed=1L,observation_coupling=.5,
                                       memory=6,policy_step=1,treatment_effect=.15,return_truth=FALSE,id_prefix=paste0('sim',seed,'_')) {
 if(!inherits(design,'la_clinical_design')||!length(design$templates)||!is.data.frame(design$parameters)) stop('Require a calibrated clinical design.')
 scalar(n,'n',1,TRUE,FALSE);scalar(seed,'seed',0,TRUE,FALSE);scalar(memory,'memory');scalar(policy_step,'policy_step')
 scalar(treatment_effect,'treatment_effect',0,FALSE,FALSE)
 if(!is.numeric(observation_coupling)||length(observation_coupling)!=1||!is.finite(observation_coupling)||abs(observation_coupling)>=1) stop('Require a copula correlation strictly between -1 and 1.')
 if(!is.logical(return_truth)||length(return_truth)!=1||is.na(return_truth)) stop('return_truth must be TRUE or FALSE.')
 if(!is.character(id_prefix)||length(id_prefix)!=1||is.na(id_prefix)||!nzchar(id_prefix)) stop('Declare a nonempty simulation id prefix.')
 withr::local_preserve_seed()
 set.seed(seed)
 pars<-design$parameters;p<-nrow(pars);ids<-paste0(id_prefix,seq_len(n));group<-stats::rbinom(n,1,.5)
 subjects<-data.frame(id=ids,group=group);episodes<-measurements<-events<-truth<-list();mc<-ec<-0L
 frailty<-stats::rnorm(n);u<-stats::pnorm(observation_coupling*frailty+sqrt(1-observation_coupling^2)*stats::rnorm(n))
 template_index<-pmin(length(design$templates),1L+floor(u*length(design$templates)))
 inverse<-function(mu,j) {
  z<-if(pars$link[j]=='log1p') expm1(pmin(mu,700)) else mu
  z<-pmax(pars$lower[j],pmin(pars$upper[j],z))
  if(pars$kind[j]%in%c('integer','ordinal')) z<-round(z)
  z
 }
 for(i in seq_len(n)) {
  template<-design$templates[[template_index[i]]]
  for(j in seq_len(nrow(template$episodes))) {
   bounds<-template$episodes[j,];ep<-paste0(ids[i],'_episode',j)
   episodes[[length(episodes)+1L]]<-data.frame(id=ids[i],episode_id=ep,start=bounds$start,end=bounds$end,end_status='simulated_observation_window')
   d<-template$schedule[template$schedule$episode_index==j,,drop=FALSE]
   grid<-seq(bounds$start,bounds$end,by=policy_step)
   if(length(grid)+nrow(d)>100000L) stop('Clinical simulation time budget exceeded; no truncation returned.')
   times<-sort(unique(c(bounds$start,bounds$end,grid,d$time)))
   state<-matrix(0,length(times),p+1L);state[1,]<-stats::rnorm(p+1L);action<-integer(length(times));prior<-0L
   rates<-c(1/memory,seq(.5,2,length.out=p)/memory)
   for(k in seq_along(times)) {
    if(k>1) {
     dt<-times[k]-times[k-1];phi<-exp(-rates*dt)
     force<-c(-treatment_effect*prior,rep(0,p))
     state[k,]<-phi*state[k-1,]+force*(-expm1(-rates*dt))/rates+sqrt(-expm1(-2*rates*dt))*stats::rnorm(p+1L)
    }
    if(times[k]%in%grid) {
     next_action<-stats::rbinom(1,1,stats::plogis(-1+state[k,1]+.5*frailty[i]))
     if(next_action!=prior) {
      ec<-ec+1L;events[[length(events)+1L]]<-data.frame(event_id=paste0(id_prefix,'event_',ec),episode_id=ep,time=times[k],
       event=if(next_action) 'simulated_treatment_start' else 'simulated_treatment_stop',source_order=ec)
     }
     prior<-next_action
    }
    action[k]<-prior
   }
   index<-match(d$time,times);v<-match(d$variable,pars$variable)
   mu<-if(nrow(d)) pars$center[v]+pars$scale[v]*(.5*frailty[i]+.7*state[index,1]+.35*state[cbind(index,v+1L)]+.35*group[i]*(d$time-bounds$start)/max(1,bounds$end-bounds$start)) else numeric()
   value<-signal<-rep(NA_real_,nrow(d));observed<-d$status=='observed'
   for(a in which(observed)) {
    z<-v[a]
    if(pars$kind[z]=='binary') {signal[a]<-stats::plogis(mu[a]);value[a]<-stats::rbinom(1,1,signal[a])} else {
     signal[a]<-inverse(mu[a],z);value[a]<-inverse(mu[a]+.15*pars$scale[z]*stats::rnorm(1),z)
    }
   }
   obs<-if(nrow(d)) paste0(id_prefix,'observation_',mc+seq_len(nrow(d))) else character();mc<-mc+nrow(d)
   measurements[[length(measurements)+1L]]<-data.frame(observation_id=obs,episode_id=rep(ep,nrow(d)),variable=d$variable,time=d$time,value=value,status=d$status)
   if(return_truth) truth[[ep]]<-list(observation_id=obs,latent_link=mu,latent_signal=signal,time=times,state=state,treatment=action,frailty=frailty[i])
  }
 }
 eps<-if(length(episodes)) do.call(rbind,episodes) else data.frame(id=character(),episode_id=character(),start=numeric(),end=numeric())
 m<-if(length(measurements)) do.call(rbind,measurements) else la_clinical_empty('measurements')
 e<-if(length(events)) do.call(rbind,events) else la_clinical_empty('events')
 x<-clinical_history(subjects,eps,m,e,design$dictionary,time_unit=design$time_unit,time_reference=design$time_reference)
 ans<-list(data=x,metadata=list(seed=seed,n=n,id_prefix=id_prefix,observation_coupling=observation_coupling,memory=memory,policy_step=policy_step,
  treatment_effect=treatment_effect,reference_units=design$reference_units,
  scope='Public-reference schedule design plus specified factor/OU/treatment law; not clinical or causal validation; not an anonymised release'))
 if(return_truth) ans$truth<-list(episodes=truth,template_index=template_index,group_link_trend=.35,parameters=pars,
  scope='PRIVATE evaluator-only truth; link-scale structural coefficients are not marginal observed clinical effects')
 ans
}
