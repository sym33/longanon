#' Simulate controlled longitudinal structure challenges
#'
#' Generates artificial cohorts from specified laws, not a model fitted to
#' confidential input. Three domains have six cumulative challenge settings.
#' Regular data use coupled nonlinear vector states, multiple scales, monotone
#' time warps, duration-dependent regimes and rare motifs. Irregular data jointly
#' generate two biomarkers, informative visits and dropout. Events use an exact
#' exponential Hawkes clock with history-dependent categorical marks.
#'
#' Cumulative settings are stress tests, not a universal complexity index.
#' Numeric records contain two variables; explicitly select one marker before
#' constructing la_data for a univariate protection API. The irregular latent
#' path uses a split-step approximation and left-constant hazards; event times
#' are exact conditional on that approximation. No clinical realism or privacy
#' is inferred from these artificial records. Research grid checks are local
#' numerical diagnostics, not a proof of convergence for all parameter values.
#' @param type Regular, irregular or events.
#' @param n Even number of independent people, at least four.
#' @param level Integer challenge setting from zero to five.
#' @param seed Nonnegative integer random seed.
#' @param time_points Number of regular observations, at least 16.
#' @param steps Auxiliary grid size for irregular latent paths, at least 32.
#' @param return_truth Include latent evaluation truth; never feed it to protection
#'   or adversary fitting when benchmarking.
#' @return List with data, full subjects roster, metadata and optional truth.
#' @export
#' @examples
#' z <- simulate_longitudinal_challenge("regular",n=8,level=3,seed=10)
#' x <- la_data(subset(z$data,variable=="y1"),"regular")
#' e <- simulate_longitudinal_challenge("events",n=8,level=4,seed=10)
simulate_longitudinal_challenge <- function(type=c('regular','irregular','events'),
 n=64L,level=3L,seed=1L,time_points=128L,steps=2048L,return_truth=FALSE) {
 type<-match.arg(type);scalar(n,'n',4,TRUE,FALSE);scalar(level,'level',0,TRUE,FALSE)
 scalar(seed,'seed',0,TRUE,FALSE);scalar(time_points,'time_points',16,TRUE,FALSE);scalar(steps,'steps',32,TRUE,FALSE)
 if(n%%2||level>5) stop('n must be even and level must be between zero and five.')
 if(!is.logical(return_truth)||length(return_truth)!=1||is.na(return_truth)) stop('return_truth must be TRUE or FALSE.')
 z<-switch(type,regular=la_simulation_regular(n,time_points,level,seed),
  irregular=la_simulation_irregular(n,steps,level,seed=seed),events=la_simulation_events(n,level,seed=seed))
 z$metadata<-list(type=type,level=level,seed=seed,scope='Specified artificial-data law, not learned confidential-data synthesis or a privacy guarantee')
 if(!return_truth) z$truth<-NULL
 z
}

# Rich challenge generators, distinct from the marginally matched controls.
# These are our specified DGPs, inspired by literature, not reproductions.
# Simulator truth is private to evaluation. No package APIs are changed.

la_simulation_regular <- function(n=64L,T=128L,level=3L,seed=1L) {
 stopifnot(n>=4,n%%2==0,T>=16,level%in%0:5)
 withr::local_preserve_seed()
 set.seed(seed)
 time<-seq(0,1,length.out=T);group<-rep(0:1,length.out=n)
 pieces<-vector('list',n);truth<-vector('list',n)
 A<-list(matrix(c(.92,-.10,.10,.86),2),matrix(c(.55,.28,-.28,.65),2))
 noise<-chol(matrix(c(1,.45,.45,1),2))
 for(i in seq_len(n)) {
  state<-integer(T);state[1]<-1;remaining<-T+1L
  if(level>=4) remaining<-1L+stats::rnbinom(1,size=3,mu=T/6)
  fast<-slow<-matrix(0,T,2);fast[1,]<-stats::rnorm(2);slow[1,]<-stats::rnorm(2)
  for(j in 2:T) {
   remaining<-remaining-1L;state[j]<-state[j-1]
   if(remaining<=0) {state[j]<-3L-state[j-1];remaining<-1L+stats::rnbinom(1,size=3,mu=T/6)}
   if(level==0) {fast[j,]<-stats::rnorm(2);slow[j,]<-0;next}
   drift<-if(level>=2) .12*tanh(rev(fast[j-1,])) else c(0,0)
   fast[j,]<-drop(A[[state[j]]]%*%fast[j-1,])+drift+drop(stats::rnorm(2)%*%noise)*.3
   slow[j,]<-.985*slow[j-1,]+stats::rnorm(2)*sqrt(1-.985^2)
  }
  intercept<-stats::rnorm(2,0,.5)
  latent<-fast+if(level>=2) .4*slow else 0
  # Positive-speed monotone warp, shared by both biomarkers within a person.
  speed<-rep(1,T-1)
  if(level>=3) {ab<-stats::rnorm(2);mid<-(utils::head(time,-1)+utils::tail(time,-1))/2
   speed<-exp(.25*(ab[1]*sin(2*pi*mid)+ab[2]*cos(2*pi*mid)))}
  warp<-c(0,cumsum(speed*diff(time)));warp<-warp/utils::tail(warp,1)
  if(level>=3) for(k in 1:2) latent[,k]<-stats::approx(time,latent[,k],xout=warp)$y
  motif_centers<-numeric()
  if(level>=2) {
   motif_centers<-stats::runif(stats::rpois(1,2),.1,.9)
   for(center in motif_centers) {
    pulse<-exp(-.5*((warp-center)/.025)^2)
    latent[,1]<-latent[,1]+.7*pulse;latent[,2]<-latent[,2]-.5*pulse
   }
  }
  rare<-level>=5 && stats::runif(1)<.05
  if(rare) {centers<-c(.2,.55,.8)+stats::runif(1,-.05,.05)
   for(center in centers) latent<-latent+outer(exp(-.5*((warp-center)/.015)^2),c(1.5,-1))}
  latent<-sweep(latent,2,intercept,'+')+outer(time,c(.2+.35*group[i],-.1))
  observed<-latent+matrix(stats::rnorm(T*2,0,.5),T,2)
  pieces[[i]]<-data.frame(id=sprintf('p%04d',i),time=rep(time,2),variable=rep(c('y1','y2'),each=T),value=as.vector(observed),group=group[i])
  truth[[i]]<-list(latent=latent,state=state,warp=warp,motif_centers=motif_centers,rare=rare)
 }
 list(data=do.call(rbind,pieces),subjects=data.frame(id=sprintf('p%04d',1:n),group=group),
  truth=list(persons=truth,A=A,level=level,y1_group_time_effect=.35,scope='Discrete-time nonlinear switching vector state model; dwell-time memory, two scales, warps, motifs. Not constant-marginal controls. T changes the discrete-time model.'))
}

la_simulation_irregular <- function(n=64L,steps=1024L,level=3L,visit_rate=20,
                             dropout_rate=.3,seed=1L) {
 stopifnot(n>=4,n%%2==0,steps>=32,level%in%0:5,visit_rate>0,dropout_rate>=0)
 withr::local_preserve_seed()
 set.seed(seed)
 dt<-1/steps;grid<-seq(0,1,length.out=steps+1)
 group<-rep(0:1,length.out=n);pieces<-truth<-vector('list',n)
 # Exact OU innovations; nonlinear cross-drift added with a split-step approximation.
 for(i in seq_len(n)) {
  b<-stats::rnorm(2,0,.5);z<-matrix(0,steps+1,2);z[1,]<-stats::rnorm(2)
  for(j in 2:(steps+1)) {
   cross<-if(level>=2) c(.5*tanh(z[j-1,2]),-.4*tanh(z[j-1,1])) else c(0,0)
   phi<-exp(-c(3,12)*dt)
   z[j,]<-phi*z[j-1,]+sqrt(1-phi^2)*stats::rnorm(2)+dt*cross
  }
  latent<-sweep(z,2,b,'+')+outer(grid,c(.2+.35*group[i],-.1))
  if(level==0) {
   times<-seq(0,1,length.out=21);index<-pmin(steps+1,findInterval(times,grid))
   ys<-latent[index,,drop=FALSE]+matrix(stats::rnorm(length(times)*2,0,.5),length(times),2)
   pieces[[i]]<-data.frame(id=sprintf('p%04d',i),time=rep(times,2),variable=rep(c('y1','y2'),each=length(times)),value=as.vector(ys),group=group[i])
   truth[[i]]<-list(latent=latent,grid=grid,intercept=b,visit_frailty=0,followup=1,dropout=FALSE,additional_visits=20L)
   next
  }
  rho<-if(level>=3) .7 else 0
  u<-if(level>=2) .6*(rho*b[1]/.5+sqrt(1-rho^2)*stats::rnorm(1)) else 0
  gh<-if(level>=4) .5 else 0;gl<-if(level>=5) .5 else 0
  last<-latent[1,]+stats::rnorm(2,0,.5);times<-0;ys<-matrix(last,1,2)
  end<-1;dropped<-FALSE;visits<-0L
  for(j in seq_len(steps)) {
   left<-grid[j];right<-grid[j+1];at<-left
   # Latent process is LEFT-constant inside the cell. Event hazards are exact
   # conditional on that approximation, including updates after each visit.
   repeat {
    lv<-visit_rate*exp(u+gh*tanh(last[1])+gl*tanh(latent[j,1]))
    ld<-if(level>=5) dropout_rate*exp(.7*tanh(latent[j,1])+.3*b[1]) else 0
    nexttime<-at+stats::rexp(1,lv+ld)
    if(nexttime>=right) break
    at<-nexttime
    if(stats::runif(1)<ld/(lv+ld)) {end<-at;dropped<-TRUE;break}
    last<-latent[j,]+stats::rnorm(2,0,.5);times<-c(times,at);ys<-rbind(ys,last)
    visits<-visits+1L
    if(visits>100000L) stop('Visit safety bound exceeded; no truncation returned')
   }
   if(dropped) break
  }
  pieces[[i]]<-data.frame(id=sprintf('p%04d',i),time=rep(times,2),variable=rep(c('y1','y2'),each=length(times)),value=as.vector(ys),group=group[i])
  truth[[i]]<-list(latent=latent,grid=grid,intercept=b,visit_frailty=u,followup=end,dropout=dropped,additional_visits=visits)
 }
 list(data=do.call(rbind,pieces),subjects=data.frame(id=sprintf('p%04d',1:n),group=group),
  truth=list(persons=truth,steps=steps,level=level,y1_group_time_effect=.35,visit_rate=visit_rate,
   history_effect=if(level>=4) .5 else 0,latent_effect=if(level>=5) .5 else 0,
   scope='Coupled two-marker process, shared frailty, last-observation visiting, current-latent visiting and competing dropout. Continuous event times conditional on a piecewise-constant latent approximation. Steps refinement required. Mean visits not matched across levels.'))
}

la_hawkes_expected_count <- function(mu,eta,decay,horizon=1) {
 stopifnot(mu>0,eta>=0,eta<1,decay>0,horizon>0)
 mu*(horizon/(1-eta)-eta*(-expm1(-decay*(1-eta)*horizon))/(decay*(1-eta)^2))
}

la_simulation_events <- function(n=64L,level=3L,eta=NULL,expected_events=24,
                           decay=12,beta=log(1.5),seed=1L) {
 stopifnot(n>=4,n%%2==0,level%in%0:5,expected_events>0,decay>0)
 if(is.null(eta)) eta<-if(level>=4) .65 else 0
 stopifnot(eta>=0,eta<1)
 withr::local_preserve_seed()
 set.seed(seed)
 mu<-expected_events/la_hawkes_expected_count(1,eta,decay)
 group<-rep(0:1,length.out=n);pieces<-truth<-vector('list',n)
 for(i in seq_len(n)) {
  at<-0;excitation<-0;times<-numeric();marks<-integer();probs<-list()
  rare<-level>=5 && stats::runif(1)<.05
  repeat {
   bound<-mu+excitation;wait<-stats::rexp(1,bound);at<-at+wait
   if(at>1) break
   excitation<-excitation*exp(-decay*wait)
   if(stats::runif(1)>(mu+excitation)/bound) next
   logit<-c(0,0,beta*group[i])
   if(level>=1 && length(marks)) logit[marks[length(marks)]]<-logit[marks[length(marks)]]+.7
   if(level>=2 && length(marks)>=2) {
    # A second-order interaction cannot be recovered from a first-order table.
    target<-1L+(sum(utils::tail(marks,2))%%3L);logit[target]<-logit[target]+.8
   }
   if(level>=3 && length(marks)>=5) logit[marks[1]]<-logit[marks[1]]+1.1
   if(rare && length(marks)>=8) logit[1L+(length(marks)%%3L)]<-logit[1L+(length(marks)%%3L)]+2
   probability<-exp(logit-max(logit));probability<-probability/sum(probability)
   mark<-sample.int(3L,1,prob=probability)
   times<-c(times,at);marks<-c(marks,mark);probs[[length(marks)]]<-probability
   excitation<-excitation+eta*decay
   if(length(marks)>100000L) stop('Event safety bound exceeded; no truncation returned')
  }
  pieces[[i]]<-data.frame(id=rep(sprintf('p%04d',i),length(times)),time=times,value=LETTERS[marks],group=rep(group[i],length(times)))
  truth[[i]]<-list(marks=marks,probabilities=probs,rare=rare)
 }
 list(data=do.call(rbind,pieces),subjects=data.frame(id=sprintf('p%04d',1:n),group=group),
  truth=list(persons=truth,mu=mu,eta=eta,decay=decay,expected_events=expected_events,
   level=level,conditional_C_vs_A_group_logodds=beta,
   scope='Exact empty-history exponential Hawkes clock using thinning, with history-dependent categorical marks. Finite-horizon expected counts matched analytically; counts/bigrams not matched samplewise. No event at zero forced; full roster includes zero-event people.'))
}
