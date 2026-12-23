#' Simulate isolating longitudinal disclosure-control challenges
#'
#' Generates artificial data under a specified law, not learned synthesis.
#' Regular controls vary switching speed with unit conditional pointwise process
#' variance. Irregular controls vary shared frailty at a fixed marginal visiting
#' distribution. Events vary sensitive-order association with matched activity
#' and bigram counts, episode lengths and paired clocks. These controls are
#' separate from the cumulative rich stress scenarios.
#' @param type Regular, irregular or events.
#' @param n Number of people, at least four and divisible by four.
#' @param seed Nonnegative integer random seed.
#' @param parameters Named list of domain-specific public parameters. Regular:
#'   T=128, switch_rate=2, phase_sd=0. Irregular: mean_visits=20, rho=.5,
#'   log_rate_sd=.7. Events: q=.75, kappa=.3, beta=log(1.5).
#' @param return_truth Include private evaluation truth. Individual latent states
#'   must not enter protection or attacker fitting. Event sensitive labels are
#'   private simulated input in the subject roster even when truth is omitted.
#' @return List with observed data, full subjects, metadata and optional truth.
#' @export
#' @examples
#' z <- simulate_longitudinal_control("regular",n=8,parameters=list(switch_rate=1))
#' e <- simulate_longitudinal_control("events",n=16,parameters=list(kappa=.4))
simulate_longitudinal_control <- function(type=c('regular','irregular','events'),
 n=128L,seed=1L,parameters=list(),return_truth=FALSE) {
 type<-match.arg(type);scalar(n,'n',4,TRUE,FALSE);scalar(seed,'seed',0,TRUE,FALSE)
 if(n%%4) stop('n must be divisible by four.')
 if(!is.list(parameters)||length(parameters)&&
    (is.null(names(parameters))||anyNA(names(parameters))||any(!nzchar(names(parameters)))||anyDuplicated(names(parameters)))) stop('parameters must be a uniquely named list.')
 defaults<-switch(type,regular=list(T=128L,switch_rate=2,phase_sd=0),
  irregular=list(mean_visits=20,rho=.5,log_rate_sd=.7),events=list(q=.75,kappa=.3,beta=log(1.5)))
 if(!all(names(parameters)%in%names(defaults))) stop('Unknown domain parameter.')
 for(name in names(parameters)) defaults[[name]]<-parameters[[name]]
 for(value in defaults) if(!is.numeric(value)||is.complex(value)||length(value)!=1||!is.finite(value)) stop('Parameters must be finite numeric scalars.')
 if(type=='regular') scalar(defaults$T,'T',8,TRUE,FALSE)
 if(!is.logical(return_truth)||length(return_truth)!=1||is.na(return_truth)) stop('return_truth must be TRUE or FALSE.')
 fun<-switch(type,regular=la_control_regular,irregular=la_control_irregular,events=la_control_events)
 x<-do.call(fun,c(list(n=n,seed=seed),defaults))
 if(is.null(x$subjects)) {
  ids<-unique(x$data$id);x$subjects<-data.frame(id=ids,group=x$data$group[match(ids,x$data$id)])
 }
 if(type=='events') x$subjects$sensitive<-as.character(x$truth$sensitive)
 if(type=='irregular') x$truth$visit_baseline_covariance<-(defaults$mean_visits-1)*.5*defaults$log_rate_sd*defaults$rho
 x$metadata<-list(type=type,parameters=defaults,seed=seed,scope='Isolating artificial-data control; no clinical validity or privacy guarantee')
 if(!return_truth) x$truth<-NULL
 x
}

# Proof-of-design generators. Not the complete 18-case benchmark.
# Truth objects are PRIVATE evaluation inputs and must not be given to methods.
la_control_regular <- function(n=64L,T=128L,switch_rate=2,phase_sd=0,seed=1L) {
 stopifnot(n>=4,n%%2==0,T>=8,switch_rate>=0,phase_sd>=0)
 withr::local_preserve_seed()
 set.seed(seed)
 t<-seq(0,1,length.out=T);delta_ref<-1/127
 kappa<- -log(c(.98,.65))/delta_ref
 group<-rep(0:1,length.out=n);intercept<-stats::rnorm(n,0,.5)
 Z<-warp<-matrix(NA_real_,n,T);regimes<-vector('list',n)
 for(i in 1:n) {
  coefficients<-stats::rnorm(2);mid<-(utils::head(t,-1)+utils::tail(t,-1))/2
  speed<-exp(phase_sd*(coefficients[1]*sin(2*pi*mid)+coefficients[2]*cos(2*pi*mid)))
  h<-c(0,cumsum(speed*diff(t)));h<-h/utils::tail(h,1);warp[i,]<-h
  switches<-sort(stats::runif(stats::rpois(1,switch_rate)));knots<-c(0,switches,1)
  state<-(seq_len(length(knots)-1)-1L)%%2L+1L
  integral<-c(0,cumsum(diff(knots)*kappa[state]))
  A<-stats::approx(knots,integral,xout=h,rule=2,ties='ordered')$y
  dA<-diff(A);phi<-exp(-dA);innovation<-sqrt(-expm1(-2*dA));z<-numeric(T);z[1]<-stats::rnorm(1)
  for(j in 2:T) z[j]<-phi[j-1]*z[j-1]+innovation[j-1]*stats::rnorm(1)
  Z[i,]<-z
  regimes[[i]]<-list(latent_switches=switches,
   observed_switches=if(length(switches)) stats::approx(h,t,xout=switches)$y else numeric(),phi=phi)
 }
 latent<-Z+intercept+outer(.2+.35*group,t)
 value<-latent+matrix(stats::rnorm(n*T,0,.5),n,T)
 list(data=data.frame(id=rep(sprintf('p%04d',1:n),each=T),time=rep(t,n),value=as.vector(t(value)),group=rep(group,each=T)),
  truth=list(latent=latent,process=Z,warp=warp,regimes=regimes,kappa=kappa,
   switch_rate=switch_rate,phase_sd=phase_sd,process_point_variance=1,
   scope='Exact conditional OU transition with switching speed; monotone piecewise-linear warp; not all C-R ladder composites'))
}

la_control_irregular <- function(n=64L,mean_visits=20,rho=.5,log_rate_sd=.7,seed=1L) {
 stopifnot(n%%2==0,mean_visits>1,abs(rho)<=1,log_rate_sd>=0)
 withr::local_preserve_seed()
 set.seed(seed)
 group<-rep(0:1,length.out=n);z<-stats::rnorm(n);e<-stats::rnorm(n)
 b<-.5*z;u<-log_rate_sd*(rho*z+sqrt(1-rho^2)*e)
 rate<-(mean_visits-1)*exp(u-log_rate_sd^2/2)
 count<-1L+stats::rpois(n,rate);pieces<-vector('list',n);latent<-vector('list',n)
 for(i in 1:n) {
  time<-c(0,sort(stats::runif(count[i]-1)));process<-numeric(count[i]);process[1]<-stats::rnorm(1)
  if(count[i]>1) for(j in 2:count[i]) {
   phi<-exp(-4*(time[j]-time[j-1]));process[j]<-phi*process[j-1]+sqrt(1-phi^2)*stats::rnorm(1)
  }
  mean<-b[i]+(.2+.35*group[i])*time+process
  pieces[[i]]<-data.frame(id=sprintf('p%04d',i),time=time,value=mean+stats::rnorm(count[i],0,.5),group=group[i])
  latent[[i]]<-data.frame(time=time,value=mean)
 }
 list(data=do.call(rbind,pieces),subjects=data.frame(id=sprintf('p%04d',1:n),group=group),
  truth=list(intercept=b,visit_frailty=u,rate=rate,count=count,latent=latent,
   rho=rho,log_rate_sd=log_rate_sd,expected_visits=mean_visits,
   theoretical_count_variance=mean_visits-1+(mean_visits-1)^2*expm1(log_rate_sd^2),
   scope='Native continuous visit times; baseline plus shared-frailty Poisson visits and OU biomarker; not history/latent-value feedback or dropout'))
}

la_control_events <- function(n=64L,q=.5,kappa=0,beta=log(1.5),seed=1L) {
 stopifnot(n%%4==0,q>=0,q<=1,kappa>=0,kappa<.5)
 withr::local_preserve_seed()
 set.seed(seed)
 group<-rep(0:1,length.out=n);sensitive<-integer(n)
 for(g in 0:1) sensitive[group==g]<-sample(rep(0:1,length.out=sum(group==g)))
 selector<-stats::runif(n);priority<-matrix(stats::runif(n*8),n,8)
 bc<-stats::runif(n)<.5+kappa*(2*sensitive-1);de<-stats::runif(n)<stats::plogis(beta*group)
 gaps<-matrix(stats::rexp(n*16),n,16);labels<-c('B','C','D','E','F','G','H','I')
 pieces<-vector('list',n)
 for(i in 1:n) {
  arms<-if(selector[i]<q) labels[order(priority[i,])] else labels
  orient<-function(a,x,y,want) {p<-match(c(x,y),a);if((p[1]<p[2])!=want) a[p]<-a[rev(p)];a}
  arms<-orient(arms,'B','C',bc[i]);arms<-orient(arms,'D','E',de[i])
  path<-c('A',as.vector(rbind(arms,rep('A',8))))
  time<-c(0,cumsum(gaps[i,]));time<-time/utils::tail(time,1)
  pieces[[i]]<-data.frame(id=sprintf('p%04d',i),time=time,value=path,group=group[i])
 }
 list(data=do.call(rbind,pieces),subjects=data.frame(id=sprintf('p%04d',1:n),group=group),
  truth=list(sensitive=sensitive,bc_order=bc,de_order=de,log_odds_effect=beta,
   q=q,kappa=kappa,records_per_person=17L,
   scope='Matched activity/bigram counts and episode length; shared clocks across q; not a semi-Markov/Hawkes or censoring generator'))
}
