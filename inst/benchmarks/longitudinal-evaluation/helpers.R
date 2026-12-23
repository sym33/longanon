# PRIVATE simulated-data comparison helpers. No automatic data download.
le_model<-function(scenario) list(scenario=scenario,n=96L,T=64L,time=seq(0,6,length.out=64),effect=.35,
 spec=functional_spec(c(0,6),n_basis=10,lambda=.01),tau2=.45^2)
le_generate<-function(n,model,prefix) {
 g<-rep(0:1,length.out=n);z<-matrix(rnorm(n*2),n);b0<-z[,1];b1<-.45*(.25*z[,1]+sqrt(1-.25^2)*z[,2])
 quad<-if(model$scenario=='irregular') rnorm(n,0,.06) else rep(0,n)
 pieces<-lapply(seq_len(n),function(i) {
  t<-model$time
  if(model$scenario=='irregular') t[2:63]<-t[2:63]+runif(62,-.025,.025)
  v<-b0[i]+(.2+model$effect*g[i]+b1[i])*t+quad[i]*(t-3)^2+rnorm(64,0,.3)
  keep<-rep(TRUE,64)
  if(model$scenario=='irregular') {
   keep<-runif(64)<plogis(.6+.35*v)
   end<-if(runif(1)<plogis(-1+.45*(b0[i]+6*b1[i]))) runif(1,3.2,5.5) else 6
   keep<-keep&t<=end;keep[1:4]<-TRUE
  }
  data.frame(id=sprintf('%s%04d',prefix,i),time=t[keep],value=v[keep],group=g[i],visit=which(keep))
 });do.call(rbind,pieces)
}
le_configs<-function() {
 r<-data.frame(config=c('original','projection','rowwise_k4'),method=c('original','projection','rowwise'),k=c(NA,NA,4),bucket=NA)
 for(method in c('sts','sdc')) for(k in c(2,4,8)) r<-rbind(r,data.frame(config=paste0(method,'_k',k),method=method,k=k,bucket=NA))
 for(b in c(5,20)) r<-rbind(r,data.frame(config=paste0('flex_b',b),method='flex',k=NA,bucket=b))
 r
}
le_project<-function(d,model) {
 if(model$scenario=='regular') return(d)
 x<-la_data(d,'irregular');fit<-fit_functional(x,model$spec)
 pred<-predict(fit,newdata=model$time,extrapolation='model')
 if(!is.data.frame(pred)||!all(c('id','time','value') %in% names(pred))) stop('Unexpected functional prediction schema.')
 pred$group<-d$group[match(pred$id,d$id)];pred$visit<-as.integer(ave(pred$time,pred$id,FUN=seq_along));pred

}
le_release<-function(d,model,cfg) {
 method<-cfg$method
 if(method=='original') return(list(draws=list(d),origins=setNames(lapply(unique(d$id),identity),unique(d$id)),external=NULL))
 if(method=='projection') {p<-le_project(d,model);return(list(draws=list(p),origins=setNames(lapply(unique(p$id),identity),unique(p$id)),external=NULL))}
 if(method=='rowwise') {
  out<-d
  for(g in 0:1) for(v in unique(d$visit)) {
   at<-which(d$group==g&d$visit==v)
   if(length(at)<cfg$k) {out$value[at]<-NA_real_;next}
   fit<-sdcMicro::microaggregation(data.frame(value=d$value[at]),aggr=cfg$k,method='mdav')
   out$value[at]<-as.matrix(fit$mx)[,1]
  }
  out<-out[is.finite(out$value),]
  return(list(draws=list(out),origins=setNames(lapply(unique(out$id),identity),unique(out$id)),external=NULL))
 }
 # Stratification is public for every method and attacker.
 inputs<-lapply(0:1,function(g) if(method=='flex') d[d$group==g,] else le_project(d[d$group==g,],model))
 result<-lapply(0:1,function(g) {
  part<-inputs[[g+1]];x<-if(method!='flex') la_data(part,'regular') else NULL
  if(method %in% c('sts','sdc')) {
   z<-if(method=='sts') anonymize_trajectories(x,cfg$k,'sts',return_audit=TRUE) else anonymize_sdc(x,cfg$k,return_audit=TRUE)
   p<-z$release$data;names(z$audit$origins)<-paste0('g',g,'_',names(z$audit$origins));p$id<-paste0('g',g,'_',p$id);p$group<-g
   return(list(draws=list(p),origins=z$audit$origins,external=NULL))
  }
  part$visit<-as.integer(ave(part$time,part$id,FUN=seq_along))
  if(model$scenario=='regular') fit<-synthesize_flexsynth(part[c('id','visit','value')],m=3L,
   tuning=flexsynth::synth_control(proper=TRUE,cart=list(minbucket=cfg$bucket))) else
   fit<-flexsynth::synth(part[c('id','visit','time','value')],structure=~id/visit,m=3L,
    constraints=list(flexsynth::rule(time>=0 & time<=6),flexsynth::rule(!anyDuplicated(time),scope='unit')),
    tuning=flexsynth::synth_control(proper=TRUE,count_model='conditional',cart=list(minbucket=cfg$bucket)))
  if(!is.list(fit$syn)||length(fit$syn)!=3) stop('Three actual synthetic draws required.')
  draws<-lapply(fit$syn,function(p) {
   if(any(p$visit<1|p$visit>64|p$visit!=floor(p$visit))) stop('Invalid synthetic public visit.')
   out<-data.frame(id=paste0('g',g,'_',p$id),time=if(model$scenario=='regular') model$time[p$visit] else p$time,value=p$value,group=g)
   out[order(out$id,out$time),]
  })
  list(draws=draws,origins=NULL,external=fit)
 })
 draws<-lapply(seq_along(result[[1]]$draws),function(j) do.call(rbind,lapply(result,function(z) z$draws[[j]])))
 list(draws=draws,origins=if(method=='flex') NULL else c(result[[1]]$origins,result[[2]]$origins),external=if(method=='flex') lapply(result,`[[`,'external') else NULL)
}
le_union<-function(draws) do.call(rbind,lapply(seq_along(draws),function(j) {p<-draws[[j]];p$id<-paste0('draw',j,'_',p$id);p}))
le_parts<-function(d) split(d,d$id)
# Predictions at ACTUAL query times use emitted records only. No extrapolation.
le_cache_core<-function(query,reference) {
 q<-le_parts(query);r<-le_parts(reference);times<-unlist(lapply(q,`[[`,'time'),use.names=FALSE)
 pred<-time_distance<-matrix(NA_real_,length(times),length(r))
 for(j in seq_along(r)) {
  p<-r[[j]]
  if(nrow(p)>=2) pred[,j]<-approx(p$time,p$value,xout=times,rule=1,ties='ordered')$y
  idx<-findInterval(times,p$time);left<-p$time[pmax(1,idx)];right<-p$time[pmin(nrow(p),idx+1)]
  time_distance[,j]<-pmin(abs(times-left),abs(times-right))
 }
 list(query=q,reference=r,pred=pred,time_distance=time_distance,
  rows=split(seq_along(times),rep(seq_along(q),lengths(lapply(q,`[[`,'time')))),
  qgroup=vapply(q,function(p) p$group[1],numeric(1)),rgroup=vapply(r,function(p) p$group[1],numeric(1)))
}
le_cache<-function(query,reference,compact=FALSE) {
 if(!compact) return(le_cache_core(query,reference))
 groups<-setNames(lapply(0:1,function(g) le_cache_core(query[query$group==g,],reference[reference$group==g,])),as.character(0:1))
 list(query=le_parts(query),reference=le_parts(reference),groups=groups)
}
le_features<-function(cache,profile,scale,derivative_scale) {
 if(is.null(cache$groups)) return(le_features_core(cache,profile,scale,derivative_scale))
 out<-do.call(rbind,lapply(cache$groups,le_features_core,profile=profile,scale=scale,derivative_scale=derivative_scale))
 # rbind on named lists prefixes row names; explicitly restore opaque query keys.
 rownames(out)<-unlist(lapply(cache$groups,function(g) names(g$query)),use.names=FALSE)
 out[names(cache$query),,drop=FALSE]
}
le_linkage<-function(cache,q,spread,scale,origins) {
 groups<-if(is.null(cache$groups)) list(cache) else cache$groups
 rows<-list()
 for(ca in groups) for(ii in seq_along(ca$query)) {
  pp<-ca$query[[ii]];nn<-min(q,nrow(pp));at<-if(spread=='prefix') seq_len(nn) else unique(round(seq(1,nrow(pp),length.out=nn)))
  refs<-which(ca$rgroup==pp$group[1]);pred<-ca$pred[ca$rows[[ii]][at],refs,drop=FALSE]
  delta<-sweep(pred,1,pp$value[at],'-')/scale;delta[!is.finite(delta)]<-1
  timing<-pmin(ca$time_distance[ca$rows[[ii]][at],refs,drop=FALSE]/.05,1)
  distance<-colMeans((pmin(delta^2,1)+timing^2)/2);best<-refs[abs(distance-min(distance))<1e-12]
  ids<-sub('^draw1_','',names(ca$reference)[best]);sets<-lapply(ids,function(id) origins[[id]])
  hit<-vapply(sets,function(s) pp$id[1] %in% s,logical(1))
  rows[[pp$id[1]]]<-c(origin_hit=mean(hit),uniform_person_hit=mean(hit/lengths(sets)))
 }
 rowMeans(do.call(cbind,rows[names(cache$query)]))
}
le_profiles<-function() expand.grid(q=c(2L,4L,8L,16L),spread=c('prefix','spread'),quantum=c(0,.2),stringsAsFactors=FALSE)
le_features_core<-function(cache,profile,scale,derivative_scale) {
 nq<-length(cache$query);nr<-length(cache$reference)
 selected<-lapply(cache$query,function(p) {
  q<-min(nrow(p),profile$q)
  if(profile$spread=='prefix') seq_len(q) else unique(as.integer(round(seq(1,nrow(p),length.out=q))))
 })
 lengths<-lengths(selected);group<-rep(seq_len(nq),lengths)
 rows<-unlist(Map(function(r,i) r[i],cache$rows,selected),use.names=FALSE)
 values<-unlist(Map(function(p,i) p$value[i],cache$query,selected),use.names=FALSE)
 times<-unlist(Map(function(p,i) p$time[i],cache$query,selected),use.names=FALSE)
 if(profile$quantum>0) values<-round(values/profile$quantum)*profile$quantum
 pred<-cache$pred[rows,,drop=FALSE]
 delta<-sweep(pred,1,values,'-')/scale;delta[!is.finite(delta)]<-1
 timed<-pmin(cache$time_distance[rows,,drop=FALSE]/.05,1)
 level<-rowsum((pmin(delta^2,1)+timed^2)/2,group,reorder=FALSE)/lengths
 timing<-rowsum(timed,group,reorder=FALSE)/lengths
 available<-rowsum(is.finite(pred)*1,group,reorder=FALSE)/lengths
 first<-which(!duplicated(group));last<-c(first[-1]-1L,length(group))
 right<-setdiff(seq_along(group),first);left<-right-1L
 if(length(right)) {
  dt<-times[right]-times[left]
  derivative<-sweep(pred[right,,drop=FALSE]-pred[left,,drop=FALSE],1,dt,'/')
  e<-sweep(derivative,1,(values[right]-values[left])/dt,'-')/derivative_scale;e[!is.finite(e)]<-1
  shape<-matrix(1,nq,nr)
  active<-unique(group[right]);shape[active,]<-rowsum(pmin(e^2,1),group[right],reorder=FALSE)/(lengths[active]-1)
 } else shape<-matrix(1,nq,nr)
 out<-matrix(NA_real_,nq,7,dimnames=list(names(cache$query),c('level1','level5','shape1','shape5','timing1','timing5','available')))
 small<-function(v) {n<-min(5,length(v));mean(sort(v,partial=n)[seq_len(n)])}
 for(g in 0:1) {
  at<-which(cache$qgroup==g);refs<-which(cache$rgroup==g)
  for(i in at) out[i,]<-c(min(level[i,refs]),small(level[i,refs]),min(shape[i,refs]),small(shape[i,refs]),
    min(timing[i,refs]),small(timing[i,refs]),mean(available[i,refs]))
 }
 out
}

le_risk<-function(a,b,c,gm,gn,ga,rare_m,rare_n,direction=1) {
 # Equal public treatment strata, separate auxiliary calibration per stratum.
 all<-lapply(0:1,function(g) {
  m<-direction*a[gm==g];n<-direction*b[gn==g];cal<-direction*c[ga==g]
  z<-calibrate_temporal_attack(m,n,cal)
  accept<-function(v) as.numeric(v>z['boundary'])+z['tie_probability']*as.numeric(v==z['boundary'])
  rm<-rare_m[gm==g];rn<-rare_n[gn==g]
  c(auc=z['auc'],tpr=z['tpr'],fpr=z['fpr'],rare_tpr=if(any(rm)) mean(accept(m[rm])) else NA,
    rare_fpr=if(any(rn)) mean(accept(n[rn])) else NA)
 });v<-Reduce('+',all)/2;names(v)<-c('auc','tpr','fpr','rare_tpr','rare_fpr');v
}
le_scales<-function(aux) {
 p<-le_parts(aux);s<-sd(aux$value);der<-sd(unlist(lapply(p,function(p) diff(p$value)/diff(p$time))))
 c(value=if(is.finite(s)&&s>0) s else 1,derivative=if(is.finite(der)&&der>0) der else 1)
}
le_rare<-function(d,aux) {
 features<-function(d) t(vapply(le_parts(d),function(p) c(mean(p$value),coef(lm(value~time,p))[2],max(p$time)),numeric(3)))
 a<-features(aux);x<-features(d);center<-colMeans(a);s<-apply(a,2,sd);s[!is.finite(s)|s==0]<-1
 distance<-function(z) rowSums(sweep(sweep(z,2,center,'-'),2,s,'/')^2)
 distance(x)>quantile(distance(a),.9,names=FALSE)
}
le_forecast<-function(train,test,horizon) {
 pairs<-lapply(le_parts(train),function(p) {
  ij<-combn(nrow(p),2);dt<-p$time[ij[2,]]-p$time[ij[1,]]
  keep<-abs(dt-horizon)<=.15;ij<-ij[,keep,drop=FALSE];dt<-dt[keep]
  if(!length(dt)) return(NULL)
  data.frame(y=p$value[ij[2,]],last=p$value[ij[1,]],dt=dt,time=p$time[ij[1,]],group=p$group[1])
 });pairs<-do.call(rbind,pairs)
 if(is.null(pairs)||nrow(pairs)<10) stop('Too few forecast pairs at declared elapsed-time horizon.')
 design<-function(p) cbind(1,p$last,p$dt,p$time,p$group,p$group*p$dt)
 x<-design(pairs);fit<-solve(crossprod(x)+diag(1e-6,ncol(x)),crossprod(x,pairs$y))
 queries<-lapply(le_parts(test),function(p) {
  known<-which(p$time<=2.5);target<-which(p$time>=2.5+horizon)
  if(!length(known)||!length(target)) return(NULL)
  a<-tail(known,1);b<-target[1]
  data.frame(y=p$value[b],last=p$value[a],dt=p$time[b]-p$time[a],time=p$time[a],group=p$group[1])
 });q<-do.call(rbind,queries)
 if(is.null(q)||!nrow(q)) stop('No forecast targets observed; no latent imputation.')
 c(rmse=sqrt(mean((q$y-drop(design(q)%*%fit))^2)),queries=nrow(q))
}
le_hidden<-function(query,aux,draws) {
 cols<-c('id','time','value','group')
 reference<-rbind(transform(aux[cols],id=paste0('aux_',id)),le_union(draws)[cols]);parts<-le_parts(query)
 # Same known/target ACTUAL calendar times per query for both predictors.
 cache_a<-le_cache(query,aux);cache_b<-le_cache(query,reference)
 out<-lapply(c('middle','future_short','future_long'),function(task) {
  rows<-lapply(seq_along(parts),function(i) {
   p<-parts[[i]];n<-nrow(p);if(n<8) return(NULL)
   known<-if(task=='middle') unique(c(1,2,n-1,n)) else 1:4
   target<-if(task=='middle') unique(round(c(n*.4,n*.6))) else if(task=='future_short') 5L else min(n,12L)
   if(length(intersect(known,target))) return(NULL)
   choose<-function(cache) {
    refs<-which(cache$rgroup==p$group[1]);rr<-cache$rows[[i]][known]
    d<-sweep(cache$pred[rr,refs,drop=FALSE],1,p$value[known],'-')
    d[!is.finite(d)]<-100;loss<-colMeans(d^2)
    valid<-colSums(is.finite(cache$pred[cache$rows[[i]][target],refs,drop=FALSE]))==length(target)
    if(!any(valid)) return(rep(NA_real_,length(target)))
    at<-refs[which.min(ifelse(valid,loss,Inf))]
    cache$pred[cache$rows[[i]][target],at]
   }
   data.frame(truth=p$value[target],baseline=choose(cache_a),assisted=choose(cache_b))
  });z<-do.call(rbind,rows);ok<-complete.cases(z)
  if(!any(ok)) return(data.frame(task=task,eligible=0,baseline_rmse=NA,assisted_rmse=NA,improvement=NA,baseline_error=NA,assisted_error=NA))
  z<-z[ok,];a<-sqrt(mean((z$baseline-z$truth)^2));b<-sqrt(mean((z$assisted-z$truth)^2))
  data.frame(task=task,eligible=nrow(z),baseline_rmse=a,assisted_rmse=b,improvement=a-b,
    baseline_error=mean((z$baseline>0)!=(z$truth>0)),assisted_error=mean((z$assisted>0)!=(z$truth>0)))
 });do.call(rbind,out)
}
le_analysis<-function(draws,n_original) {
 fits<-lapply(draws,analyse_longitudinal_model)
 fixed<-if(length(fits)==1) fits[[1]]$fixed else {
  # The actual external Track A combining code, with PERSON sample counts.
  combine<-getFromNamespace('combine_estimates','flexsynth')
  z<-combine(lapply(fits,function(f) c(effect=unname(f$fixed['estimate']))),
   lapply(fits,function(f) c(effect=unname(f$fixed['se']^2))),n=n_original,
   k=mean(vapply(draws,function(d) length(unique(d$id)),integer(1))),proper=TRUE,
   rule='synthpop',population_inference=TRUE,conf.level=.95)
  c(estimate=z$estimate,se=z$std.error,lower=z$conf.low,upper=z$conf.high,p_value=z$p.value)
 }
 c(fixed,random_slope_variance=mean(vapply(fits,`[[`,numeric(1),'random_slope_variance')),
  random_intercept_variance=mean(vapply(fits,`[[`,numeric(1),'random_intercept_variance')),
  residual_variance=mean(vapply(fits,`[[`,numeric(1),'residual_variance')))
}
le_utility<-function(draws,model,test) {
 summaries<-lapply(draws,function(d) {
  x<-la_data(d,if(model$scenario=='regular'&&all(vapply(le_parts(d),nrow,integer(1))==64)) 'regular' else 'irregular')
  dep<-temporal_dependence(x,c(0,.11,.3,.6,1.2,2.5,6))
  feat<-trajectory_features(x);obs<-observation_process(x,6,grace=.15)$summary
  c(trajectory_summary(x),mean_observations=mean(feat$observations),
    setNames(dep$pairs,paste0('pairs_',seq_len(nrow(dep)))),
    setNames(dep$subjects,paste0('pair_subjects_',seq_len(nrow(dep)))),quadratic_variance=var(feat$quadratic,na.rm=TRUE),
    residual_feature_variance=mean(feat$linear_residual_variance,na.rm=TRUE),
    slope_change_mean=mean(feat$slope_change,na.rm=TRUE),obs,
    setNames(dep$semivariance,paste0('variogram_',seq_len(nrow(dep)))),
    setNames(dep$centred_pair_correlation,paste0('pair_correlation_',seq_len(nrow(dep)))),
    forecast_half_year=le_forecast(d,test,.5)['rmse'],forecast_one_half_year=le_forecast(d,test,1.5)['rmse'])
 });Reduce('+',summaries)/length(summaries)
}

# Frozen probability-forest predictions are row independent. Avoid rebuilding
# the same C++ forest separately for member/test/calibration role matrices.
le_score_sets<-function(fit,features) {
 sizes<-vapply(features,nrow,integer(1));score<-score_temporal_attack(fit,do.call(rbind,features))
 ends<-cumsum(sizes);starts<-c(1L,head(ends,-1L)+1L)
 lapply(seq_along(features),function(i) score[seq.int(starts[i],ends[i])])
}
