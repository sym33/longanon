library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
set.seed(924);before<-.Random.seed;kind<-RNGkind()
withr::with_preserve_seed({
  set.seed(924, "L'Ecuyer-CMRG")
  rngtools::RNGseed(NULL)
  unseeded_kind <- RNGkind()
  simulate_longitudinal(longitudinal_design(), n = 4, seed = 132)
  stopifnot(is.null(rngtools::RNGseed()), identical(RNGkind(), unseeded_kind))
})
for(type in c('regular','irregular','events')) {
 d<-longitudinal_design(type,episodes=2,points=24,nodes=48,empty_units=.15)
 a<-simulate_longitudinal(d,n=12,seed=132,return_truth=TRUE)
 b<-simulate_longitudinal(d,n=12,seed=132,return_truth=TRUE)
 stopifnot(identical(a,b),identical(before,.Random.seed),identical(kind,RNGkind()),nrow(a$data$subjects)==12,nrow(a$data$episodes)==24,
  identical(a$metadata$source,'No real data or empirical schedule templates'),!is.null(a$truth))
 stopifnot(is.null(simulate_longitudinal(d,n=4,seed=1)$truth))
 z<-subset_longitudinal(a$data,a$data$subjects$id[1:2]);stopifnot(nrow(z$subjects)==2,nrow(z$episodes)==4)
 if(type=='regular') stopifnot(all(a$data$measurements$status=='observed'),!anyDuplicated(a$data$measurements[c('episode_id','variable','time')]))
 if(type=='events') {
  s<-setNames(a$data$subjects$sensitive,a$data$subjects$id)
  err(longitudinal_events(a$data,s,.1,ties='source_order'))
  p<-longitudinal_events(a$data,s,.1,ties='source_order',episode_policy='person_clock')
  stopifnot(nrow(p$cohort$subjects)==12,nrow(p$cohort$events)==nrow(a$data$events),p$audit$original_episodes==24)
 }
}
err(longitudinal_design('regular',coupling=1.1));err(longitudinal_design('events',memory=0));err(longitudinal_design('irregular',visit_rate=Inf))
err(simulate_longitudinal(longitudinal_design(),seed=.Machine$integer.max+1))

# Isolating mechanism controls: fixed stationary node variance/noise and no
# regimes, motifs, missingness, dropout or empty units.
base<-list(type='regular',points=32,episodes=1,coupling=0,regime_strength=0,rare_motif=0,noise=.05,empty_units=0,dropout=0)
short<-do.call(longitudinal_design,c(base,list(memory=.015)))
long<-do.call(longitudinal_design,c(base,list(memory=.6)))
a<-diagnose_longitudinal(simulate_longitudinal(short,100,seed=44))$summary
b<-diagnose_longitudinal(simulate_longitudinal(long,100,seed=44))$summary
stopifnot(b['common_grid_lag1']>a['common_grid_lag1']+.35)
base$coupling<-.9;coupled<-do.call(longitudinal_design,c(base,list(memory=.6)))
c<-diagnose_longitudinal(simulate_longitudinal(coupled,100,seed=44))$summary
stopifnot(c['common_grid_cross_correlation']>b['common_grid_cross_correlation']+.5)
base<-list(type='irregular',nodes=64,visit_rate=35,missing=0,replicates=0,batch=0,dropout=0,empty_units=0,rare_motif=0,regime_strength=0)
a<-simulate_longitudinal(do.call(longitudinal_design,c(base,list(informative_visits=0))),120,seed=55,return_truth=TRUE)
b<-simulate_longitudinal(do.call(longitudinal_design,c(base,list(informative_visits=2))),120,seed=55,return_truth=TRUE)
da<-diagnose_longitudinal(a)$summary;db<-diagnose_longitudinal(b)$summary
stopifnot(db['latent_sampling_enrichment']>da['latent_sampling_enrichment']+.35,is.na(db['common_grid_lag1']))
# Force structural features rather than hoping for a rare event in a tiny draw.
x<-simulate_longitudinal(longitudinal_design('irregular',replicates=1,batch=1,missing=.3,dropout=0,empty_units=0),12,seed=6)
stopifnot(diagnose_longitudinal(x)$summary['measurement_replicates']>0,any(x$data$measurements$status=='missing'))
empty<-simulate_longitudinal(longitudinal_design('events',empty_units=1),8,seed=2)$data
stopifnot(nrow(empty$subjects)==8,nrow(empty$events)==0,nrow(empty$episodes)==8)
cat('Independent three-type laws, RNG isolation, full rosters, episodes and separate mechanism controls passed.\n')
