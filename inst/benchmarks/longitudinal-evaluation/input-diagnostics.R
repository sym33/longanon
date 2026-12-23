# Regenerate locked simulated inputs only; never another independent cohort.
.libPaths(c('tools/vendor/validated-0.9.0-library','tools/vendor/library',.libPaths()))
library(longanon);source('validation/longitudinal-evaluation/helpers.R')
if(!file.exists('validation/longitudinal-evaluation/numeric/COMPLETE.txt')) stop('Wait for all numeric cohorts.')
u<-read.csv('validation/longitudinal-evaluation/numeric/utility.csv',stringsAsFactors=FALSE)
rows<-list();maximum_difference<-0
for(scenario in c('regular','irregular')) for(index in 1:72) {
 model<-le_model(scenario);set.seed(1930000L+if(scenario=='regular') index else 10000L+index)
 d<-le_generate(96,model,'m');a<-le_generate(256,model,'a');t<-le_generate(256,model,'t')
 phase<-if(index<=4) 'attack_training' else if(index<=8) 'development' else 'validation';cohort<-if(index<=8) index else index-8
 v<-trajectory_summary(la_data(d,if(scenario=='regular') 'regular' else 'irregular'))
 actual<-u[u$scenario==scenario&u$phase==phase&u$cohort==cohort&u$config=='original'&u$metric %in% names(v),]
 if(nrow(actual)!=length(v)) stop('Missing original summary; cannot establish input reproduction.')
 difference<-max(abs(actual$value-v[match(actual$metric,names(v))]))
 if(difference>1e-12) stop('Regenerated input differs from the actual original reference.')
 maximum_difference<-max(maximum_difference,difference)
 target_count<-function(h) sum(vapply(split(t,t$id),function(p) any(p$time<=2.5)&&any(p$time>=2.5+h),logical(1)))
 rows[[length(rows)+1L]]<-data.frame(scenario=scenario,phase=phase,cohort=cohort,
  train_people=length(unique(d$id)),train_observations=nrow(d),mean_train_visits=nrow(d)/96,
  aux_people=256,test_people=256,forecast_half_year_eligible=target_count(.5),forecast_one_half_year_eligible=target_count(1.5),
  maximum_original_summary_difference=difference)
}
write.csv(do.call(rbind,rows),'validation/longitudinal-evaluation/results/input-diagnostics.csv',row.names=FALSE)
writeLines(paste('Every locked input cohort reproduces actual original temporal summaries; max difference',maximum_difference),
 'validation/longitudinal-evaluation/results/input-reproduction.txt')
