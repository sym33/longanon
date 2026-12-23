args<-commandArgs(TRUE);if(length(args)!=1L||file.exists(args[1]))stop('Use cross-sectional.R NEW_DIRECTORY.')
library(longanon);stopifnot(requireNamespace('sdcMicro',quietly=TRUE))
dir.create(args[1],recursive=TRUE);out<-normalizePath(args[1]);dir.create(file.path(out,'private'));dir.create(file.path(out,'public'))
variables<-c('age','expend','income','savings');runs<-analyses<-list();env<-new.env()
for(dataset in c('testdata','testdata2')) {
 utils::data(list=dataset,package='sdcMicro',envir=env);d<-env[[dataset]];f<-as.matrix(d[variables]);N<-nrow(d)
 scale<-apply(f,2,stats::sd);scale[scale==0]<-1;z<-sweep(f,2,scale,'/')
 original<-stats::coef(stats::lm(income~age+expend+savings,data=d));cutoff<-stats::median(d$income)
 for(k in c(5L,10L,20L))for(C in c(1,.8))for(method in c('sdcMicro_native','range','mdav')) {
  key<-paste(dataset,k,C,method,sep='-');clock<-proc.time()[3]
  row<-data.frame(dataset,N,k,confidence=C,method,status='execution_error',reason='',minimum_support=NA_real_,
   maximum_sensitive=NA_real_,matched_contract=FALSE,standardized_RMSE=NA_real_,variance_error=NA_real_,
   correlation_error=NA_real_,income_threshold_error=NA_real_,regression_scaled_error=NA_real_,
   mean_scaled_error=NA_real_,native_C1_equal=NA,elapsed=NA_real_)
  tryCatch({
   set.seed(740000L+k)
   if(method=='sdcMicro_native') {
    values<-sweep(as.matrix(sdcMicro::microaggregation(as.data.frame(z),aggr=k,method='mdav')$mx),2,scale,'*')
    public<-data.frame(.anon_id=paste0('r',1:N),sex=as.character(d$sex),as.data.frame(values))
    public<-public[sample.int(N),];rownames(public)<-NULL;public$.anon_id<-paste0('r',seq_len(N))
    bundle<-list(values=values,source=d[variables],scope='PRIVATE source-aligned native MDAV distortion only')
   } else {
    bundle<-anonymize(d,variables=variables,sensitive='sex',k=k,confidence=C,method=method,return_audit=TRUE)
    public<-extract_anon(bundle$release);values<-as.matrix(public[variables])[match(bundle$audit$subject_map$released_id,public$.anon_id),,drop=FALSE]
    values<-values[order(bundle$audit$subject_map$source_row),,drop=FALSE]
   }
   saveRDS(bundle,file.path(out,'private',paste0(key,'.rds')));saveRDS(public,file.path(out,'public',paste0(key,'.rds')))
   # Independent full numeric-value signature census, not producer groups.
   signature<-apply(public[variables],1,function(a)paste(format(a,digits=17,scientific=TRUE),collapse='|'))
   groups<-split(seq_len(N),signature);share<-vapply(groups,function(g)max(table(public$sex[g]))/length(g),numeric(1))
   row$minimum_support<-min(lengths(groups));row$maximum_sensitive<-max(share)
   row$matched_contract<-row$minimum_support>=k&&row$maximum_sensitive<=C+1e-12
   stopifnot(row$minimum_support>=k);if(method!='sdcMicro_native')stopifnot(row$matched_contract)
   row$standardized_RMSE<-sqrt(mean(sweep(values-f,2,scale,'/')^2))
   v<-as.matrix(public[variables]);row$variance_error<-mean(abs(apply(v,2,stats::var)/apply(f,2,stats::var)-1))
   row$correlation_error<-mean(abs(stats::cor(v)[upper.tri(stats::cor(v))]-stats::cor(f)[upper.tri(stats::cor(f))]))
   row$income_threshold_error<-abs(mean(public$income>=cutoff)-mean(d$income>=cutoff))
   fit<-stats::coef(stats::lm(income~age+expend+savings,data=public))
   coefficient_scale<-c(1,scale[c('age','expend','savings')])/scale['income']
   row$regression_scaled_error<-sqrt(mean(((fit-original)*coefficient_scale)^2))
   row$mean_scaled_error<-max(abs((colMeans(v)-colMeans(f))/scale))
   if(method=='mdav'&&C==1) {
    native<-sweep(as.matrix(sdcMicro::microaggregation(as.data.frame(z),aggr=k,method='mdav')$mx),2,scale,'*')
    row$native_C1_equal<-max(abs(sweep(native-values,2,scale,'/')))<1e-10
    stopifnot(row$native_C1_equal)
   }
   analyses[[key]]<-data.frame(dataset,k,confidence=C,method,term=names(original),original=unname(original),released=unname(fit))
   row$status<-'verified'
  },error=function(e){row$reason<<-conditionMessage(e)})
  row$elapsed<-unname(proc.time()[3]-clock);runs[[key]]<-row
  write.csv(do.call(rbind,runs),file.path(out,'runs.csv'),row.names=FALSE)
  if(length(analyses))write.csv(do.call(rbind,analyses),file.path(out,'regression-coefficients.csv'),row.names=FALSE)
  cat(key,row$status,'RMSE',round(row$standardized_RMSE,4),'C',round(row$maximum_sensitive,3),round(row$elapsed,1),'seconds',row$reason,'\n');flush.console()
 }
}
writeLines(capture.output(sessionInfo()),file.path(out,'session-info.txt'))
if(any(vapply(runs,function(r)r$status!='verified',logical(1))))stop('Retained failures; inspect before interpretation.')
