args<-commandArgs(TRUE)
if(length(args)!=4L||args[4]!='yes')stop('Use TRUTH_RDS OPENDP_MODULE_PATH NEW_OUTPUT allow-contrib=yes (literal yes).')
library(longanon)
if(file.exists(args[3]))stop('Output must be new.')
dir.create(args[3],recursive=TRUE);truth<-readRDS(args[1])
for(Q in c(4L,8L)) {
 scores<-truth$indicators[,seq_len(Q),drop=FALSE];N<-nrow(scores)
 jobs<-lapply(seq_len(Q),function(j)list(sum=sum(scores[,j]),diameter=1,public_n=N,epsilon=1/Q))
 raw<-getFromNamespace('la_opendp_integer','longanon')(jobs,1,Sys.which('python3'),args[2],TRUE)
 r<-list(kind='dp_customer_counts',queries=colnames(scores),public_n=N,
   value=raw$queries$value/N,radius=(raw$queries$scale*log(2*Q/.05)+1)/N,
   contract=raw,scope='Alternative whole-account replacement epsilon=1 result; basic composition; public N; 95% simultaneous mechanism error, no population confidence or universal security certification.')
 saveRDS(r,file.path(args[3],paste0('dp',Q,'.rds')))
}
