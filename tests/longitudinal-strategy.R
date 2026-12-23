library(longanon)
err<-function(e) stopifnot(tryCatch({force(e);FALSE},error=function(e) TRUE))
stopifnot(nrow(longitudinal_methods())==10L, length(unique(longitudinal_methods()$principle))==10L,
  sum(longitudinal_methods()$role=="core")==3L,nrow(longitudinal_metrics())==7L)
make<-function(prefix,offset=0,type="regular") {
 d<-data.frame(id=rep(paste0(prefix,1:4),each=4),time=rep(0:3,4),value=rep(1:4,each=4)+rep(0:3,4)+offset)
 if(type=="events") d$value<-ifelse(d$value%%2==0,"A","B")
 la_data(d,type)
}
x<-make("m");a<-make("a",.3);b<-make("b",.6)
release<-getFromNamespace("release","longanon")
r<-release(x$data,"regular","test",list(scope="unprotected test fixture"),list())
z<-audit_longitudinal_membership(x,b,a,r,knowledge=4)
stopifnot(abs(z$calibration_fpr-.05)<1e-12,z$tpr==1,z$auc==1,
 all(c("member","test_nonmember","auxiliary") %in% z$scores$role))
err(audit_longitudinal_membership(x,x,a,r));err(audit_longitudinal_membership(x,b,a,r,fpr=1))
# Exact independent order-preserving oracle via all subsequences, allowing query
# deletions and free target skips. This checks the actual distance algorithm.
f<-getFromNamespace("la_history_distance","longanon")
setup<-list(type="events",time="absolute",value_scale=1,time_scale=1)
q<-data.frame(time=c(0,2),value=c("A","B"));t<-data.frame(time=c(0,1,2),value=c("A","C","B"))
stopifnot(f(q,t,setup)==0, f(q,t[FALSE,],setup)==1)
# Exhaustive matching/deletion paths (not another dynamic program).
oracle<-function(q,t) {
 if(!nrow(q)) return(0)
 min(1+oracle(q[-1,,drop=FALSE],t),
   if(nrow(t)) min(vapply(seq_len(nrow(t)),function(j) {
     cost<-((q$value[1]!=t$value[j])+min(1,abs(q$time[1]-t$time[j])))/2
     cost+oracle(q[-1,,drop=FALSE],t[seq_len(nrow(t))>j,,drop=FALSE])
   },numeric(1))) else Inf)
}
for(v in list(t,t[3:1,],t[1,,drop=FALSE],t[FALSE,])) stopifnot(abs(f(q,v,setup)-oracle(q,v)/nrow(q))<1e-12)
# Relative-time matching must ignore patient-constant offsets, but not gaps.
setup$time<-"relative";t$time<-t$time+90
stopifnot(f(q,t,setup)==0);t$time[3]<-t$time[3]+2;stopifnot(f(q,t,setup)>0)
# With exact known prefixes, an unprotected release improves next-value inference.
y<-audit_longitudinal_attribute(x,a,r,knowledge=2)
stopifnot(y$assisted_loss==0,y$baseline_loss>0,y$improvement>0,y$eligible_queries==4)
short<-x;short$type<-"irregular";short$data<-short$data[short$data$id!="m1"|short$data$time<2,]
y<-audit_longitudinal_attribute(short,a,r,knowledge=2)
stopifnot(y$total_queries==4,y$excluded_queries==1)
# Categorical inference and irregular timing use the same declared geometry.
e<-make("m",type="events");ae<-make("a",type="events");be<-make("b",type="events")
er<-release(e$data,"events","test",list(scope="unprotected test fixture"),list())
stopifnot(audit_longitudinal_attribute(e,ae,er)$metric=="misclassification_rate")
stopifnot(abs(audit_longitudinal_membership(e,be,ae,er)$fpr-.05)<1e-12)
xi<-x;xi$type<-"irregular";xi$data$time<-xi$data$time+rep(c(0,.1,.4,.8),4)
ri<-release(xi$data,"irregular","test",list(scope="unprotected test fixture"),list())
ai<-a;ai$type<-"irregular";ai$data$time<-ai$data$time+rep(c(0,.2,.5,.9),4)
bi<-b;bi$type<-"irregular";bi$data$time<-bi$data$time+rep(c(0,.3,.6,1),4)
stopifnot(is.finite(audit_longitudinal_membership(xi,bi,ai,ri)$tpr),
 is.finite(audit_longitudinal_attribute(xi,ai,ri)$assisted_loss))
v<-evaluate_longitudinal(xi,ri)
stopifnot(all(v$metrics$difference[is.finite(v$metrics$difference)]==0),
  grepl("no_common_grid_acf",v$modules$status[1]))
v<-evaluate_longitudinal(x,r)
stopifnot(all(v$metrics$difference[is.finite(v$metrics$difference)]==0),nrow(v$modules)==4,
 "trajectory:slope_variance" %in% v$metrics$metric)
# Every visit is 8-anonymous, yet every full trajectory is unique. This is a
# logical counterexample to composing row-level k across visits, not a population
# membership experiment. No synthetic negative population is manufactured.
bits<-t(vapply(0:15,function(i) as.integer(intToBits(i))[1:4],integer(4)))
stopifnot(all(apply(bits,2,function(v) min(table(v)))==8),anyDuplicated(as.data.frame(bits))==0)
cat("Ten-method registry, independent distance oracle, calibrated ties, independent-role rejection, next-visit inference, irregular utility and row/full-history counterexample passed.\n")

# Timeline truncation preserves the emitted roster even when all events vanish.
ex<-la_data(data.frame(id=paste0("e",1:4),time=0,value="A"),"events")
shift<-shift_timelines(ex,width=1,window=c(0,3))
ue<-evaluate_longitudinal(ex,shift)
stopifnot(ue$metrics$released[ue$metrics$metric=="subjects"]==4,
 ue$metrics$released[ue$metrics$metric=="mean_sequence_length"]==0)
