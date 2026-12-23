# Executable synthetic contract demonstration for every selected construction.
# Run after installing longanon >=0.8.0. No privacy/utility ranking is implied.
library(longanon)
withr::with_seed(18112026, {
  n<-12;grid<-0:15
  x<-la_data(data.frame(id=rep(1:n,each=16),time=rep(grid,n),value=as.vector(t(matrix(rnorm(n*16),n)))))
  h<-generalization_hierarchy(data.frame(child=c("A","B","*"),parent=c("*","*",NA)))
  seqs<-longitudinal_sequences(data.frame(id=rep(1:n,each=2),position=rep(1:2,n),a=rep(c("A","B"),n),b="A"),data.frame(id=1:n),list(a=h,b=h))
  e<-la_data(data.frame(id=rep(1:n,each=3),time=rep(c(0,3,6),n),value=rep(c("A","B","A"),n)),"events")
  ec<-event_cohort(e$data,data.frame(id=1:n,sensitive=rep(c("s","t"),6)))
  # Includes genuinely patient-specific observation times for functional DP.
  ir<-x;ir$type<-"irregular";ir$data$time<-ir$data$time+rep(seq(0,.2,length.out=n),each=16)
  spec<-functional_spec(c(0,15.2),n_basis=6)
  st<-serial_release_state(2,list(age=c(0,100)))
  result<-list(
   T01=anonymize_trajectories(x,2,"sts"),
   T02=anonymize_lda(seqs,2),
   T03=anonymize_tlkc(ec,2,L=2,confidence=.8,knowledge="relative"),
   T04=anonymize_kmm(data.frame(id=rep(1:4,each=2),q=rep(c(0,1),4)),"q",k=2),
   T05=mondrian_patients(matrix(x$data$value,nrow=n,byrow=TRUE),2),
   T06=shift_timelines(e,width=1,window=c(0,6)),
   T07=anonymize_flip(x,1/(1+.7^2-1.4*cos(seq(0,pi,length.out=129))),half_width=40),
   T08=publish_serial_snapshot(st,data.frame(id=1:4,sensitive=c("s","t","s","t"),age=c(20,21,40,41))),
   T09=dp_functional_mean(ir,spec,grid=seq(.2,15,length.out=16),epsilon=.5,delta=1e-6,bound=10,public_n=n),
   T10=rr_event_states(event_states(e,0:6),epsilon=2,categories=c("A","B","none"),grid=0:6,public_n=n))
  stopifnot(length(result)==10,names(result)==longitudinal_methods()$id,
   result$T09$output_unit=="aggregate",result$T03$verification$passed)
  # A second serial publication exercises state persistence, not only construction.
  result$T08_second<-publish_serial_snapshot(st,data.frame(id=1:4,sensitive=c("s","t","s","t"),age=c(21,22,41,42)))
  cat("All ten selected methods executed; second serial release also completed.\n")
})
