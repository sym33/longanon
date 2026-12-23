library(longanon)
err<-function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
private<-function(n) getFromNamespace(n,"longanon")
h<-generalization_hierarchy(data.frame(child=c("A","B","*"),parent=c("*","*",NA)))
err(generalization_hierarchy(data.frame(child=c("A","B"),parent=c("B","A"))))
hs<-list(q=h)
# Independent exhaustive alignment recurrence: compare every edit path for
# every binary sequence up to length three, including either empty sequence.
words<-list(character())
for(n in 1:3) words<-c(words,lapply(seq_len(2^n),function(i) c("A","B")[1+as.integer(intToBits(i-1))[seq_len(n)]]))
oracle<-function(a,b) {
  if(!length(a)) return(length(b))
  if(!length(b)) return(length(a))
  min(oracle(a[-1],b)+1,oracle(a,b[-1])+1,
    oracle(a[-1],b[-1])+if(a[1]==b[1]) 0 else 2)
}
for(a in words) for(b in words) {
  fit<-private("align_hierarchy_sequences")(matrix(a,ncol=1),matrix(b,ncol=1),hs,1)
  stopifnot(abs(fit$cost-oracle(a,b))<1e-12)
}
# Complete six-person partition regression (terminal size used to be evaluated
# lazily after removing the anchor). Original gaps must not survive as positions.
d<-data.frame(id=rep(paste0("p",1:6),each=2),position=rep(c(10L,40L),6),q=rep(c("A","B"),6),sa="high")
x<-longitudinal_sequences(d,data.frame(id=paste0("p",1:8)),hs,"sa")
stopifnot(all(x$data$position %in% 1:2))
for(method in c("lda","agglomerative")) {
  r<-anonymize_sequence_clusters(x,2,method)
  stopifnot(nrow(r$subjects)==8,!any(r$subjects$id %in% x$subjects$id))
}
x6<-longitudinal_sequences(d,data.frame(id=paste0("p",1:6)),hs,"sa")
r<-anonymize_sequence_clusters(x6,2,"lda")
stopifnot(nrow(r$data)==12,nrow(r$subjects)==6)
# Known lattice optimum is zero on identical histories; finite search must not
# claim an optimum after exceeding its predeclared domain budget.
r<-anonymize_lattice_sequences(x6,2)
stopifnot(r$parameters$objective==0,r$verification$minimum_complete_qid_multiplicity==6)
err(anonymize_lattice_sequences(x6,2,max_nodes=1))
# Generalized knowledge oracle: AA, AB, BA. For L=1 only A and B occur;
# for L=2, AA and BB count repeated events, not the same event twice.
d2<-data.frame(id=rep(c("a","b","c"),each=2),position=rep(1:2,3),q=c("A","A","A","B","B","A"),sa=c("h","h","l","l","l","l"))
y<-longitudinal_sequences(d2,data.frame(id=c("a","b","c")),hs,"sa")
a<-audit_longitudinal_knowledge(y,k=2,L=1,confidence=1)
b<-audit_longitudinal_knowledge(y,k=2,L=2,confidence=1)
stopifnot(a$checked_patterns==2,a$passed,b$checked_patterns==5,!b$passed,b$violating_patterns==3)
# Two items within one event consume two units of knowledge.
z<-longitudinal_sequences(data.frame(id=c("a","b","c"),position=1L,q=c("A","A","B"),r=c("A","B","A")),
  data.frame(id=c("a","b","c")),list(q=h,r=h))
stopifnot(audit_longitudinal_knowledge(z,2,1,confidence=1)$checked_patterns==4,
 audit_longitudinal_knowledge(z,2,2,confidence=1)$checked_patterns==7)
for(mode in c("halt","fcla")) {
  r<-anonymize_hybrid_sequences(x6,2,L=2,targets="high",mode=mode)
  stopifnot(r$verification$passed,!r$parameters$original_algorithm_equivalence,nrow(r$subjects)==6)
}
# Serial model: deletions require counterfeit balancing; failures leave every
# private state field unchanged. No row-specific fake marker is publishable.
s<-serial_release_state(2,list(age=c(0,100)))
d<-data.frame(id=letters[1:4],sensitive=c("A","B","A","B"),age=c(20,21,40,41))
r1<-publish_serial_snapshot(s,d);r2<-publish_serial_snapshot(s,d[-2,])
stopifnot(r1$verification$m_unique,r2$verification$persistent_signatures,
 sum(r2$counterfeit_counts$count)==1,nrow(r2$data)==4,!any(c("id",".fake") %in% names(r2$data)))
before<-as.list.environment(s);bad<-d[-2,];bad$sensitive[1]<-"B"
err(publish_serial_snapshot(s,bad));stopifnot(identical(before,as.list.environment(s)))
err(publish_serial_snapshot(s,d)) # deleted identifiers cannot reappear
# Declared stationary model; no private filter/spectrum is attached to output.
set.seed(12)
x<-la_data(data.frame(id=rep(1:2,each=16),time=rep(0:15,2),value=rnorm(32)))
spectrum<-1/(1+.6^2-2*.6*cos(seq(0,pi,length.out=129)))
r<-anonymize_flip(x,spectrum,half_width=12,gain_tolerance=.1)
stopifnot(nrow(r$data)==32,all(is.finite(r$data$value)),!any(c("spectrum","coefficients","filter") %in% names(r)))
err(anonymize_flip(x,rep(1,129)))
# Exact log-rate sufficient-statistic fixture, including two zero-count people.
f<-analyse_event_rates(data.frame(id=1:4,count=c(0,4,0,8),exposure=2,group=c(0,0,1,1)))
stopifnot(abs(f["estimate"]-log(2))<1e-12,abs(f["se"]-sqrt(3/8))<1e-12)
if(requireNamespace("highs",quietly=TRUE)) {
  r<-anonymize_kmm(data.frame(id=letters[1:4],q=c(0,0,1,2)),"q",k=2)
  # Exhaustively enumerate the 3^4 assignments to the observed domain.
  assignments<-as.matrix(expand.grid(rep(list(0:2),4)))
  feasible<-apply(assignments,1,function(a) all(table(a)>=2))
  optimum<-min(rowSums(abs(sweep(assignments[feasible,,drop=FALSE],2,c(0,0,1,2),"-"))))
  stopifnot(abs(r$parameters$objective-optimum)<1e-12,r$verification$optimal)
}
