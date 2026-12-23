library(longanon)
err<-function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
h<-generalization_hierarchy(data.frame(child=c('A','B','*'),parent=c('*','*',NA)))
hs<-list(a=h,b=h)
# The original LM denominator is N, not N-1; this fixture distinguishes them.
f<-getFromNamespace('lda_ags','longanon')
a<-matrix(c('A','A'),nrow=1);b<-matrix(c('B','A'),nrow=1)
stopifnot(abs(f(a,b,hs,c(.5,.5))$cost-.5)<1e-12)
# Independent exhaustive edit paths under the source LM for small binary words.
oracle<-function(a,b) {
 if(!nrow(a)) return(nrow(b)*.5)
 if(!nrow(b)) return(nrow(a)*.5)
 min(oracle(a[-1,,drop=FALSE],b)+.5,oracle(a,b[-1,,drop=FALSE])+.5,
  oracle(a[-1,,drop=FALSE],b[-1,,drop=FALSE])+sum(a[1,]!=b[1,])*.5)
}
words<-list(matrix(character(),0,2),a,b,rbind(a,b),rbind(b,a),rbind(a,a))
for(a in words) for(b in words) stopifnot(abs(f(a,b,hs,c(.5,.5))$cost-oracle(a,b))<1e-12)
for(n in 2:12) for(k in 2:min(4,n)) {
 d<-data.frame(id=rep(seq_len(n),each=2),position=rep(1:2,n),a=rep(c('A','B'),n),b='A')
 # Include one originally empty patient; full-history k must cover it too.
 d<-d[d$id!=1,];x<-longitudinal_sequences(d,data.frame(id=seq_len(n)),hs)
 r<-anonymize_lda(x,k)
 stopifnot(nrow(r$subjects)==n,r$verification$includes_empty_histories,r$verification$minimum_complete_qid_multiplicity>=k)
}
# Temporal endpoint distinguishes A->B from B->A and keeps empty denominators.
x<-longitudinal_sequences(data.frame(id=c('1','1','2','2'),position=c(1L,2L,1L,2L),a=c('A','B','B','A'),b='A'),data.frame(id=c('1','2','3')),hs)
s<-progression_bounds(x,'a','A','B');stopifnot(s['definite']==1/3,s['possible']==1/3,s['empty_histories']==1)
x$data$a[1:2]<-'*';x$generalized<-TRUE
s<-progression_bounds(x,'a','A','B');stopifnot(s['definite']==0,s['possible']==1/3)
# Relative-time protection is invariant to independent absolute date offsets.
d<-data.frame(id=rep(letters[1:8],each=3),time=rep(c(.2,1.4,3.7),8),value=rep(c('A','B','A'),8))
roster<-data.frame(id=letters[1:8],sensitive=rep(c('s','t'),4))
e<-event_cohort(d,roster,time_width=1)
d$time<-d$time+rep(100*(1:8),each=3);e2<-event_cohort(d,roster,time_width=1)
set.seed(61);r1<-anonymize_tlkc(e,2,L=2,knowledge='relative')
set.seed(61);r2<-anonymize_tlkc(e2,2,L=2,knowledge='relative')
stopifnot(identical(r1$events,r2$events),r1$verification$passed,max(r1$events$time_upper)<=4,
 !any(c('origin_times','offsets') %in% names(r1)))
# Compare optimized mining against independent combn enumeration, including
# infrequent supersequences and repeated events.
enumerate<-getFromNamespace('enumerate_sequence_support','longanon')
sequences<-list(c(1L,2L,1L),c(1L,2L),c(1L,3L),integer())
all<-list()
for(i in seq_along(sequences)) {
 s<-sequences[[i]]
 for(len in seq_len(length(s))) for(index in combn(seq_along(s),len,simplify=FALSE)) {
  key<-paste(s[index],collapse=',');all[[key]]<-unique(c(all[[key]],i))
 }
}
mined<-enumerate(sequences,1000,min_support=2)
keys<-vapply(mined$patterns,paste,character(1),collapse=',')
stopifnot(setequal(keys,names(all)[lengths(all)>=2]))
bounded<-enumerate(sequences,1000,max_length=2)
stopifnot(all(lengths(bounded$patterns)<=2))
# Mathematically known summary fixture; observed windows cannot be hidden.
z<-trajectory_summary(data.frame(id=rep(1:2,each=3),time=rep(c(0,1,3),2),value=c(0,1,3,0,2,6)))
stopifnot(abs(z['slope_variance']-.5)<1e-12,abs(z['mean_auc']-6.75)<1e-12,z['mean_span']==3)
# Independent check of the published TLKC worked example, on already-relative
# tokens. Its Table 7 retains HO at time 4 with Poisoning confidence 2/3,
# contradicting the stated C=.5. Enforce the formal definition, not that output.
rows<-list(c('RE','HO','V','BT','V'),c('BT','V','RL'),c('HO','V','BT','RL'),
 c('RE','V','V','RL'),c('HO','V','RL'),c('V','BT','RL'),c('RE','BT','V','RL'),c('RE','V','BT','V'))
times<-list(c(1,4,5,7,8),c(7,8,9),c(4,5,7,9),c(1,6,8,9),c(4,8,9),c(6,7,9),c(1,7,8,9),c(1,6,7,8))
d<-do.call(rbind,lapply(1:8,function(i) data.frame(id=as.character(i),time=times[[i]],value=rows[[i]])))
e<-event_cohort(d,data.frame(id=as.character(1:8),sensitive=c('Cancer','Infection','Poisoning','Infection','Poisoning','Flu','Flu','Cancer')))
scan<-getFromNamespace('tlkc_scan','longanon')(e,2,2,.5,10000,'relative')
suppressed<-getFromNamespace('tlkc_suppression','longanon')(scan,.25,8,10000)
removed_rows<-scan$tokens %in% suppressed
paper_removed<-(e$events$event=='RE'&e$events$time_lower==1)|(e$events$event=='V'&e$events$time_lower==5)
paper<-e;paper$events<-paper$events[!paper_removed,]
paper_scan<-getFromNamespace('tlkc_scan','longanon')(paper,2,2,.5,10000,'relative')
stopifnot(any(paper_scan$bad))
ho<-unique(paper$events$id[paper$events$event=='HO'&paper$events$time_lower==4])
stopifnot(length(ho)==3,mean(paper$subjects$sensitive[match(ho,paper$subjects$id)]=='Poisoning')==2/3)
ours<-e;ours$events<-ours$events[!removed_rows,]
stopifnot(!any(getFromNamespace('tlkc_scan','longanon')(ours,2,2,.5,10000,'relative')$bad))
# Fast DP parity with the simple reference under the source loss definition,
# including already-generalized roots and uneven hierarchy cardinalities.
get_model<-getFromNamespace('lda_alignment_model','longanon')
reference<-getFromNamespace('align_hierarchy_sequences','longanon')
model_h<-lapply(hs,function(z) {z$loss<-lengths(z$descendants)/length(z$leaves);z})
words<-c(words,list(matrix(c('*','A'),nrow=1),rbind(c('A','*'),c('*','B'))))
for(a in words) for(b in words) {
 actual<-f(a,b,hs,c(.5,.5));expected<-reference(a,b,model_h,c(.5,.5))
 stopifnot(abs(actual$cost-expected$cost)<1e-12,identical(unname(actual$representation),unname(expected$representation)))
}
# Timed uncertainty: exact two-year boundary vs completely unknown time node.
timed<-longitudinal_sequences(data.frame(id=c('1','1'),position=1:2,a=c('A','B'),b=c('A','B')),data.frame(id='1'),hs)
bound<-data.frame(code=c('A','B'),lower=c(0,2),upper=c(0,2))
z<-progression_bounds(timed,'a','A','B',time='b',max_gap=2,time_bounds=bound)
stopifnot(z['definite']==1,z['possible']==1)
timed$data$b<-'*';timed$generalized<-TRUE
z<-progression_bounds(timed,'a','A','B',time='b',max_gap=1,time_bounds=bound)
stopifnot(z['definite']==0,z['possible']==1)
cat('Three-core: paper LM, exhaustive alignment, published TLKC example countercheck, temporal bounds and complete rosters passed.\n')
