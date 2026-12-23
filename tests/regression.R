library(longanon)
expect_error <- function(expr) {
  failed <- tryCatch({ force(expr); FALSE },error=function(e) TRUE)
  stopifnot(failed)
}
regular <- function(n=12L,tt=8L) la_data(data.frame(
  id=rep(seq_len(n),each=tt),time=rep(seq_len(tt),n),
  value=as.vector(t(outer(seq_len(n),seq_len(tt),function(i,t) i+sin(t))))),"regular")
x <- regular()
expect_error(la_data(data.frame(id=1,time=NA_real_,value=1)))
expect_error(la_data(data.frame(id=1,time=1,value=1)))
expect_error(la_data(data.frame(id=c(1,1),time=c(1,1),value=c(1,2)),"irregular"))
expect_error(la_data(data.frame(id=c(1,1,1),time=c(1,2,4),value=1:3)))
expect_error(anonymize_curves(x,k=1))
expect_error(anonymize_curves(x,k=13))
# Group sizes, absence of IDs and first-moment preservation over many remainders.
for(n in 2:25) for(k in 2:n) {
  a <- regular(n)
  z <- anonymize_curves(a,k)
  stopifnot(!any(z$data$id %in% a$data$id),
            nrow(z$data)==nrow(a$data),
            abs(mean(z$data$value)-mean(a$data$value))<1e-10)
  sig <- vapply(split(z$data$value,z$data$id),paste,character(1),collapse=",")
  stopifnot(all(table(sig)>=k))
}
z <- anonymize_curves(x,3)
e <- evaluate_release(x,z,list(mean=function(d) mean(d$value),bad=function(d) stop("bad")))
stopifnot(e$metrics$difference[e$metrics$metric=="mean_curve_rmse"]<1e-10,
          e$analyses$status[2]=="error")
# Exact identity metrics, including transitions and numerical ambiguity in labels.
a <- data.frame(id=rep(1:6,each=3),time=rep(c(.1,2.1,4.1),6),
                value=rep(c("A|B","C","D"),6))
ev <- la_data(a,"events")
z <- anonymize_sequences(ev,2,1)
e <- evaluate_release(ev,z)
stopifnot(all(e$metrics$difference[e$metrics$metric %in%
  c("event_frequency_TV","transition_frequency_TV")]==0))
expect_error(anonymize_sequences(ev,2,10))
expect_error(anonymize_sequences(ev,2,1,event_map=c(A="X")))
# Suppression does not retain identifiers or unsupported signatures.
a$value[1] <- "unique"
ev2 <- la_data(a,"events"); z2 <- anonymize_sequences(ev2,2,1)
stopifnot(length(unique(ev2$data$id))-length(unique(z2$data$id))==1L,length(unique(z2$data$id))==5L)
empty <- anonymize_sequences(ev,7,1)
stopifnot(nrow(empty$data)==0L,all(c("id","time","value") %in% names(empty$data)))
stopifnot(any(evaluate_release(ev,empty)$metrics$status=="undefined"))
# Irregular binning, continuous statistics and user analyses.
a$value <- rep(c(1.1,2.2,3.3),6)
ir <- la_data(a,"irregular")
iz <- anonymize_sequences(ir,2,1,1)
ie <- evaluate_release(ir,iz,list(slope=function(d) unname(coef(lm(value~time,d))[2])))
stopifnot(ie$analyses$status=="ok",is.finite(ie$metrics$released[ie$metrics$metric=="mean_subject_area"]))
# DP parameters, fixed basis, no private diagnostics.
expect_error(dp_mean_curve(x,1,1e-6,10,2,12,1:8))
expect_error(dp_mean_curve(x,.5,1e-6,10,2,11,1:8))
expect_error(dp_mean_curve(x,.5,1e-6,10,20,12,1:8))
set.seed(341)
dp <- dp_mean_curve(x,.5,1e-6,10,2,12,1:8)
stopifnot(nrow(dp$data)==8L,length(unique(dp$data$id))==1L,
          identical(sort(names(dp$parameters)),sort(c("bound","components","public_n","grid","sigma"))))
# Empirical Gaussian mean/variance test in one component, compared with known clipped target.
mu <- mean(pmin(rowMeans(matrix(x$data$value,ncol=8,byrow=TRUE))*sqrt(8),10))
set.seed(19)
draws <- replicate(600,mean(dp_mean_curve(x,.5,1e-6,10,1,12,1:8)$data$value)*sqrt(8))
sigma <- dp$parameters$sigma
stopifnot(abs(mean(draws)-mu)<5*sigma/sqrt(600),
          abs(stats::sd(draws)/sigma-1)<.15)
# Missing/undefined metrics remain explicit, and failures do not abort a benchmark.
constant <- regular(); constant$data$value[] <- 1
ce <- evaluate_release(constant,anonymize_curves(constant,2))
stopifnot(ce$metrics$status[ce$metrics$metric=="normalised_spectrum_L1"]=="undefined")
bm <- benchmark_methods(x,list(ok=function(z) anonymize_curves(z,2),
                              fail=function(z) stop("intentional")),2)
stopifnot(nrow(bm$runs)==4L,sum(bm$runs$status=="error")==2L)
cat("All regression and stochastic mechanism checks passed.\n")
# Irregular interpolation: exact linear target, no extrapolation or hidden gap filling.
idat <- la_data(data.frame(id=rep(1:4,each=3),time=rep(c(0,2,5),4),
                           value=rep(c(0,4,10),4)),"irregular")
grid <- 0:5
ix <- interpolate_curves(idat,grid,max_gap=3)
stopifnot(all(ix$data$value==rep(2*grid,4)))
expect_error(interpolate_curves(idat,-1:5))
expect_error(interpolate_curves(idat,0:5,max_gap=2))
expect_error(interpolate_curves(idat,c(0,1,3)))
idp <- dp_irregular_mean(idat,grid,3,.5,1e-6,20,2,4)
stopifnot(idp$type=="regular",nrow(idp$data)==6L)
# Prefix matching preserves order and counts subjects rather than observations.
ev <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),
                         value=rep(c("A","B","C"),6)),"events")
er <- anonymize_sequences(ev,2,1)
a <- audit_subsequence(ev,er,2,time_tolerance=.5)
stopifnot(all(a$candidates==6),all(a$reciprocal_ambiguity==1/6))
a <- audit_subsequence(ev,er,2,time_tolerance=0)
stopifnot(all(a$candidates==0),all(is.na(a$reciprocal_ambiguity)))
expect_error(audit_subsequence(x,dp))
# Numerical labels cannot collide through textual separators in signature encoding.
tricky <- data.frame(id=rep(1:4,each=2),time=rep(1:2,4),
                    value=c("a,b","c","a,b","c","a","b,c","a","b,c"))
tr <- anonymize_sequences(la_data(tricky,"events"),2,.1)
stopifnot(length(unique(tr$data$id))==4)
cat("Interpolation and temporal attack checks passed.\n")
# Public entry points reject malformed or mutated release objects.
bad <- anonymize_curves(x,2)
bad$data$value[1] <- NA_real_
expect_error(evaluate_release(x,bad))
expect_error(audit_subsequence(x,bad))
sig <- audit_signatures(anonymize_curves(x,3))
stopifnot(sig$minimum_multiplicity>=3,sig$subjects==12)
stopifnot(is.na(audit_signatures(empty)$minimum_multiplicity))
expect_error(audit_signatures(dp))
cat("Release validation and independent signature audit passed.\n")
# Rolling forecasts never use a future outcome in the predictor fit.
linear <- la_data(data.frame(id=rep(1:3,each=8),time=rep(1:8,3),value=rep(1:8,3)))
stopifnot(forecast_rmse(linear,3)<1e-12)
constant <- linear; constant$data$value[] <- 2
stopifnot(forecast_rmse(constant,3)==0)
expect_error(forecast_rmse(linear,8))
agg_eval <- evaluate_release(x,dp)
stopifnot(agg_eval$metrics$status[agg_eval$metrics$metric=="measurement_KS"]==
          "not_comparable_aggregate")
cat("Forecast leakage and aggregate-comparability checks passed.\n")
ir <- anonymize_irregular_curves(idat,grid,k=2,max_gap=3)
stopifnot(ir$type=="irregular",audit_signatures(ir)$minimum_multiplicity>=2)
stopifnot(all(evaluate_release(idat,ir)$metrics$status %in% c("ok","undefined")))
# Callback failures never look like successful inference preservation.
e <- evaluate_release(linear,anonymize_curves(linear,2),
                      list(AR1=function(d) forecast_rmse(d,3)))
stopifnot(e$analyses$status=="ok",abs(e$analyses$difference)<1e-12)
# Counterexamples: equal marginals do not imply preserved sequence structure.
ev_rev <- er
for(i in unique(ev_rev$data$id)) {
  pos <- which(ev_rev$data$id==i)
  ev_rev$data$value[pos] <- rev(ev_rev$data$value[pos])
}
reversal <- evaluate_release(ev,ev_rev)$metrics
stopifnot(reversal$released[reversal$metric=="event_frequency_TV"]==0,
          reversal$released[reversal$metric=="transition_frequency_TV"]==1)
# A pure absolute-time shift must be visible even with unchanged gap distribution.
shifted <- anonymize_sequences(idat,2,.1,1)
shifted$data$time <- shifted$data$time+100
se <- evaluate_release(idat,shifted)$metrics
stopifnot(se$released[se$metric=="observation_time_KS"]==1)
cat("Temporal counterexample checks passed.\n")
# State encoding and categorical randomised-response composition.
raw <- la_data(data.frame(id=c(1,1),time=c(1,4),value=c("ill","well")),"events")
states <- event_states(raw,0:5,"none")
stopifnot(identical(states$data$value,c("none","ill","ill","ill","well","well")))
rrx <- la_data(data.frame(id=1:4000,time=1,value="A"),"events")
set.seed(771)
rr <- rr_event_states(rrx,log(3),c("A","B"),1,4000)
p <- mean(rr$data$value=="A")
stopifnot(abs(p-.75)<5*sqrt(.75*.25/4000),nrow(rr$data)==4000,
          rr$parameters$per_slot_epsilon==log(3))
expect_error(rr_event_states(rrx,1,c("B","C"),1,4000))
expect_error(rr_event_states(rrx,1,c("A","B"),1:2,4000))
expect_error(rr_event_states(rrx,100,c("A","B"),1,4000))
cat("Categorical state encoding and randomised-response distribution passed.\n")
# Representation mismatch is explicit rather than silently comparing raw events
# with a state-process release.
encoded <- event_states(raw,0:5,"none")
randomised <- rr_event_states(encoded,2,c("none","ill","well"),0:5,1)
expect_error(evaluate_release(raw,randomised))
stopifnot(nrow(evaluate_release(encoded,randomised)$metrics)>0)
expect_error(la_data(data.frame(id=rep(1:2,each=2),time=rep(1:2,2),value=1:4),id=c("id","time")))
expect_error(la_data(data.frame(id=c(NaN,NaN),time=1:2,value=1:2)))
# Unit changes preserve microaggregation grouping even where squared distances
# would otherwise overflow or underflow.
set.seed(78)
x <- regular()
x$data$value <- x$data$value+rnorm(nrow(x$data),sd=.2)
r <- anonymize_curves(x,3)
for(scale in c(1e-200,1e200)) {
  scaled <- x; scaled$data$value <- scaled$data$value*scale
  transformed <- anonymize_curves(scaled,3)
  stopifnot(max(abs(transformed$data$value/scale-r$data$value))<1e-12)
}
mutated <- x; mutated$type <- NULL
expect_error(anonymize_curves(mutated,3))
mutated <- r; mutated$method <- NULL
expect_error(audit_signatures(mutated))
# Tiny valid delta must not overflow the logarithm during calibration.
set.seed(81)
tiny_delta <- dp_mean_curve(x,.5,1e-320,10,2,12,1:8)
stopifnot(is.finite(tiny_delta$parameters$sigma),all(is.finite(tiny_delta$data$value)))
# Equivalent numeric grids need not have identical integer/double storage types.
as_double <- r; as_double$data$time <- as.numeric(as_double$data$time)
stopifnot(nrow(evaluate_release(x,as_double)$metrics)>0)
cat("Numerical-scale and data-contract checks passed.\n")
# Time microaggregation handles distinct visit/event schedules without dropping
# common paths or merging event multiplicity through time bins.
events <- la_data(data.frame(id=rep(1:12,each=3),
  time=rep(c(0,2,4),12)+rep((1:12)/20,each=3),
  value=rep(c("enrolled","recur","recur"),12)),"events")
r <- anonymize_event_times(events,3)
stopifnot(nrow(r$data)==nrow(events$data),audit_signatures(r)$minimum_multiplicity>=3,
          abs(mean(r$data$time)-mean(events$data$time))<1e-12,
          sum(r$data$value=="recur")==sum(events$data$value=="recur"))
rare <- events; rare$data$value[1] <- "rare"
r <- anonymize_event_times(rare,3)
stopifnot(length(unique(rare$data$id))-length(unique(r$data$id))==1,audit_signatures(r)$minimum_multiplicity>=3)
stopifnot(nrow(anonymize_event_times(events,13)$data)==0)
one <- la_data(data.frame(id=1:8,time=1:8,value="enrolled"),"events")
stopifnot(audit_signatures(anonymize_event_times(one,3))$minimum_multiplicity>=3)
cat("Stratified event-time microaggregation invariants passed.\n")
expect_error(la_data(data.frame(id=c(1,1),time=1:2,value=c(1+1i,2+1i))))
expect_error(la_data(data.frame(id=c(1,1),time=c(1+1i,2+1i),value=1:2)))

expect_error(dp_mean_curve(x,.5,1e-6,10,2,12,2:9))
# Matched marginal distributions can hide a loss of regular temporal dependence.
wave <- rep(rep(c(-1,1),each=6),6)
periodic <- la_data(data.frame(id=rep(1:12,each=72),time=rep(1:72,12),value=rep(wave,12)))
shuffled <- anonymize_curves(periodic,3)
set.seed(992)
for(id in unique(shuffled$data$id)) {
  rows <- which(shuffled$data$id==id)
  shuffled$data$value[rows] <- sample(shuffled$data$value[rows])
}
structure_loss <- evaluate_release(periodic,shuffled)$metrics
stopifnot(structure_loss$released[structure_loss$metric=="measurement_KS"]==0,
          structure_loss$difference[structure_loss$metric=="mean_lag1_correlation"] < -0.4,
          structure_loss$released[structure_loss$metric=="normalised_spectrum_L1"]>1)
# Spectral shape is invariant to uniform amplitude changes, unlike marginals.
doubled <- anonymize_curves(periodic,3); doubled$data$value <- doubled$data$value*2
amplitude <- evaluate_release(periodic,doubled)$metrics
stopifnot(amplitude$released[amplitude$metric=="normalised_spectrum_L1"]<1e-12,
          amplitude$released[amplitude$metric=="measurement_KS"]>0)
cat("Spectral weighting and temporal-structure counterexamples passed.\n")

# Release aliases must not preserve a publicly known sorted source roster.
ordered <- la_data(data.frame(id=rep(sprintf("source%02d",1:20),each=2),
  time=rep(c(.1,1.1),20),value=rep(rep(letters[1:10],each=2),each=2)),"events")
set.seed(919)
permuted <- anonymize_sequences(ordered,2,time_width=1)
values <- vapply(split(permuted$data,permuted$data$id),function(z) z$value[1],character(1))
# Check numerical alias order, not lexicographic r1,r10,... ordering.
values <- values[paste0("r",1:20)]
stopifnot(!identical(unname(values),rep(letters[1:10],each=2)),
  identical(sort(unname(values)),sort(rep(letters[1:10],each=2))))
