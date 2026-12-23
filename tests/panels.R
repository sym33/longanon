library(longanon)
expect_error <- function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
make_panel <- function(n=12L,tt=8L) {
  d <- data.frame(id=rep(seq_len(n),each=tt),time=rep(seq_len(tt),n),
    a=rep(seq_len(tt),n)+rep(seq_len(n),each=tt),b=rep(seq_len(tt)^2,n)-rep(seq_len(n),each=tt))
  la_panel(d,c("a","b"))
}
x <- make_panel()
expect_error(la_panel(x$data,"a"))
expect_error(la_panel(x$data,c("a","time")))
expect_error(la_panel(x$data,c("a","b"),id=c("id","time")))
bad <- x$data; bad$b[1] <- NA_real_; expect_error(la_panel(bad,c("a","b")))
bad <- x$data; bad$b <- cbind(bad$b,bad$b); expect_error(la_panel(bad,c("a","b")))
expect_error(anonymize_panel(x,1)); expect_error(anonymize_panel(x,13))
expect_error(anonymize_panel(x,3,scales=c(a=1,b=0)))
for(n in 2:14) for(k in 2:n) {
  z <- make_panel(n,4); r <- anonymize_panel(z,k)
  stopifnot(audit_panel_signatures(r)$minimum_multiplicity>=k,
    nrow(r$data)==nrow(z$data),!any(r$data$id %in% z$data$id),
    max(abs(colMeans(r$data[c("a","b")])-colMeans(z$data[c("a","b")])))<1e-12)
}
# Marginal k=2 does not imply joint k=2.
d <- data.frame(id=rep(1:4,each=2),time=rep(1:2,4),
                a=rep(c(0,0,1,1),each=2),b=rep(c(0,1,0,1),each=2))
y <- la_panel(d,c("a","b")); r <- anonymize_panel(y,2)
r$data <- y$data # Deliberately forge marginal pairing to test the independent auditor.
a_signatures <- vapply(split(r$data$a,r$data$id),paste,character(1),collapse=",")
b_signatures <- vapply(split(r$data$b,r$data$id),paste,character(1),collapse=",")
stopifnot(all(table(a_signatures)==2),all(table(b_signatures)==2),
          audit_panel_signatures(r)$minimum_multiplicity==1L)
# Lag convention: b(t+1) follows a(t), with exact dependence at lag +1.
set.seed(863)
n <- 30; tt <- 16
m <- matrix(rnorm(n*(tt+1)),nrow=n)
d <- data.frame(id=rep(1:n,each=tt),time=rep(1:tt,n),
 a=as.vector(t(m[,2:(tt+1)])),b=as.vector(t(m[,1:tt])))
x <- la_panel(d,c("a","b")); r <- anonymize_panel(x,3)
r$data <- x$data # Unprotected identity control, not an anonymisation guarantee.
e <- evaluate_panel(x,r,lags=c(-1,0,1))
stopifnot(abs(e$cross_correlations$original[e$cross_correlations$lag==1]-1)<1e-12,
          all(abs(e$cross_correlations$difference)<1e-12))
# Rotate b among subjects; every per-channel trajectory remains in its ensemble.
mb <- matrix(r$data$b,nrow=n,byrow=TRUE)
r$data$b <- as.vector(t(mb[c(2:n,1),,drop=FALSE]))
e <- evaluate_panel(x,r,lags=1)
stopifnot(e$cross_correlations$difference < -.7,
          all(e$channel_metrics$released[e$channel_metrics$metric=="measurement_KS"]==0))
expect_error(evaluate_panel(x,r,lags=tt))
constant <- x; constant$data$a[] <- 1
ce <- evaluate_panel(constant,anonymize_panel(constant,3))
stopifnot(ce$cross_correlations$status=="undefined",ce$cross_correlations$original_valid_subjects==0)
# Joint clipping has an analytic target different from separate per-channel clipping.
toy <- la_panel(data.frame(id=rep(1:40,each=2),time=rep(1:2,40),a=2,b=4),c("a","b"))
set.seed(1231)
draws <- replicate(500,{
  z <- dp_mean_panel(toy,.5,1e-6,1,1,40,1:2,scales=c(a=1,b=2))
  c(a=mean(z$data$a),b=mean(z$data$b))
})
z <- dp_mean_panel(toy,.5,1e-6,1,1,40,1:2,scales=c(a=1,b=2))
sigma <- z$parameters$sigma
stopifnot(abs(mean(draws[1,])-.5)<5*sigma/sqrt(2*500),
          abs(mean(draws[2,])-1)<5*2*sigma/sqrt(2*500),
          abs(sd(draws[1,])/(sigma/sqrt(2))-1)<.15,
          abs(cor(draws[1,],draws[2,]))<.2)
expect_error(dp_mean_panel(toy,.5,1e-6,1,1,5,1:2))
expect_error(dp_mean_panel(toy,1,1e-6,1,1,40,1:2))
expect_error(dp_mean_panel(toy,.5,1e-6,1,1,40,2:3))
expect_error(audit_panel_signatures(z))
agg <- evaluate_panel(toy,z)
stopifnot(agg$aggregate,all(agg$cross_correlations$status=="not_comparable_aggregate"))
bench <- benchmark_methods(x,list(k3=function(z) anonymize_panel(z,3)),lags=c(0,1))
stopifnot(nrow(bench$cross_correlations)==2,nrow(bench$metrics)>0)
study <- study_methods(function(i) toy,list(k2=function(z) anonymize_panel(z,2)),
  list(mean=function(d) mean(d$a)),truth=c(mean=2),repetitions=3)
stopifnot(all(study$summary$bias==0),all(study$runs$subjects==40))
cat("Joint panel contracts, k signatures, lagged dependence and DP mechanism checks passed.\n")

# Invalid audit settings fail before executing a release method.
calls <- 0L
method <- function(z) { calls <<- calls+1L; anonymize_panel(z,3) }
expect_error(benchmark_methods(x,list(method=method),lags=1000))
expect_error(benchmark_methods(x,list(method=method),analyses=list(not_a_function=1)))
stopifnot(calls==0L)
one <- anonymize_panel(x,3,scales=c(a=1,b=100))
two <- anonymize_panel(x,3,scales=c(b=100,a=1))
stopifnot(identical(one$data,two$data))
