library(longanon)
withr::with_seed(2026, { # Research demonstration only; never publish a real DP seed.
  d <- data.frame(id=rep(1:20,each=12),time=rep(1:12,20),
                  value=rep(sin((1:12)/2),20)+rnorm(240,sd=.2))
  x <- la_data(d,"regular")
  print(benchmark_methods(x,list(
    microaggregate=function(z) anonymize_curves(z,4),
    private_mean=function(z) dp_mean_curve(z,.5,1e-6,5,4,20,1:12)),
    analyses=list(mean=function(d) mean(d$value)))$runs)
  d <- data.frame(id=rep(1:12,each=3),time=rep(c(.2,2.2,5.2),12),
                  value=rep(c(1.2,2.2,3.2),12))
  x <- la_data(d,"irregular")
  print(evaluate_release(x,anonymize_sequences(x,3,1,1))$metrics)
  d$value <- rep(c("admission","therapy","discharge"),12)
  x <- la_data(d,"events")
  print(evaluate_release(x,anonymize_sequences(x,3,1))$metrics)
})
