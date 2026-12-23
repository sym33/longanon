library(longanon)
expect_error <- function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
generate <- function(i) la_data(data.frame(id=rep(1:4,each=3),
  time=rep(1:3,4),value=rep(1:3,4)+i))
methods <- list(k2=function(x) anonymize_curves(x,2))
ests <- list(mean=function(d) c(estimate=mean(d$value),lower=mean(d$value)-.5,
                              upper=mean(d$value)+.5))
s <- study_methods(generate,methods,ests,truth=c(mean=0),repetitions=3,releases=2)
a <- s$summary[s$summary$method=="k2",]
stopifnot(a$datasets_attempted==3,a$draws_attempted==6,a$draws_estimated==6,
          a$bias==4,abs(a$rmse-sqrt(50/3))<1e-12,a$coverage==0,
          abs(a$bias_mcse-1/sqrt(3))<1e-12,
          a$mean_within_dataset_release_sd==0)
# Increasing release replicates does not create more independent Monte Carlo units.
s2 <- study_methods(generate,methods,ests,c(mean=0),3,5)
a2 <- s2$summary[s2$summary$method=="k2",]
stopifnot(a2$datasets_estimated==3,a2$draws_attempted==15,a2$bias_mcse==a$bias_mcse)
# Unavailable intervals are not counted as successful interval calibration.
sc <- study_methods(generate,methods,list(mean=function(d) mean(d$value)),c(mean=0),2)
stopifnot(all(is.na(sc$summary$coverage)),all(sc$summary$intervals_evaluated==0))
# Generator failure, method failure and malformed estimators retain denominators.
gen_error <- function(i) { if(i==2) stop("generator failed"); generate(i) }
sf <- study_methods(gen_error,list(good=methods$k2,bad=function(x) stop("method failed")),
                   ests,c(mean=0),3,2)
stopifnot(sf$summary$draws_failed[sf$summary$method=="good"]==2,
          sf$summary$draws_failed[sf$summary$method=="bad"]==6,
          sf$summary$datasets_attempted[sf$summary$method=="bad"]==3)
sm <- study_methods(generate,methods,list(mean=function(d) c(estimate=1,lower=2,upper=0)),
                    c(mean=0),2)
stopifnot(all(sm$summary$draws_estimated==0),all(sm$summary$draws_failed>0))
sw <- study_methods(generate,list(warn=function(x) {
  warning("review this fit"); anonymize_curves(x,2)
}),ests,c(mean=0),2)
stopifnot(sw$summary$draws_warned[sw$summary$method=="warn"]==2,
          any(grepl("review this fit",sw$runs$message)))
expect_error(study_methods(generate,list(original=methods$k2),ests,c(mean=0),2))
expect_error(study_methods(generate,methods,ests,c(wrong=0),2))
# Subject-level slope estimator has the known mean and sample uncertainty.
d <- data.frame(id=rep(1:3,each=3),time=rep(0:2,3),value=rep(c(1,2,3),each=3)*rep(0:2,3))
v <- subject_slope_estimate(d)
stopifnot(v[["estimate"]]==2, v[["lower"]]<2, v[["upper"]]>2)
expect_error(subject_slope_estimate(d[d$id==1,]))
expect_error(subject_slope_estimate(d,level=1))
cat("Nested study estimands, Monte Carlo units, interval and failure checks passed.\n")
expect_error(study_methods(generate,methods,ests,c(mean=1+1i),2))
warn_eval <- evaluate_release(generate(1),anonymize_curves(generate(1),2),
   list(mean=function(d) {warning("uncertain fit"); mean(d$value)}))
stopifnot(warn_eval$analyses$status=="warning",grepl("uncertain fit",warn_eval$analyses$message))
warn_benchmark <- benchmark_methods(generate(1),list(warn=function(x) {
  warning("method caution"); anonymize_curves(x,2)
}))
stopifnot(warn_benchmark$runs$status=="warning")

stopifnot(all(is.finite(subject_slope_estimate(d,level=1-.Machine$double.eps/2))))
# Repetition/method count cannot move outer cohorts when independent streams are requested.
random_gen <- function(i) {
  d <- generate(i)$data; d$value <- d$value+rnorm(nrow(d))
  la_data(d,"regular")
}
set.seed(619); prior <- .Random.seed
one <- study_methods(random_gen,methods,list(mean=function(d) mean(d$value)),c(mean=0),5,1,rng_seed=17)
stopifnot(identical(prior,.Random.seed))
two <- study_methods(random_gen,c(methods,list(extra=methods[[1]])),
                     list(mean=function(d) mean(d$value)),c(mean=0),5,3,rng_seed=17)
stopifnot(identical(one$estimates$estimate[one$estimates$method=="original"],
                    two$estimates$estimate[two$estimates$method=="original"]))
