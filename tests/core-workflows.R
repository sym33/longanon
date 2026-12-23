library(longanon)
source(system.file("workflows","core.R",package="longanon"))

# The example runner is research infrastructure: protect the caller's RNG,
# preserve evidence, and reproduce paired summaries from independent cohorts.
out1 <- tempfile("cases-one-"); out2 <- tempfile("cases-two-")
set.seed(711)
before_kind <- RNGkind(); before_seed <- .Random.seed
caller_plots <- tempfile(c("other-", "caller-"), fileext = ".pdf")
grDevices::pdf(caller_plots[1L])
other_device <- grDevices::dev.cur()
grDevices::pdf(caller_plots[2L])
caller_device <- grDevices::dev.cur()
graphics::par(mfrow = c(1, 2), mar = c(2, 3, 4, 1))
before_par <- graphics::par(c("mfrow", "mar"))
before_devices <- grDevices::dev.list()
before_dir <- getwd()
a <- run_core_cases(out1,repetitions=2,seed=1234,n=16)
stopifnot(identical(grDevices::dev.cur(), caller_device),
          identical(grDevices::dev.list(), before_devices),
          identical(graphics::par(c("mfrow", "mar")), before_par),
          identical(getwd(), before_dir))
grDevices::dev.off(caller_device)
grDevices::dev.off(other_device)
unlink(caller_plots)
stopifnot(identical(RNGkind(),before_kind),identical(.Random.seed,before_seed),
  all(a$runs$status=="ok"),all(a$paired$paired==2),
  all(a$summary$estimated==2),all(is.finite(a$summary$mean)))
b <- run_core_cases(out2,repetitions=2,seed=1234,n=16)
stopifnot(identical(a$summary,b$summary),identical(a$paired,b$paired))
stopifnot(tryCatch({run_core_cases(out1,repetitions=2,n=16);FALSE},error=function(e) TRUE))
raw <- read.csv(file.path(out1,"cohort-metrics.csv"))
for(j in seq_len(nrow(a$paired))) {
  p <- a$paired[j,]
  z <- raw[raw$domain==p$domain & raw$scenario==p$scenario & raw$metric==p$metric,]
  aa <- z[z$method==p$method,]; bb <- z[z$method==p$comparator,]
  delta <- aa$value[order(aa$cohort)]-bb$value[order(bb$cohort)]
  stopifnot(abs(mean(delta)-p$difference)<1e-12,
    abs(sd(delta)/sqrt(length(delta))-p$mcse)<1e-12)
}
protected <- raw$domain=="events" & raw$method!="binning_unprotected" &
  raw$metric=="bounded_contract_pass"
stopifnot(all(raw$value[protected]==1))
stopifnot(all(file.exists(file.path(out1,c("REPORT.md","curves.pdf","private-temporal-audits.csv")))))
unlink(c(out1,out2),recursive=TRUE)
cat("Case workflows: reproducible independent cohorts, paired uncertainty, complete event contracts, RNG restoration and evidence preservation passed.\n")
