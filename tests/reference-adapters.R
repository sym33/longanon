library(longanon)
if(requireNamespace("sdcMicro",quietly=TRUE)) {
  set.seed(517)
  x <- la_data(data.frame(id=rep(1:30,each=5),time=rep(1:5,30),value=rnorm(150)))
  r <- anonymize_sdc(x,3,"mdav")
  stopifnot(audit_signatures(r)$minimum_multiplicity>=3,
            abs(mean(r$data$value)-mean(x$data$value))<1e-10,
            !any(c("x","original") %in% names(r)),r$parameters$external_package=="sdcMicro")
  # Compare actual public output ensemble with the actual exported reference API.
  ids <- unique(x$data$id); m <- matrix(x$data$value,nrow=length(ids),byrow=TRUE)
  ref <- sdcMicro::microaggregation(as.data.frame(m),aggr=3,method="mdav")$mx
  stopifnot(max(abs(sort(r$data$value)-sort(as.numeric(as.matrix(ref)))))<1e-10)
}
cat("External adapter tests completed (optional reference availability explicit).\n")
