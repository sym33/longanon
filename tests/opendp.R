library(longanon)
path <- Sys.getenv("LONGANON_OPENDP_PATH")
if(nzchar(path)&&dir.exists(path)&&nzchar(Sys.which("python3"))&&requireNamespace("jsonlite",quietly=TRUE)) {
  x <- la_data(data.frame(id=rep(1:12,each=4),time=rep(seq(0,1,length.out=4),12),value=rep(c(0,.2,.3,.4),12)),"irregular")
  spec <- functional_spec(c(0,1),6)
  r <- opendp_functional_mean(x,spec,seq(0,1,length.out=11),.5,2,12,
    module_path=path,allow_contrib=TRUE)
  stopifnot(r$privacy$delta==0,r$parameters$checked_epsilon<=.5,
    isTRUE(r$parameters$contrib_enabled),all(is.finite(r$data$value)),
    dp_budget(list(r))$epsilon==.5,evaluate_release(x,r)$aggregate)
  cat("EXECUTED OpenDP",r$parameters$backend_version,"component relations; contrib explicitly enabled.\n")
} else cat("SKIPPED OpenDP integration: no explicit local backend configured.\n")
cat("Optional OpenDP integration checked when the explicitly configured backend is available.\n")
