#' Apply established sdcMicro microaggregation to whole trajectories
#'
#' Reshapes each complete common-grid numeric trajectory to one multivariate numerical record
#' and calls sdcMicro::microaggregation. The external method and its scaling are
#' those of the installed package, not a claimed reimplementation. Only mx is
#' retained: the external micro object also contains original x and MUST NOT be
#' treated as a public release. A final full-signature check rejects outputs that
#' do not meet requested k. Release keys/record ordering are randomly assigned.
#' @param x Numeric la_data on one identical, possibly unevenly spaced grid.
#' @param k Minimum aggregation size.
#' @param method External method: mdav, robust rmd, or projection pppca.
#' @param return_audit FALSE emits only la_release. TRUE returns a PRIVATE list
#'   release,audit with source-person sets per distinct emitted centroid.
#' @return la_release or separate PRIVATE release/audit list with external version.
#'   No DP or sensitive-attribute protection is inferred from k multiplicity.
#' @export
#' @references Templ, Kowarik and Meindl (2015), doi:10.18637/jss.v067.i04.
#' @examples
#' if(requireNamespace("sdcMicro",quietly=TRUE)) {
#'   x <- la_data(data.frame(id=rep(1:12,each=4),time=rep(1:4,12),value=1:48))
#'   anonymize_sdc(x,k=3,method="mdav")
#' }
anonymize_sdc <- function(x,k=5L,method=c("mdav","rmd","pppca"),return_audit=FALSE) {
  if(!is.logical(return_audit)||length(return_audit)!=1||is.na(return_audit)) stop("return_audit must be logical.")
  x <- assert_data(x,c("regular","irregular")); scalar(k,"k",2,TRUE,FALSE); method <- match.arg(method)
  if(!requireNamespace("sdcMicro",quietly=TRUE)) stop("Install suggested package sdcMicro for this reference adapter.")
  parts<-split(x$data,x$data$id);grid<-parts[[1L]]$time
  if(!all(vapply(parts,function(d) identical(d$time,grid),logical(1)))) stop("External vector microaggregation requires an identical declared grid; no implicit interpolation.")
  m<-do.call(rbind,lapply(parts,`[[`,"value"));n<-nrow(m)
  if(k>n) stop("k exceeds subject count.")
  if(any(m== -999)) stop("The reference MDAV missing-value sentinel -999 occurs as a real value; explicitly change units/offset first.")
  fit <- sdcMicro::microaggregation(as.data.frame(m),aggr=k,method=method)
  output <- as.matrix(fit$mx)
  if(!identical(dim(output),dim(m))||any(!is.finite(output)))
    stop("External microaggregation returned an invalid curve matrix.")
  origin<-NULL
  if(return_audit) {
    key<-vapply(seq_len(n),function(i) paste(as.integer(serialize(as.numeric(output[i,]),NULL,version=2)),collapse=","),character(1))
    origin<-lapply(seq_len(n),function(i) names(parts)[key==key[i]])
  }
  permutation<-sample.int(n);output <- output[permutation,,drop=FALSE]
  r <- release(data.frame(id=rep(paste0("r",seq_len(n)),each=length(grid)),
    time=rep(grid,n),value=as.vector(t(output))),x$type,paste0("sdcMicro_",method),
    list(scope="k multiplicity of complete output curves, independently checked; no DP/attribute guarantee",k=k),
    list(k=k,external_package="sdcMicro",external_version=as.character(utils::packageVersion("sdcMicro")),external_method=method))
  if(audit_signatures(r)$minimum_multiplicity<k)
    stop("External output fails complete-profile k check; no release produced.")
  if(return_audit) {
    origin<-origin[permutation];names(origin)<-paste0("r",seq_len(n))
    return(list(release=r,audit=list(origins=origin,scope="PRIVATE centroid source sets; never publish audit with release")))
  }
  r
}
