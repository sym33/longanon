#' Audit a nearest-release-trajectory membership attack
#'
#' Scores each original member and independent original nonmember by negative
#' nearest distance to emitted curves. Reports empirical AUC with half credit for
#' ties. Functional distance uses the same declared fitted-function L2 geometry
#' for all three sets. Spectrum distance uses raw Fourier magnitudes on a common
#' regular grid, including DC: it can expose phase augmentation even when pointwise
#' distances look large. Neither attack is exhaustive or a probability of disclosure.
#' AUC near one signals separation in this experiment; AUC near one half does NOT
#' establish privacy. Sampling, observation density and population shift can
#' confound the experiment. The caller must supply genuinely independent people
#' from the SAME target population; the software cannot establish that condition.
#' No threshold is tuned on these labels. Scores and all diagnostics are PRIVATE.
#' @param members Original training la_data.
#' @param nonmembers Independent original holdout la_data.
#' @param released Individual numeric la_release; aggregates are rejected.
#' @param representation functional or spectrum.
#' @param spec Common public functional_spec, required for functional distance.
#' @return PRIVATE list of empirical AUC, labelled scores and attack assumptions.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:8,each=4),time=rep(1:4,8),value=sin(1:32)))
#' h <- la_data(data.frame(id=rep(1:8,each=4),time=rep(1:4,8),value=cos(1:32)))
#' audit_curve_membership(x,h,augment_phase(x),representation="spectrum")
audit_curve_membership <- function(members,nonmembers,released,
  representation=c("functional","spectrum"),spec=NULL) {
  representation <- match.arg(representation)
  r <- validate_release(released)
  if(is_aggregate_release(r)||r$type=="events"||!nrow(r$data)) stop("Attack requires nonempty individual numeric curves.")
  a <- assert_data(members,c("regular","irregular"))
  b <- assert_data(nonmembers,c("regular","irregular"))
  c <- la_data(r$data,r$type)
  if(representation=="functional") {
    if(is.null(spec)) stop("Declare the common public functional specification.")
    matrices <- lapply(list(a,b,c),function(x) fit_functional(x,spec)$coordinates)
  } else {
    grids <- lapply(list(a,b,c),function(x) {
      x <- assert_data(x,"regular"); unique(x$data$time)
    })
    if(!identical(grids[[1]],grids[[2]])||!identical(grids[[1]],grids[[3]])) stop("Spectrum attack requires identical regular grids.")
    matrices <- lapply(list(a,b,c),function(x) t(apply(trajectory_matrix(x),1,function(v) Mod(stats::fft(v)))))
  }
  scale <- max(abs(unlist(matrices,use.names=FALSE)))
  if(!is.finite(scale)) stop("Attack-coordinate overflow; rescale inputs.")
  if(scale==0) scale <- 1
  matrices <- lapply(matrices,function(m) m/scale)
  score <- function(query) vapply(seq_len(nrow(query)),function(i)
    -sqrt(min(rowSums(sweep(matrices[[3]],2,query[i,],"-")^2))),numeric(1))
  member <- score(matrices[[1]]); holdout <- score(matrices[[2]])
  # Rank-sum AUC avoids allocating a quadratic member-by-holdout matrix.
  n <- length(member); m <- length(holdout)
  ranks <- rank(c(member,holdout),ties.method="average")
  auc <- (sum(ranks[seq_len(n)])-n*(n+1)/2)/(n*m)
  list(auc=auc,scores=data.frame(member=c(rep(TRUE,n),rep(FALSE,m)),
      score=c(member,holdout)),representation=representation,coordinate_scale=scale,
    scope="PRIVATE attack experiment; independent population-matched holdout assumed, not verified; no anonymity certificate.")
}
