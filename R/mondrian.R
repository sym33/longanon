#' Generalise complete patient vectors using strict Mondrian partitioning
#'
#' Operates on one numerical record per patient, never one record per visit.
#' Splits the widest normalised dimension at an admissible median boundary and
#' releases per-cell ranges, not invented precise measurements. Equal split
#' values are kept together. Every complete emitted interval-vector signature
#' is independently checked for minimum multiplicity k. No attribute or DP claim.
#' @param data Finite numeric data frame or matrix; one row per patient.
#' @param k Minimum partition size.
#' @return Interval release with lower/upper matrices, new keys, no source map.
#' @references LeFevre, DeWitt and Ramakrishnan (2006), doi:10.1109/ICDE.2006.101.
#' @export
#' @examples
#' mondrian_patients(matrix(1:24,nrow=8),k=2)
mondrian_patients <- function(data,k=5L) {
  scalar(k,"k",2,TRUE,FALSE)
  if(is.data.frame(data) && !all(vapply(data,is.numeric,logical(1)))) stop("All protected attributes must be numeric.")
  x<-as.matrix(data)
  if(!is.numeric(x)||is.complex(x)||!nrow(x)||!ncol(x)||any(!is.finite(x))) stop("Require finite numeric patient vectors.")
  if(nrow(x)<k) stop("k exceeds subject count.")
  widths<-apply(x,2,function(v) diff(range(v)))
  if(any(!is.finite(widths))) stop("Range overflow; rescale inputs.")
  partition<-function(ids) {
    span<-apply(x[ids,,drop=FALSE],2,function(v) diff(range(v)))
    relative<-span/pmax(widths,.Machine$double.eps)
    for(j in order(-relative,seq_along(relative))) {
      values<-sort(unique(x[ids,j])); if(length(values)<2L) next
      cuts<-values[-length(values)]
      sizes<-vapply(cuts,function(cut) sum(x[ids,j]<=cut),integer(1))
      valid<-which(sizes>=k & length(ids)-sizes>=k)
      if(!length(valid)) next
      split<-valid[which.min(abs(sizes[valid]-length(ids)/2))]
      left<-ids[x[ids,j]<=cuts[split]];right<-setdiff(ids,left)
      return(c(partition(left),partition(right)))
    }
    list(ids)
  }
  groups<-partition(seq_len(nrow(x)));lower<-upper<-x
  for(g in groups) {
    lower[g,]<-matrix(rep(apply(x[g,,drop=FALSE],2,min),each=length(g)),nrow=length(g))
    upper[g,]<-matrix(rep(apply(x[g,,drop=FALSE],2,max),each=length(g)),nrow=length(g))
  }
  permutation<-sample.int(nrow(x));lower<-lower[permutation,,drop=FALSE];upper<-upper[permutation,,drop=FALSE]
  rownames(lower)<-rownames(upper)<-NULL
  signatures<-vapply(seq_len(nrow(x)),function(i) paste(as.integer(serialize(
    list(lower[i,],upper[i,]),NULL,version=2)),collapse=","),character(1))
  if(min(table(signatures))<k) stop("Full interval-vector verification failed.")
  list(lower=lower,upper=upper,id=paste0("r",seq_len(nrow(x))),method="mondrian_strict",
    privacy=list(k=k,scope="k multiplicity of complete numerical interval vectors only; no DP or attribute guarantee"))
}
