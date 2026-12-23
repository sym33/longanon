sequence_signature <- function(data,id,qids) {
  vapply(id,function(key) paste(as.integer(serialize(unname(as.matrix(
    data[data$id==key,qids,drop=FALSE])),NULL,version=2)),collapse=","),character(1))
}
generalize_sequence_frame <- function(data,hs,levels) {
  d<-data
  for(j in seq_along(hs)) {
    h<-hs[[j]];q<-names(hs)[j]
    d[[q]]<-vapply(d[[q]],function(v) h$ancestry[[v]][min(levels[j]+1L,length(h$ancestry[[v]]))],character(1))
  }
  d
}
sequence_frame_loss <- function(data,hs,weights) {
  if(!nrow(data)) return(0)
  mean(vapply(seq_len(nrow(data)),function(i)
    sum(weights*vapply(seq_along(hs),function(j) hs[[j]]$loss[data[[names(hs)[j]]][i]],numeric(1))),numeric(1)))
}
key_sequence_release <- function(x,data,method,privacy,parameters) {
  ids<-x$subjects$id;new<-paste0("r",sample.int(length(ids)))
  data$id<-new[match(data$id,ids)];data<-data[order(data$id,data$position),,drop=FALSE];rownames(data)<-NULL
  list(data=data,subjects=data.frame(id=sort(new)),hierarchies=x$hierarchies,sensitive=x$sensitive,
    generalized=TRUE,method=method,privacy=privacy,parameters=parameters)
}

#' Exact global lattice generalisation of complete longitudinal QID histories
#'
#' A finite complete-history specialization of longitudinal lattice anonymisation:
#' enumerate public global hierarchy levels, suppress complete unsafe histories
#' up to max_suppression, and minimize mean leaf-based information loss, charging
#' suppressed rows full loss. This is NOT the HHP population-risk estimator or a
#' claim of reproducing all LOLA attack configurations. Ancestor codes/intervals
#' remain explicit; statistical analyses must not silently substitute midpoints.
#' @param x PRIVATE original longitudinal_sequences.
#' @param k Minimum complete-QID-history multiplicity among retained people.
#' @param max_suppression Maximum fraction of original people suppressed.
#' @param weights Public nonnegative QID weights summing to one.
#' @param max_nodes Exact finite lattice budget. Exceeding it returns no release.
#' @return Hierarchy-coded release, complete cohort roster, checked full-history
#'   multiplicity and exact optimum for this stated finite objective/domain.
#' @references El Emam et al. (2012), doi:10.2196/jmir.2001.
#' @export
anonymize_lattice_sequences <- function(x,k=5L,max_suppression=0,weights=NULL,max_nodes=10000L) {
  if(!inherits(x,"la_sequence_data")||isTRUE(x$generalized)) stop("Require original leaf-coded longitudinal_sequences.")
  x<-longitudinal_sequences(x$data,x$subjects,x$hierarchies,x$sensitive)
  scalar(k,"k",2,TRUE,FALSE);scalar(max_suppression,"max_suppression",0,strict=FALSE)
  scalar(max_nodes,"max_nodes",1,TRUE,FALSE)
  if(max_suppression>1||nrow(x$subjects)<k) stop("Invalid suppression fraction or cohort size.")
  hs<-x$hierarchies;p<-length(hs)
  if(is.null(weights)) weights<-rep(1/p,p)
  if(!is.numeric(weights)||length(weights)!=p||any(!is.finite(weights))||any(weights<0)||abs(sum(weights)-1)>1e-10)
    stop("Public weights must be nonnegative and sum to one.")
  heights<-vapply(hs,function(h) max(lengths(h$ancestry))-1L,integer(1))
  if(prod(as.double(heights)+1)>max_nodes) stop("Exact lattice exceeds node budget; no approximate optimum is returned.")
  lattice<-expand.grid(lapply(heights,function(h) 0:h));best<-NULL;best_cost<-Inf
  for(i in seq_len(nrow(lattice))) {
    levels<-as.integer(lattice[i,]);d<-generalize_sequence_frame(x$data,hs,levels)
    sig<-sequence_signature(d,x$subjects$id,names(hs));sizes<-table(sig)
    # Originally empty patients are counted as the same empty complete history.
    unsafe<-x$subjects$id[as.integer(sizes[sig])<k]
    if(length(unsafe)/nrow(x$subjects)>max_suppression) next
    keep<-!d$id %in% unsafe
    cell_loss<-vapply(seq_len(nrow(d)),function(row)
      sum(weights*vapply(seq_along(hs),function(j) hs[[j]]$loss[d[[names(hs)[j]]][row]],numeric(1))),numeric(1))
    cell_loss[!keep]<-1
    objective<-if(length(cell_loss)) mean(cell_loss) else 0
    if(objective<best_cost) {best_cost<-objective;best<-list(data=d[keep,,drop=FALSE],levels=levels,suppressed=unsafe)}
  }
  if(is.null(best)) stop("No full-history k release satisfies the declared suppression constraint.")
  out<-key_sequence_release(x,best$data,"complete_history_lattice",
    list(k=k,scope="Complete emitted QID-history multiplicity only; no DP/attribute or HHP population-risk assertion"),
    list(levels=best$levels,weights=weights,max_suppression=max_suppression,
      objective=best_cost,optimal_for_declared_finite_lattice=TRUE,
      variant="Complete-history matching; differs from HHP population-risk configurations"))
  sig<-sequence_signature(out$data,out$subjects$id[out$subjects$id %in% out$data$id],names(hs))
  minimum<-if(length(sig)) min(table(sig)) else NA_integer_
  if(length(sig)&&minimum<k) stop("Independent lattice full-history verification failed.")
  out$verification<-list(complete=TRUE,minimum_complete_qid_multiplicity=minimum)
  out
}
