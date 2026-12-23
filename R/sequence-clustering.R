sequence_cluster <- function(x,id) {
  d<-x$data[x$data$id==id,,drop=FALSE]
  rep<-as.matrix(d[names(x$hierarchies)]);rownames(rep)<-NULL
  list(representation=rep,parts=stats::setNames(list(d),id),cost=0)
}
merge_sequence_clusters <- function(a,b,hs,weights) {
  aligned<-align_hierarchy_sequences(a$representation,b$representation,hs,weights,
    length(a$parts),length(b$parts))
  parts<-c(lapply(a$parts,function(d) d[aligned$a,,drop=FALSE]),
    lapply(b$parts,function(d) d[aligned$b,,drop=FALSE]))
  for(i in seq_along(parts)) {
    for(q in names(hs)) parts[[i]][[q]]<-aligned$representation[,q]
  }
  list(representation=aligned$representation,parts=parts,cost=a$cost+b$cost+aligned$cost)
}
sequence_cluster_release <- function(x,clusters,k,method,parameters,privacy_extra=list()) {
  ids<-x$subjects$id;local<-paste0("r",sample.int(length(ids)))
  output<-list()
  for(cluster in clusters) for(d in cluster$parts) {
    if(!nrow(d)) next
    d$id<-local[match(d$id,ids)];d$position<-seq_len(nrow(d));output[[length(output)+1L]]<-d
  }
  d<-if(length(output)) do.call(rbind,output) else x$data[FALSE,,drop=FALSE]
  d<-d[order(d$id,d$position),,drop=FALSE];rownames(d)<-NULL
  roster<-data.frame(id=sort(local))
  signatures<-vapply(roster$id,function(id) paste(as.integer(serialize(
    unname(as.matrix(d[d$id==id,names(x$hierarchies),drop=FALSE])),NULL,version=2)),collapse=","),character(1))
  # Empty original people are retained as denominators, but do not acquire a
  # fictitious full-history k claim if the log suppresses an unsafe cluster.
  active<-roster$id %in% d$id
  minimum<-if(any(active)) min(table(signatures[active])) else NA_integer_
  if(any(active) && minimum<k) stop("Independent complete-QID-signature check failed.")
  list(data=d,subjects=roster,hierarchies=x$hierarchies,method=method,
    privacy=c(list(k=k,scope="k multiplicity of complete emitted hierarchy-coded QID histories; no DP"),privacy_extra),
    verification=list(minimum_complete_qid_multiplicity=minimum,checked=TRUE),parameters=parameters)
}

#' Alignment and clustering of multidimensional longitudinal records
#'
#' Uses hierarchy loss and dynamic-programming generalisation/suppression.
#' lda uses a modal-trajectory MDAV strategy and sequential nearest-representative
#' cluster formation; agglomerative uses minimum incremental weighted merge cost.
#' Cluster weights account for all represented people. These tie/tail/weight
#' conventions are explicit and require source-conformance review; no claim of
#' bit-for-bit author-code equivalence is made. For agglomerative, an optional
#' high-sensitive set enforces a bound on people with a retained sensitive event,
#' as in Sehatkar/Matwin; it is not a bound on every sensitive category.
#' @param x PRIVATE longitudinal_sequences.
#' @param k Minimum complete-QID group size.
#' @param method lda or agglomerative.
#' @param weights Public nonnegative QID weights summing to one.
#' @param high_sensitive Optional sensitive values for agglomerative mode.
#' @param confidence Maximum fraction of cluster members with any such event.
#' @param max_alignments Budget on dynamic-programming alignments; fail closed.
#' @return Individual hierarchy-coded sequence release with complete roster,
#'   checked QID multiplicity and explicit implementation variant metadata.
#' @references Tamersoy et al. (2012), doi:10.1109/TITB.2012.2185850;
#'   Sehatkar and Matwin (2014), https://ceur-ws.org/Vol-1133/paper-65.pdf.
#' @export
anonymize_sequence_clusters <- function(x,k=5L,method=c("lda","agglomerative"),weights=NULL,
    high_sensitive=NULL,confidence=1,max_alignments=20000L) {
  method<-match.arg(method);scalar(k,"k",2,TRUE,FALSE);scalar(max_alignments,"max_alignments",1,TRUE,FALSE)
  scalar(confidence,"confidence");if(confidence>1) stop("confidence must be <= 1.")
  if(!inherits(x,"la_sequence_data")) stop("Require longitudinal_sequences.")
  x<-longitudinal_sequences(x$data,x$subjects,x$hierarchies,x$sensitive)
  n<-nrow(x$subjects);if(n<k) stop("k exceeds cohort size.")
  if(!is.null(high_sensitive) && (is.null(x$sensitive)||method!="agglomerative"))
    stop("High-sensitive event confidence requires agglomerative mode and declared sensitive column.")
  hs<-x$hierarchies
  if(is.null(weights)) weights<-rep(1/length(hs),length(hs))
  if(!is.numeric(weights)||length(weights)!=length(hs)||any(!is.finite(weights))||any(weights<0)||abs(sum(weights)-1)>1e-10)
    stop("Public QID weights must be nonnegative and sum to one.")
  used<-0L
  merge<-function(a,b) {
    used<<-used+1L;if(used>max_alignments) stop("Alignment budget exceeded; no release returned.")
    merge_sequence_clusters(a,b,hs,weights)
  }
  # Clusters are immutable within this call. Cache ordered pair costs, keeping
  # orientation because alignment tie choices need not be symmetric.
  cache<-new.env(hash=TRUE,parent=emptyenv())
  distance<-function(a,b) {
    key<-paste(as.integer(serialize(list(names(a$parts),names(b$parts)),NULL,version=2)),collapse=",")
    if(exists(key,cache,inherits=FALSE)) return(get(key,cache))
    value<-merge(a,b)$cost-a$cost-b$cost
    assign(key,value,cache);value
  }
  active<-lapply(x$subjects$id,function(id) sequence_cluster(x,id));finished<-list()
  compliant<-function(cl) {
    if(length(cl$parts)<k) return(FALSE)
    if(is.null(high_sensitive)) return(TRUE)
    mean(vapply(cl$parts,function(d) any(d[[x$sensitive]] %in% high_sensitive),logical(1)))<=confidence
  }
  if(method=="agglomerative") {
    repeat {
      good<-vapply(active,compliant,logical(1));finished<-c(finished,active[good]);active<-active[!good]
      if(length(active)<2L) break
      candidate<-utils::combn(seq_along(active),2)
      costs<-apply(candidate,2,function(pair) distance(active[[pair[1]]],active[[pair[2]]]))
      pair<-candidate[,which.min(costs)];joined<-merge(active[[pair[1]]],active[[pair[2]]])
      active<-c(active[-pair],list(joined))
    }
    # A remaining non-compliant cluster is suppressed, retaining its roster.
  } else {
    form<-function(anchor,size) {
      force(anchor);force(size)
      current<-active[[anchor]];active<<-active[-anchor]
      for(j in seq_len(size-1L)) {
        costs<-vapply(active,function(a) distance(current,a),numeric(1));best<-which.min(costs)
        current<-merge(current,active[[best]]);active<<-active[-best]
      }
      current
    }
    anchor<-function() {
      sig<-vapply(active,function(a) paste(as.integer(serialize(a$representation,NULL,version=2)),collapse=","),character(1))
      modal<-which.max(tabulate(match(sig,unique(sig))))
      center<-active[[match(unique(sig)[modal],sig)]]
      which.max(vapply(active,function(a) distance(center,a),numeric(1)))
    }
    while(length(active)>=3L*k) {
      first<-anchor();original<-active[[first]];finished<-c(finished,list(form(first,k)))
      farthest<-which.max(vapply(active,function(a) distance(original,a),numeric(1)))
      finished<-c(finished,list(form(farthest,k)))
    }
    if(length(active)>=2L*k) finished<-c(finished,list(form(anchor(),k)))
    if(length(active)) finished<-c(finished,list(form(1L,length(active))))
    if(sum(vapply(finished,function(cl) length(cl$parts),integer(1)))!=n)
      stop("LDA partition failed to retain the complete cohort.")
  }
  out<-sequence_cluster_release(x,finished,k,paste0("alignment_",method),
    list(weights=weights,variant="weighted-cluster accounting; modal MDAV/tail or agglomerative incremental-cost convention",
      source_conformance="reference equations implemented; no bitwise author-code equivalence claim"),
    if(is.null(high_sensitive)) list() else list(high_sensitive=high_sensitive,confidence=confidence))
  if(!is.null(high_sensitive)) {
    # Each completed cluster was checked using retained event-sensitive values.
    stopifnot(all(vapply(finished,compliant,logical(1))))
  }
  out
}
