lda_alignment_model <- function(hs,weights,observed=NULL) {
  model<-list(match=list(),drop=list(),lca=list(),nodes=list())
  for(q in seq_along(hs)) {
    h<-hs[[q]]
    nodes<-if(is.null(observed)) names(h$ancestry) else unique(c(h$root,unlist(h$ancestry[unique(observed[[q]])],use.names=FALSE)))
    if(as.double(length(nodes))^2>2e6) stop("LDA public-node table exceeds finite memory budget.")
    values<-lengths(h$descendants[nodes])/length(h$leaves)
    lca<-outer(nodes,nodes,Vectorize(function(a,b) hierarchy_lca(a,b,h)))
    lm<-matrix(lengths(h$descendants[as.vector(lca)])/length(h$leaves),length(nodes))
    model$nodes[[q]]<-nodes;model$lca[[q]]<-lca
    model$match[[q]]<-weights[q]*(2*lm-outer(values,values,"+"))
    model$drop[[q]]<-weights[q]*(1-values)
  }
  model
}
lda_ags <- function(a,b,hs,weights,model=NULL) {
  if(is.null(model)) model<-lda_alignment_model(hs,weights)
  a<-as.matrix(a);b<-as.matrix(b);ma<-nrow(a);mb<-nrow(b);p<-length(hs)
  ai<-bi<-vector("list",p);da<-numeric(ma);db<-numeric(mb);penalty<-matrix(0,ma,mb)
  for(q in seq_len(p)) {
    ai[[q]]<-match(a[,q],model$nodes[[q]]);bi[[q]]<-match(b[,q],model$nodes[[q]])
    if(anyNA(c(ai[[q]],bi[[q]]))) stop("Unknown LDA hierarchy code.")
    da<-da+model$drop[[q]][ai[[q]]];db<-db+model$drop[[q]][bi[[q]]]
    penalty<-penalty+model$match[[q]][ai[[q]],bi[[q]],drop=FALSE]
  }
  cost<-matrix(0,ma+1L,mb+1L);move<-matrix(0L,ma+1L,mb+1L)
  if(ma) {cost[-1,1]<-cumsum(da);move[-1,1]<-2L}
  if(mb) {cost[1,-1]<-cumsum(db);move[1,-1]<-3L}
  if(ma&&mb) for(i in seq_len(ma)) for(j in seq_len(mb)) {
    candidate<-c(cost[i,j]+penalty[i,j],cost[i,j+1L]+da[i],cost[i+1L,j]+db[j])
    best<-which.min(candidate);cost[i+1L,j+1L]<-candidate[best];move[i+1L,j+1L]<-best
  }
  i<-ma;j<-mb;ia<-ib<-integer();rows<-list()
  while(i>0L||j>0L) {
    op<-move[i+1L,j+1L]
    if(op==1L) {
      rows<-c(list(vapply(seq_len(p),function(q) model$lca[[q]][ai[[q]][i],bi[[q]][j]],character(1))),rows)
      ia<-c(i,ia);ib<-c(j,ib);i<-i-1L;j<-j-1L
    } else if(op==2L) i<-i-1L else if(op==3L) j<-j-1L else stop("Invalid LDA traceback.")
  }
  representation<-if(length(rows)) do.call(rbind,rows) else matrix(character(),0,p)
  colnames(representation)<-names(hs)
  list(representation=representation,cost=cost[ma+1L,mb+1L],a=ia,b=ib)
}
#' Original loss-metric LDA for two-dimensional longitudinal QID histories
#'
#' Implements Tamersoy et al. A-GS and modal/farthest MDAV clustering. For a
#' hierarchy with N leaves, LM(u,v)=(leaves(v)-leaves(u))/N. The sequential
#' representative is aligned without multiplying costs by cluster size. This
#' differs intentionally from the older weighted-cluster research variant.
#' Alignment ties prefer matching, then deleting from X, then Y; cluster ties
#' follow input roster order. Two declared QIDs and no unprotected sensitive
#' payload are accepted. Full-history k is checked including empty histories.
#' @param x Original longitudinal_sequences with exactly two QID hierarchies.
#' @param k Minimum complete released-history multiplicity.
#' @param weights Two nonnegative public loss weights, summing to one.
#' @param max_alignments Finite dynamic-programming call budget.
#' @return Hierarchy-coded individual release; no source IDs or private costs.
#' @references Tamersoy et al. (2012), doi:10.1109/TITB.2012.2185850,
#'   Definitions 4-8 and Algorithms 2-4. Printed traceback/index ambiguities are
#'   resolved by the stated standard edit-path transitions.
#' @export
anonymize_lda <- function(x,k=5L,weights=c(.5,.5),max_alignments=20000L) {
  if(!inherits(x,"la_sequence_data")||isTRUE(x$generalized)) stop("Require original longitudinal_sequences.")
  x<-longitudinal_sequences(x$data,x$subjects,x$hierarchies,x$sensitive)
  if(length(x$hierarchies)!=2L||!is.null(x$sensitive)) stop("LDA core requires two QIDs and no unprotected sensitive payload.")
  scalar(k,"k",2,TRUE,FALSE);scalar(max_alignments,"max_alignments",1,TRUE,FALSE)
  if(nrow(x$subjects)<k) stop("k exceeds cohort size.")
  if(!is.numeric(weights)||length(weights)!=2L||any(!is.finite(weights))||any(weights<0)||abs(sum(weights)-1)>1e-10)
    stop("Require two nonnegative public weights summing to one.")
  hs<-x$hierarchies
  model<-lda_alignment_model(hs,weights,x$data[names(hs)])
  used<-0L
  align<-function(a,b) {
    used<<-used+1L;if(used>max_alignments) stop("LDA alignment budget exhausted; no release returned.")
    fit<-lda_ags(a$representation,b$representation,hs,weights,model)
    parts<-c(lapply(a$parts,function(d) d[fit$a,,drop=FALSE]),lapply(b$parts,function(d) d[fit$b,,drop=FALSE]))
    for(i in seq_along(parts)) for(q in names(hs)) parts[[i]][[q]]<-fit$representation[,q]
    list(representation=fit$representation,parts=parts,cost=a$cost+b$cost+fit$cost)
  }
  distance<-function(a,b) align(a,b)$cost
  active<-lapply(x$subjects$id,function(id) sequence_cluster(x,id));finished<-list()
  form<-function(anchor,size) {
    force(anchor);force(size);current<-active[[anchor]];active<<-active[-anchor]
    for(j in seq_len(size-1L)) {
      best<-which.min(vapply(active,function(b) distance(current,b),numeric(1)))
      current<-align(current,active[[best]]);active<<-active[-best]
    }
    current
  }
  farthest<-function() {
    sig<-vapply(active,function(a) paste(as.integer(serialize(unname(a$representation),NULL,version=2)),collapse=","),character(1))
    unique_sig<-unique(sig);modal<-unique_sig[which.max(tabulate(match(sig,unique_sig)))];center<-active[[match(modal,sig)]]
    which.max(vapply(active,function(b) distance(center,b),numeric(1)))
  }
  while(length(active)>=3L*k) {
    first<-farthest();anchor<-active[[first]];finished<-c(finished,list(form(first,k)))
    second<-which.max(vapply(active,function(b) distance(anchor,b),numeric(1)))
    finished<-c(finished,list(form(second,k)))
  }
  if(length(active)>=2L*k) finished<-c(finished,list(form(farthest(),k)))
  if(length(active)) finished<-c(finished,list(form(1L,length(active))))
  if(sum(vapply(finished,function(a) length(a$parts),integer(1)))!=nrow(x$subjects)) stop("Incomplete LDA partition.")
  out<-sequence_cluster_release(x,finished,k,"lda_ags_original_lm",
    list(weights=weights,loss_denominator="number of public hierarchy leaves",
      alignment="A-GS representative costs; no cluster-size multiplier",ties="match, delete X, delete Y; roster order"))
  signatures<-sequence_signature(out$data,out$subjects$id,names(hs));minimum<-min(table(signatures))
  if(minimum<k) stop("Complete-history verification including empty histories failed.")
  out$sensitive<-NULL;out$generalized<-TRUE
  out$verification<-list(complete=TRUE,minimum_complete_qid_multiplicity=minimum,includes_empty_histories=TRUE)
  out
}
