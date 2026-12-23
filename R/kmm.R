#' Solve graph-based minimum-movement protection for panel records
#'
#' Solves the full finite observed-QID optimisation, rather than the paper's
#' divide-and-conquer approximation. Each distinct person/QID incidence moves to
#' exactly one observed QID. No person may own the same destination twice in the
#' binary incidence matrix. Each occupied QID is shared by at least k people.
#' This is an occurrence/QID support contract, NOT k identical full histories;
#' arbitrary combinations of background records are not covered.
#' @param data Data frame with patient identifier and numeric QID columns.
#' @param qids Explicit columns constituting the protected record QID.
#' @param id Patient identifier column.
#' @param k Minimum distinct-person support per emitted QID.
#' @param weights Public positive weights for Euclidean distance.
#' @param timeout Solver time limit in seconds. Only an optimal solution returns.
#' @param max_variables Hard finite problem-size budget.
#' @return Record release containing only new patient keys and declared QIDs,
#'   independently checked support and optimisation provenance. Other columns
#'   are not silently appended. Repeated original QID rows retain multiplicity.
#' @references Li et al., Reidentification Risk in Panel Data: Protecting for
#'   k-Anonymity, doi:10.1287/isre.2022.1169.
#' @export
anonymize_kmm <- function(data,qids,id="id",k=5L,weights=NULL,timeout=30,max_variables=10000L) {
  scalar(k,"k",2,TRUE,FALSE);scalar(timeout,"timeout");scalar(max_variables,"max_variables",1,TRUE,FALSE)
  if(!requireNamespace("highs",quietly=TRUE)) stop("Install highs for the actual integer-programming solver.")
  if(!is.data.frame(data)||!nrow(data)||!is.character(qids)||!length(qids)||anyNA(qids)||
    anyDuplicated(qids)||id %in% qids||!all(c(id,qids) %in% names(data))) stop("Declare patient id and distinct QID columns.")
  x<-as.matrix(data[qids]);ids<-as.character(data[[id]])
  if(!all(vapply(data[qids],is.numeric,logical(1)))||is.complex(x)||any(!is.finite(x))||
    anyNA(ids)||any(!nzchar(ids))) stop("Require finite numeric QIDs and complete IDs.")
  people<-unique(ids);n<-length(people);if(n<k) stop("k exceeds patient count.")
  if(is.null(weights)) weights<-rep(1,length(qids))
  if(!is.numeric(weights)||length(weights)!=length(qids)||any(!is.finite(weights))||any(weights<=0)) stop("Invalid public weights.")
  keys<-vapply(seq_len(nrow(x)),function(i) paste(as.integer(serialize(as.numeric(x[i,]),NULL,version=2)),collapse=","),character(1))
  first<-!duplicated(keys);universe<-x[first,,drop=FALSE];q<-nrow(universe)
  source_q<-match(keys,keys[first]);person<-match(ids,people)
  pairs<-unique(data.frame(person=person,qid=source_q));edges<-nrow(pairs)
  nv<-edges*q+q;nc<-edges+n*q+2*q
  if(nv>max_variables||as.double(nv)*nc>2e7) stop("Exact k-MM problem exceeds declared size budget.")
  costs<-as.matrix(stats::dist(sweep(universe,2,sqrt(weights),"*")))
  if(any(!is.finite(costs))) stop("Distance overflow; rescale QIDs.")
  # edge-major assignment variables, followed by occupied-QID indicators.
  objective<-c(as.vector(t(costs[pairs$qid,,drop=FALSE])),rep(0,q))
  a<-matrix(0,nc,nv);lhs<-rep(-Inf,nc);rhs<-rep(Inf,nc)
  for(e in seq_len(edges)) {
    columns<-(e-1L)*q+seq_len(q);a[e,columns]<-1;lhs[e]<-rhs[e]<-1
    for(j in seq_len(q)) a[edges+(pairs$person[e]-1L)*q+j,columns[j]]<-1
  }
  rhs[edges+seq_len(n*q)]<-1
  for(j in seq_len(q)) {
    columns<-j+(seq_len(edges)-1L)*q
    low<-edges+n*q+j;high<-edges+n*q+q+j
    a[low,columns]<-1;a[low,edges*q+j]<- -k;lhs[low]<-0
    a[high,columns]<-1;a[high,edges*q+j]<- -n;rhs[high]<-0
  }
  fit<-highs::highs_solve(L=objective,lower=rep(0,nv),upper=rep(1,nv),A=a,lhs=lhs,rhs=rhs,
    types=rep("I",nv),control=list(time_limit=timeout,log_to_console=FALSE))
  if(!identical(as.integer(fit$status),7L)) stop(paste("No proven optimal k-MM release:",fit$status_message))
  solution<-fit$primal_solution
  if(length(solution)!=nv||any(!is.finite(solution))||max(abs(solution-round(solution)))>1e-6)
    stop("Solver returned invalid integer assignments.")
  solution<-round(solution);constraints<-as.vector(a%*%solution)
  if(any(constraints<lhs-1e-8|constraints>rhs+1e-8)) stop("Independent feasibility check failed.")
  choices<-max.col(matrix(solution[seq_len(edges*q)],nrow=edges,byrow=TRUE),ties.method="first")
  pair_key<-paste(pairs$person,pairs$qid,sep="/");row_pair<-match(paste(person,source_q,sep="/"),pair_key)
  destination<-choices[row_pair];support<-vapply(split(person,destination),function(p) length(unique(p)),integer(1))
  if(any(support<k)) stop("Independent QID support verification failed.")
  d<-as.data.frame(universe[destination,,drop=FALSE]);names(d)<-qids
  newids<-paste0("r",sample.int(n));d<-cbind(id=newids[person],d)
  d<-d[order(d$id),,drop=FALSE];rownames(d)<-NULL
  list(data=d,method="kmm_exact_observed_qids",privacy=list(k=k,
    scope="Per-QID distinct-person support only, not full-history anonymity or DP"),
    verification=list(minimum_qid_support=min(support),optimal=TRUE),
    parameters=list(weights=weights,solver="highs",solver_version=as.character(utils::packageVersion("highs")),
      objective=fit$objective_value,domain="observed QIDs",duplicate_cost="binary incidence, as in paper"))
}
