#' Define a finite public generalisation hierarchy
#'
#' Exactly one root and an acyclic parent relation are required. Leaf-loss is
#' (number of descendant leaves - 1)/(total leaves - 1). Node labels are public
#' categorical codes, not silently interpreted as numerical midpoints.
#' @param edges Data frame with child and parent; root has NA parent.
#' @return Public la_hierarchy.
#' @export
generalization_hierarchy <- function(edges) {
  if(!is.data.frame(edges)||!all(c("child","parent") %in% names(edges))||!nrow(edges)) stop("Require child/parent edges including the root.")
  nodes<-as.character(edges$child);parent<-as.character(edges$parent)
  if(anyNA(nodes)||any(!nzchar(nodes))||anyDuplicated(nodes)||sum(is.na(parent))!=1L||
    any(!is.na(parent)&!parent %in% nodes)) stop("Hierarchy must have unique nodes, one root and declared parents.")
  ancestry<-lapply(nodes,function(node) {
    result<-node
    while(!is.na(parent[match(utils::tail(result,1),nodes)])) {
      next_node<-parent[match(utils::tail(result,1),nodes)]
      if(next_node %in% result) stop("Hierarchy contains a cycle.")
      result<-c(result,next_node)
    }
    result
  });names(ancestry)<-nodes
  root<-nodes[is.na(parent)]
  if(!all(vapply(ancestry,function(a) utils::tail(a,1)==root,logical(1)))) stop("Disconnected hierarchy.")
  leaves<-setdiff(nodes,parent[!is.na(parent)])
  descendants<-lapply(nodes,function(node) leaves[vapply(ancestry[leaves],function(a) node %in% a,logical(1))])
  names(descendants)<-nodes
  loss<-if(length(leaves)>1) (lengths(descendants)-1)/(length(leaves)-1) else rep(0,length(nodes))
  names(loss)<-nodes
  structure(list(edges=data.frame(child=nodes,parent=parent),root=root,leaves=leaves,
    ancestry=ancestry,descendants=descendants,loss=loss),class="la_hierarchy")
}
hierarchy_lca <- function(a,b,hierarchy) {
  a<-as.character(a);b<-as.character(b)
  if(!a %in% names(hierarchy$ancestry)||!b %in% names(hierarchy$ancestry)) stop("Unknown hierarchy node.")
  hierarchy$ancestry[[a]][which(hierarchy$ancestry[[a]] %in% hierarchy$ancestry[[b]])[1]]
}

#' Define private multidimensional longitudinal sequences
#'
#' A complete cohort roster is mandatory. Events have explicit integer positions
#' used only to order events (renumbered consecutively within each patient),
#' any number of hierarchy-coded QIDs, and one event-level sensitive column.
#' Only declared columns are admitted; raw payloads are never appended to a
#' protected release. No numeric interpolation or midpoint substitution occurs.
#' @param data Data frame with id, position, QID columns and optional sensitive.
#' @param subjects Complete data frame with unique id, including event-free people.
#' @param hierarchies Uniquely named list of public generalization_hierarchy
#'   objects, one per QID column.
#' @param sensitive Optional event-level sensitive column name.
#' @param generalized FALSE requires original leaves; TRUE explicitly accepts
#'   public ancestor codes for validation of an already generalised object.
#' @return PRIVATE la_sequence_data.
#' @export
longitudinal_sequences <- function(data,subjects,hierarchies,sensitive=NULL,generalized=FALSE) {
  if(!is.logical(generalized)||length(generalized)!=1L||is.na(generalized)) stop("generalized must be TRUE or FALSE.")
  if(!is.list(hierarchies)||!length(hierarchies)||is.null(names(hierarchies))||
    anyNA(names(hierarchies))||anyDuplicated(names(hierarchies))||any(!nzchar(names(hierarchies)))||
    any(names(hierarchies) %in% c("id","position"))) stop("Name every public QID hierarchy uniquely.")
  hs<-lapply(hierarchies,function(h) {
    if(!inherits(h,"la_hierarchy")) stop("Expected generalization_hierarchy objects.")
    generalization_hierarchy(h$edges)
  })
  if(!is.data.frame(subjects)||!"id" %in% names(subjects)||!nrow(subjects)) stop("Complete original roster required.")
  ids<-as.character(subjects$id)
  if(anyNA(ids)||any(!nzchar(ids))||anyDuplicated(ids)) stop("Invalid cohort identifiers.")
  if(!is.null(sensitive) && (!is.character(sensitive)||length(sensitive)!=1L||
    sensitive %in% c("id","position",names(hs)))) stop("Declare a separate sensitive attribute.")
  columns<-c("id","position",names(hs),sensitive)
  if(!is.data.frame(data)||anyDuplicated(names(data))||!setequal(names(data),columns))
    stop("Event columns must be exactly id, position, declared QIDs and optional sensitive attribute.")
  d<-data[columns];d$id<-as.character(d$id)
  if(anyNA(d)||!all(d$id %in% ids)||!is.numeric(d$position)||any(!is.finite(d$position))||
    any(d$position<1|d$position!=floor(d$position))||anyDuplicated(d[c("id","position")])) stop("Invalid event keys.")
  for(q in names(hs)) {
    d[[q]]<-as.character(d[[q]])
    domain<-if(generalized) hs[[q]]$edges$child else hs[[q]]$leaves
    if(!all(d[[q]] %in% domain)) stop("QID values are outside the declared public hierarchy domain.")
  }
  if(!is.null(sensitive)) {d[[sensitive]]<-as.character(d[[sensitive]]);if(any(!nzchar(d[[sensitive]]))) stop("Empty sensitive labels.")}
  d<-d[order(match(d$id,ids),d$position),,drop=FALSE];rownames(d)<-NULL
  if(nrow(d)) d$position<-as.integer(stats::ave(seq_len(nrow(d)),d$id,FUN=seq_along))
  structure(list(data=d,subjects=data.frame(id=ids),hierarchies=hs,sensitive=sensitive,generalized=generalized,
    scope="PRIVATE multidimensional longitudinal data; original roster and event-level sensitive values"),class="la_sequence_data")
}

align_hierarchy_sequences <- function(a,b,hs,weights,na=1,nb=1) {
  qa<-as.matrix(a);qb<-as.matrix(b);p<-length(hs);ma<-nrow(qa);mb<-nrow(qb)
  # q matrices always retain their column count even for empty sequences.
  loss<-function(row) sum(weights*vapply(seq_len(p),function(j) hs[[j]]$loss[row[j]],numeric(1)))
  cost<-matrix(Inf,ma+1L,mb+1L);move<-matrix(0L,ma+1L,mb+1L);cost[1,1]<-0
  if(ma) for(i in seq_len(ma)) {cost[i+1,1]<-cost[i,1]+na*(1-loss(qa[i,]));move[i+1,1]<-2L}
  if(mb) for(j in seq_len(mb)) {cost[1,j+1]<-cost[1,j]+nb*(1-loss(qb[j,]));move[1,j+1]<-3L}
  if(ma && mb) for(i in seq_len(ma)) for(j in seq_len(mb)) {
    common<-vapply(seq_len(p),function(q) hierarchy_lca(qa[i,q],qb[j,q],hs[[q]]),character(1))
    increment<-na*(loss(common)-loss(qa[i,]))+nb*(loss(common)-loss(qb[j,]))
    candidates<-c(cost[i,j]+increment,cost[i,j+1]+na*(1-loss(qa[i,])),cost[i+1,j]+nb*(1-loss(qb[j,])))
    best<-which.min(candidates);cost[i+1,j+1]<-candidates[best];move[i+1,j+1]<-best
  }
  i<-ma;j<-mb;aligned<-list();ia<-ib<-integer()
  while(i>0||j>0) {
    op<-move[i+1,j+1]
    if(op==1L) {
      aligned<-c(list(vapply(seq_len(p),function(q) hierarchy_lca(qa[i,q],qb[j,q],hs[[q]]),character(1))),aligned)
      ia<-c(i,ia);ib<-c(j,ib);i<-i-1L;j<-j-1L
    } else if(op==2L) i<-i-1L else if(op==3L) j<-j-1L else stop("Invalid alignment traceback.")
  }
  representation<-if(length(aligned)) do.call(rbind,aligned) else matrix(character(),0,p)
  colnames(representation)<-names(hs)
  list(representation=representation,cost=cost[ma+1L,mb+1L],a=ia,b=ib)
}
