generalized_pattern_contains <- function(sequence,pattern,hs) {
  if(!nrow(pattern)) return(TRUE)
  if(!nrow(sequence)) return(FALSE)
  at<-1L
  for(i in seq_len(nrow(sequence))) {
    required<-which(nzchar(pattern[at,]))
    matches<-all(vapply(required,function(q)
      pattern[at,q] %in% hs[[q]]$ancestry[[sequence[i,q]]],logical(1)))
    if(matches) {at<-at+1L;if(at>nrow(pattern)) return(TRUE)}
  }
  FALSE
}
enumerate_generalized_patterns <- function(x,L,max_patterns) {
  hs<-x$hierarchies;p<-length(hs);patterns<-list();support<-list();lookup<-new.env(hash=TRUE,parent=emptyenv())
  add<-function(pattern,id) {
    key<-paste(as.integer(serialize(unname(pattern),NULL,version=2)),collapse=",")
    if(exists(key,lookup,inherits=FALSE)) index<-get(key,lookup) else {
      if(length(patterns)>=max_patterns) stop("Generalized-pattern budget exceeded; no partial audit/release.")
      index<-length(patterns)+1L;assign(key,index,lookup);patterns[[index]]<<-pattern;support[[index]]<<-integer()
    }
    support[[index]]<<-unique(c(support[[index]],id))
  }
  for(id in seq_len(nrow(x$subjects))) {
    d<-x$data[x$data$id==x$subjects$id[id],names(hs),drop=FALSE]
    if(!nrow(d)) next
    options<-lapply(seq_len(nrow(d)),function(i) {
      choices<-lapply(seq_along(hs),function(q) c("",setdiff(hs[[q]]$ancestry[[d[[q]][i]]],hs[[q]]$root)))
      combinations<-as.matrix(expand.grid(choices,stringsAsFactors=FALSE))
      count<-rowSums(combinations!="");combinations[count>0 & count<=L,,drop=FALSE]
    })
    extend<-function(start,prefix,used) {
      if(start>length(options)) return(invisible(NULL))
      for(row in seq.int(start,length(options))) {
        alternatives<-options[[row]]
        if(!nrow(alternatives)) next
        for(j in seq_len(nrow(alternatives))) {
          size<-sum(nzchar(alternatives[j,]));if(used+size>L) next
          candidate<-rbind(prefix,alternatives[j,,drop=FALSE]);add(candidate,id)
          if(used+size<L) extend(row+1L,candidate,used+size)
        }
      }
      invisible(NULL)
    }
    extend(1L,matrix(character(),0,p),0L)
  }
  list(patterns=patterns,support=support)
}
bounded_sequence_audit <- function(x,k,L,confidence,beta,targets,prior,max_patterns) {
  full<-enumerate_generalized_patterns(x,L,max_patterns)
  ids<-x$subjects$id
  has_sensitive<-vapply(targets,function(s) vapply(ids,function(id)
    any(x$data[[x$sensitive]][x$data$id==id]==s),logical(1)),logical(length(ids)))
  if(!length(targets)) has_sensitive<-matrix(FALSE,length(ids),0)
  if(is.null(dim(has_sensitive))) has_sensitive<-matrix(has_sensitive,ncol=length(targets))
  if(is.null(prior)) prior<-if(length(targets)) colMeans(has_sensitive) else numeric()
  threshold<-if(is.null(beta)) rep(confidence,length(targets)) else
    ifelse(prior>0,prior*(1+pmin(beta,-log(pmax(prior,.Machine$double.xmin)))),0)
  bad<-vapply(seq_along(full$patterns),function(i) {
    persons<-full$support[[i]]
    posterior<-if(length(targets)) colMeans(has_sensitive[persons,,drop=FALSE]) else numeric()
    length(persons)<k || any(posterior>threshold)
  },logical(1))
  # Generalized minimal inference channels, not just shortest event strings.
  lengths_items<-vapply(full$patterns,function(pattern) sum(nzchar(pattern)),integer(1))
  depths<-vapply(full$patterns,function(pattern) sum(vapply(seq_len(nrow(pattern)),function(row)
    sum(vapply(which(nzchar(pattern[row,])),function(q) length(x$hierarchies[[q]]$ancestry[[pattern[row,q]]])-1L,integer(1))),integer(1))),integer(1))
  minimal<-integer()
  for(i in which(bad)[order(lengths_items[bad],depths[bad])])
    if(!any(vapply(minimal,function(j) generalized_pattern_contains(full$patterns[[i]],full$patterns[[j]],x$hierarchies),logical(1))))
      minimal<-c(minimal,i)
  list(complete=TRUE,passed=!any(bad),full=full,bad=bad,minimal=minimal,prior=prior,threshold=threshold)
}

#' Verify multidimensional bounded longitudinal knowledge
#'
#' Enumerates generalized positive QID itemsets within and across ordered events,
#' counting total QID items (not just events) up to L. Each patient counts once.
#' Supports HALT's absolute event-sensitive confidence or FCLA's reference-relative
#' bound. This exact finite oracle replaces optimized pattern mining and is not a
#' claim of comparable scalability. Empty knowledge, absence, path length and
#' external covariates are outside this model. Diagnostics remain PRIVATE.
#' @param x Original longitudinal_sequences or bounded-sequence release.
#' @param k,L Bounds; NULL reads release metadata.
#' @param confidence Absolute posterior bound, or NULL with beta.
#' @param beta Reference-relative bound, or NULL for absolute confidence.
#' @param targets Sensitive event values to protect; empty means identity only.
#' @param prior Optional named reference probabilities for targets.
#' @param max_patterns Exact enumeration budget.
#' @return PRIVATE complete/passed audit, with checked/violating counts.
#' @export
audit_longitudinal_knowledge <- function(x,k=NULL,L=NULL,confidence=NULL,beta=NULL,
    targets=NULL,prior=NULL,max_patterns=10000L) {
  if(is.null(k)) k<-x$privacy$k
  if(is.null(L)) L<-x$privacy$L
  if(is.null(confidence)) confidence<-x$privacy$confidence
  if(is.null(beta)) beta<-x$privacy$beta
  if(is.null(targets)) targets<-x$privacy$targets
  if(is.null(prior)) prior<-x$privacy$prior
  scalar(k,"k",2,TRUE,FALSE);scalar(L,"L",1,TRUE,FALSE);scalar(max_patterns,"max_patterns",1,TRUE,FALSE)
  if(is.null(beta)) {scalar(confidence,"confidence");if(confidence>1) stop("confidence must be <= 1.")} else scalar(beta,"beta",0,strict=FALSE)
  if(!is.null(beta)&&!is.null(confidence)) stop("Choose absolute confidence or relative beta, not both.")
  y<-longitudinal_sequences(x$data,x$subjects,x$hierarchies,x$sensitive,generalized=isTRUE(x$generalized))
  if(nrow(y$subjects)<k) stop("Cohort size below k.")
  if(is.null(targets)) targets<-character()
  if(!is.character(targets)||anyNA(targets)||anyDuplicated(targets)||any(!nzchar(targets))||
    (length(targets)&&is.null(y$sensitive))) stop("Invalid event-sensitive targets.")
  if(!is.null(prior)) {
    if(!is.numeric(prior)||anyNA(prior)||!setequal(names(prior),targets)||any(prior<0|prior>1)) stop("Invalid target reference probabilities.")
    prior<-prior[targets]
  }
  a<-bounded_sequence_audit(y,k,L,confidence,beta,targets,prior,max_patterns)
  list(complete=a$complete,passed=a$passed,checked_patterns=length(a$bad),violating_patterns=sum(a$bad),
    prior=stats::setNames(a$prior,targets),scope="PRIVATE generalized positive-QID knowledge audit; item-count bound; no absence/length/external knowledge or DP")
}

hybrid_suppression_plan <- function(x,levels,k,L,confidence,beta,targets,prior,weights,max_patterns) {
  hs<-x$hierarchies;d<-generalize_sequence_frame(x$data,hs,levels)
  make<-function(d) {y<-x;y$data<-d;y$generalized<-TRUE;y}
  while(TRUE) {
    current<-make(d);a<-bounded_sequence_audit(current,k,L,confidence,beta,targets,prior,max_patterns)
    if(a$passed) break
    patterns<-a$full$patterns[a$minimal]
    candidates<-unique(do.call(rbind,lapply(patterns,function(pattern) do.call(rbind,lapply(seq_len(nrow(pattern)),function(row) {
      columns<-which(nzchar(pattern[row,]));if(!length(columns)) return(NULL)
      data.frame(q=columns,node=pattern[row,columns])
    })))))
    if(!nrow(candidates)) stop("No suppression progress possible.")
    scores<-vapply(seq_len(nrow(candidates)),function(i) {
      q<-candidates$q[i];node<-candidates$node[i];trial<-d;name<-names(hs)[q]
      applies<-vapply(trial[[name]],function(v) node %in% hs[[q]]$ancestry[[v]],logical(1))
      trial[[name]][applies]<-hs[[q]]$root
      gain<-sum(vapply(patterns,function(pattern) any(vapply(pattern[,q],function(v)
        nzchar(v)&&node %in% hs[[q]]$ancestry[[v]],logical(1))),logical(1)))
      cost<-sequence_frame_loss(trial,hs,weights)
      gain/pmax(cost,.Machine$double.eps)
    },numeric(1))
    chosen<-which.max(scores);q<-candidates$q[chosen];node<-candidates$node[chosen];name<-names(hs)[q]
    applies<-vapply(d[[name]],function(v) node %in% hs[[q]]$ancestry[[v]],logical(1))
    if(!any(applies & d[[name]]!=hs[[q]]$root)) stop("Suppression failed to remove a QID item.")
    d[[name]][applies]<-hs[[q]]$root
  }
  list(data=d,cost=sequence_frame_loss(d,hs,weights),levels=levels)
}

#' Hybrid global generalisation/suppression with multidimensional knowledge
#'
#' Uses the published HALT hybrid-lattice construction: start at maximum global
#' generalisation, evaluate each immediate specialization with a greedy
#' inference-channel suppression plan, and continue only when total information
#' loss improves. FCLA mode applies the construction within modal/nearest-neighbor
#' sequence clusters and uses the reference-relative attribute bound. The finite
#' oracle, cluster/tie rules and hybrid child selection are explicit variants;
#' they are NOT claimed as exact reproductions of FCLA Algorithm 3's score-based
#' child search or the original optimized miners. Full source-conformance review
#' remains necessary before calling these original HALT/FCLA implementations.
#' @param x Original private longitudinal_sequences.
#' @param k,L Identity and total QID-item knowledge bounds.
#' @param confidence Absolute posterior bound for halt mode.
#' @param beta Relative bound for fcla mode.
#' @param targets Explicit event-sensitive values; empty means identity only.
#' @param mode halt or fcla.
#' @param weights Public QID loss weights, summing to one.
#' @param max_patterns,max_nodes Finite budgets; exhausted searches fail closed.
#' @return Bounded-knowledge individual sequence release with complete original
#'   roster and exhaustive final verification; no DP or unqualified original-
#'   algorithm equivalence claim.
#' @export
anonymize_hybrid_sequences <- function(x,k=5L,L=2L,confidence=.8,beta=.5,targets=character(),
    mode=c("halt","fcla"),weights=NULL,max_patterns=10000L,max_nodes=1000L) {
  mode<-match.arg(mode);if(!inherits(x,"la_sequence_data")||isTRUE(x$generalized)) stop("Require original leaf-coded sequences.")
  x<-longitudinal_sequences(x$data,x$subjects,x$hierarchies,x$sensitive)
  scalar(k,"k",2,TRUE,FALSE);scalar(L,"L",1,TRUE,FALSE);scalar(max_nodes,"max_nodes",1,TRUE,FALSE)
  if(nrow(x$subjects)<k) stop("Cohort size below k.")
  if(!is.character(targets)||anyNA(targets)||anyDuplicated(targets)||
    (length(targets)&&is.null(x$sensitive))) stop("Declare sensitive targets explicitly.")
  hs<-x$hierarchies
  if(is.null(weights)) weights<-rep(1/length(hs),length(hs))
  if(!is.numeric(weights)||length(weights)!=length(hs)||any(!is.finite(weights))||any(weights<0)||abs(sum(weights)-1)>1e-10)
    stop("Invalid public QID loss weights.")
  if(mode=="halt") {scalar(confidence,"confidence");if(confidence>1) stop("confidence must be <= 1.");beta<-NULL} else {
    scalar(beta,"beta",0,strict=FALSE);confidence<-NULL
  }
  prior<-if(length(targets)) vapply(targets,function(s) mean(vapply(x$subjects$id,function(id)
    any(x$data[[x$sensitive]][x$data$id==id]==s),logical(1))),numeric(1)) else numeric()
  subsets<-list(x$subjects$id)
  if(mode=="fcla") {
    # Private clustering only; original rows are used for each hybrid plan.
    parts<-lapply(x$subjects$id,function(id) sequence_cluster(x,id));n<-length(parts)
    distances<-matrix(0,n,n)
    if(n>1) for(i in 1:(n-1L)) for(j in (i+1L):n) {
      distances[i,j]<-distances[j,i]<-align_hierarchy_sequences(parts[[i]]$representation,
        parts[[j]]$representation,hs,weights)$cost
    }
    remaining<-seq_len(n);subsets<-list()
    while(length(remaining)>=2L*k) {
      medoid<-remaining[which.min(rowSums(distances[remaining,remaining,drop=FALSE]))]
      anchor<-remaining[which.max(distances[medoid,remaining])]
      group<-remaining[order(distances[anchor,remaining],remaining)][seq_len(k)]
      subsets<-c(subsets,list(x$subjects$id[group]));remaining<-setdiff(remaining,group)
    }
    if(length(remaining)) subsets<-c(subsets,list(x$subjects$id[remaining]))
  }
  evaluated<-0L;outputs<-list()
  heights<-vapply(hs,function(h) max(lengths(h$ancestry))-1L,integer(1))
  for(ids in subsets) {
    local<-x;local$subjects<-x$subjects[x$subjects$id %in% ids,,drop=FALSE];local$data<-x$data[x$data$id %in% ids,,drop=FALSE]
    evaluate<-function(levels) {
      evaluated<<-evaluated+1L;if(evaluated>max_nodes) stop("Hybrid lattice budget exhausted; no release returned.")
      hybrid_suppression_plan(local,levels,k,L,confidence,beta,targets,prior,weights,max_patterns)
    }
    best<-evaluate(heights)
    repeat {
      expandable<-which(best$levels>0L);if(!length(expandable)) break
      children<-lapply(expandable,function(q) {v<-best$levels;v[q]<-v[q]-1L;evaluate(v)})
      costs<-vapply(children,`[[`,numeric(1),"cost");candidate<-children[[which.min(costs)]]
      if(candidate$cost>=best$cost-1e-12) break
      best<-candidate
    }
    outputs<-c(outputs,list(best$data))
  }
  data<-do.call(rbind,outputs);rownames(data)<-NULL
  out<-key_sequence_release(x,data,paste0(mode,"_finite_oracle_variant"),
    list(k=k,L=L,confidence=confidence,beta=beta,targets=targets,prior=prior,
      scope="Bounded positive generalized QID-item knowledge and declared event-sensitive targets only; no DP"),
    list(weights=weights,variant="Exact oracle; greedy minimum-total-loss child search; medoid/farthest FCLA partition",
      original_algorithm_equivalence=FALSE))
  out$verification<-audit_longitudinal_knowledge(out,max_patterns=max_patterns)
  if(!out$verification$passed) stop("Final generalized knowledge audit failed.")
  out
}
