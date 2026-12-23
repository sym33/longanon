#' Create private state for m-invariant serial publication
#'
#' One row per person per snapshot, immutable sensitive values, insertions and
#' deletions. This is not a mechanism for changing diagnoses or event rows.
#' State contains real identifiers and signatures; never publish or serialize it
#' alongside a release. Counterfeit generalisation follows Xiao/Tao's division,
#' balancing, eligible assignment and balanced splitting construction.
#' @param m Minimum number of distinct sensitive values per released group.
#' @param domains Named public numeric ranges, one per QID.
#' @param min_width Public positive minimum released interval widths.
#' @return PRIVATE state environment.
#' @export
serial_release_state <- function(m,domains,min_width=NULL) {
  scalar(m,"m",2,TRUE,FALSE)
  if(!is.list(domains)||!length(domains)||is.null(names(domains))||anyDuplicated(names(domains))||
    any(!nzchar(names(domains)))||any(names(domains) %in% c("id","sensitive"))) stop("Declare named public QID domains.")
  if(!all(vapply(domains,function(d) is.numeric(d)&&length(d)==2L&&all(is.finite(d))&&diff(d)>0,logical(1))))
    stop("Each public domain must be a finite increasing pair.")
  spans<-vapply(domains,diff,numeric(1))
  if(is.null(min_width)) min_width<-spans/100
  if(!is.numeric(min_width)||length(min_width)!=length(domains)||any(!is.finite(min_width))||
    any(min_width<=0|min_width>spans)) stop("Declare positive interval widths inside the public domains.")
  state<-new.env(parent=emptyenv());state$m<-m;state$domains<-domains;state$min_width<-min_width
  state$last_sensitive<-character();state$signatures<-list();state$seen<-character();state$version<-0L
  class(state)<-"la_serial_state";state
}
serial_eligible <- function(data,m) !nrow(data)||m*max(table(data$sensitive))<=nrow(data)
serial_signature_key <- function(values) paste(as.integer(serialize(sort(unique(values)),NULL,version=2)),collapse=",")

#' Publish the next m-invariant snapshot using counterfeit generalisation
#'
#' Uses published division/balancing/assignment phases. Balanced buckets are
#' recursively split by all QID dimensions and all balanced cut positions,
#' selecting minimum size-weighted normalized interval width. This public-domain
#' width normalization and deterministic tie rule are explicit conventions.
#' Counterfeits are indistinguishable in the data; the paper's auxiliary relation
#' reports their COUNT per group, never which row is artificial. Failures leave
#' private state unchanged. No DP or arbitrary external-knowledge guarantee.
#' @param state PRIVATE serial_release_state.
#' @param data Snapshot with exactly id, sensitive and declared numeric QIDs.
#' @param max_operations Finite balancing/assignment/split budget; fail closed.
#' @return Generalised data without original IDs, auxiliary counterfeit counts,
#'   and checked m-uniqueness/signature persistence. Synthetic corrections affect
#'   statistical analysis; use the auxiliary relation rather than ignoring them.
#' @references Xiao and Tao (2007), doi:10.1145/1247480.1247556.
#' @export
publish_serial_snapshot <- function(state,data,max_operations=100000L) {
  if(!inherits(state,"la_serial_state")||!is.environment(state)) stop("Expected private serial state.")
  scalar(max_operations,"max_operations",1,TRUE,FALSE)
  qids<-names(state$domains);columns<-c("id","sensitive",qids)
  if(!is.data.frame(data)||!setequal(names(data),columns)) stop("Declare exactly id, sensitive and state QID columns.")
  d<-data[columns];d$id<-as.character(d$id);d$sensitive<-as.character(d$sensitive)
  if(anyNA(d)||any(!nzchar(d$id))||any(!nzchar(d$sensitive))||anyDuplicated(d$id)||
    !all(vapply(d[qids],is.numeric,logical(1)))||any(!is.finite(as.matrix(d[qids])))) stop("Invalid one-person-per-row snapshot.")
  for(q in qids) if(any(d[[q]]<state$domains[[q]][1]|d[[q]]>state$domains[[q]][2])) stop("QID outside public domain.")
  persistent<-intersect(d$id,names(state$last_sensitive))
  if(any(d$sensitive[match(persistent,d$id)]!=state$last_sensitive[persistent])) stop("Sensitive changes are outside the m-invariance model.")
  if(any(d$id %in% setdiff(state$seen,names(state$last_sensitive)))) stop("Reusing a previously deleted identifier is outside the supported lifespan model.")
  new<-d[!d$id %in% persistent,,drop=FALSE];old<-d[d$id %in% persistent,,drop=FALSE]
  if(!serial_eligible(new,state$m)) stop("New snapshot insertions are not m-eligible; no publication or state change.")
  old$.fake<-rep(FALSE,nrow(old));new$.fake<-rep(FALSE,nrow(new));operations<-0L
  tick<-function() {operations<<-operations+1L;if(operations>max_operations) stop("Serial publication budget exhausted; state unchanged.")}
  buckets<-list();signatures<-list()
  for(id in old$id) {
    signature<-state$signatures[[id]];key<-serial_signature_key(signature)
    buckets[[key]]<-rbind(buckets[[key]],old[old$id==id,,drop=FALSE]);signatures[[key]]<-signature
  }
  # Balance existing signatures, consuming new tuples only if eligibility stays.
  for(key in names(buckets)) {
    signature<-signatures[[key]];b<-buckets[[key]]
    target<-max(table(factor(b$sensitive,levels=signature)))
    for(value in signature) while(sum(b$sensitive==value)<target) {
      tick();candidates<-which(new$sensitive==value);chosen<-NA_integer_
      if(length(candidates)) for(candidate in candidates) if(serial_eligible(new[-candidate,,drop=FALSE],state$m)) {
        chosen<-candidate;break
      }
      if(!is.na(chosen)) {b<-rbind(b,new[chosen,,drop=FALSE]);new<-new[-chosen,,drop=FALSE]} else {
        fake<-d[FALSE,,drop=FALSE];fake[1,]<-NA;fake$id<-NA_character_;fake$sensitive<-value
        fake$.fake<-TRUE;b<-rbind(b,fake)
      }
    }
    buckets[[key]]<-b
  }
  # Paper Figure 3: smallest feasible signature size, largest eligible removal.
  while(nrow(new)) {
    tick();counts<-sort(table(new$sensitive),decreasing=TRUE);values<-names(counts)
    selected<-NULL
    for(size in seq.int(state$m,length(values))) {
      signature<-values[seq_len(size)]
      for(amount in seq.int(min(counts[signature]),1L)) {
        tick();residual<-counts;residual[signature]<-residual[signature]-amount
        total<-sum(residual)
        if(total==0||state$m*max(residual)<=total) {selected<-list(signature=signature,amount=amount);break}
      }
      if(!is.null(selected)) break
    }
    if(is.null(selected)) stop("Eligible assignment failed; state unchanged.")
    signature<-selected$signature;key<-serial_signature_key(signature);chosen<-integer()
    for(value in signature) {
      indices<-which(new$sensitive==value)
      chosen<-c(chosen,indices[sample.int(length(indices),selected$amount)])
    }
    buckets[[key]]<-rbind(buckets[[key]],new[chosen,,drop=FALSE]);signatures[[key]]<-sort(signature)
    new<-new[-chosen,,drop=FALSE]
  }
  interval<-function(rows) {
    lower<-upper<-numeric(length(qids))
    for(j in seq_along(qids)) {
      q<-qids[j];v<-rows[[q]][!is.na(rows[[q]])]
      if(!length(v)) {lower[j]<-state$domains[[q]][1];upper[j]<-state$domains[[q]][2];next}
      lo<-min(v);hi<-max(v);width<-max(hi-lo,state$min_width[j]);middle<-lo+(hi-lo)/2
      low<-max(state$domains[[q]][1],middle-width/2)
      high<-min(state$domains[[q]][2],low+width);low<-high-width
      lower[j]<-low;upper[j]<-high
    }
    list(lower=lower,upper=upper)
  }
  width_loss<-function(rows) {v<-interval(rows);sum((v$upper-v$lower)/vapply(state$domains,diff,numeric(1)))*nrow(rows)}
  split_balanced<-function(rows,signature) {
    tick();per_value<-nrow(rows)/length(signature)
    if(per_value==1L) return(list(rows))
    best<-NULL;best_cost<-Inf
    for(q in qids) {
      ordered<-lapply(signature,function(s) {z<-which(rows$sensitive==s);z[order(rows[[q]][z],na.last=FALSE)]})
      for(cut in seq_len(per_value-1L)) {
        tick();left<-unlist(lapply(ordered,function(z) z[seq_len(cut)]),use.names=FALSE)
        a<-rows[left,,drop=FALSE];b<-rows[-left,,drop=FALSE];cost<-width_loss(a)+width_loss(b)
        if(cost<best_cost) {best<-list(a,b);best_cost<-cost}
      }
    }
    c(split_balanced(best[[1]],signature),split_balanced(best[[2]],signature))
  }
  groups<-list()
  for(key in names(buckets)) groups<-c(groups,split_balanced(buckets[[key]],signatures[[key]]))
  public<-list();auxiliary<-list();next_signatures<-list();real_ids<-character()
  group_keys<-if(length(groups)) paste0("g",sample.int(length(groups))) else character()
  for(i in seq_along(groups)) {
    rows<-groups[[i]];signature<-sort(rows$sensitive)
    if(length(signature)<state$m||anyDuplicated(signature)) stop("Independent m-uniqueness check failed; state unchanged.")
    real<-which(!rows$.fake);real_ids<-c(real_ids,rows$id[real])
    for(id in rows$id[real]) {
      if(id %in% persistent && !identical(sort(state$signatures[[id]]),signature)) stop("Signature persistence check failed; state unchanged.")
      next_signatures[[id]]<-signature
    }
    iv<-interval(rows);out<-data.frame(group_id=rep(group_keys[i],nrow(rows)),sensitive=rows$sensitive)
    for(j in seq_along(qids)) {out[[paste0(qids[j],"_lower")]]<-iv$lower[j];out[[paste0(qids[j],"_upper")]]<-iv$upper[j]}
    # Permute rows so fake placement/order is not exposed.
    public[[i]]<-out[sample.int(nrow(out)),,drop=FALSE]
    if(any(rows$.fake)) auxiliary[[length(auxiliary)+1L]]<-data.frame(group_id=group_keys[i],count=sum(rows$.fake))
  }
  if(!setequal(real_ids,d$id)||anyDuplicated(real_ids)) stop("Snapshot completeness check failed; state unchanged.")
  out<-if(length(public)) do.call(rbind,public) else data.frame(group_id=character(),sensitive=character())
  if(!length(public)) for(q in qids) {
    out[[paste0(q,"_lower")]]<-numeric();out[[paste0(q,"_upper")]]<-numeric()
  }
  aux<-if(length(auxiliary)) do.call(rbind,auxiliary) else data.frame(group_id=character(),count=integer())
  rownames(out)<-rownames(aux)<-NULL
  # Commit only after all independent release checks pass.
  state$last_sensitive<-stats::setNames(d$sensitive,d$id);state$signatures<-next_signatures
  state$seen<-union(state$seen,d$id);state$version<-state$version+1L
  list(data=out,counterfeit_counts=aux,version=state$version,method="m_invariant_counterfeit_generalisation",
    privacy=list(m=state$m,scope="m-uniqueness and persistent sensitive signatures under the original fixed-sensitive serial-publication model; not DP"),
    verification=list(m_unique=TRUE,persistent_signatures=TRUE),
    parameters=list(min_width=state$min_width,split_loss="size-weighted normalized interval width",
      counterfeit_row_identity_disclosed=FALSE))
}
