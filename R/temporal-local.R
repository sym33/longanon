# Maximum-weight nondecreasing endpoint chain through all mandatory events.
# Virtual endpoints and forbidden jumps over a mandatory position give a DAG
# longest-path problem. This repairs order inference with minimum deletion cost
# in EACH case, conditional on the original interval partition.
la_temporal_chain <- function(e,mandatory,cost) {
 n<-nrow(e);lo<-c(-Inf,e$time_lower,Inf);hi<-c(-Inf,e$time_upper,Inf)
 required<-c(FALSE,mandatory,FALSE);prefix<-cumsum(required);weight<-c(0,cost,0)
 score<-rep(-Inf,n+2L);score[1L]<-0;previous<-rep(NA_integer_,n+2L)
 for(j in seq.int(2L,n+2L)) {
  candidates<-seq_len(j-1L)
  allowed<-lo[candidates]<=lo[j]&hi[candidates]<=hi[j]&prefix[j-1L]-prefix[candidates]==0
  candidates<-candidates[allowed&is.finite(score[candidates])]
  if(length(candidates)) {i<-candidates[which.max(score[candidates])];score[j]<-score[i]+weight[j];previous[j]<-i}
 }
 if(!is.finite(score[n+2L])) return(NULL)
 path<-integer();j<-previous[n+2L]
 while(j>1L) {path<-c(j-1L,path);j<-previous[j]}
 path
}

# Minimum-cost event deletions eliminating every occurrence of one L<=2 pattern
# in a single case. For distinct tokens, a pair-free sequence has all second
# tokens before all first tokens. Enumerating the separating cut is complete.
la_temporal_local_cut <- function(index,tokens,pattern,mandatory,cost) {
 t<-tokens[index];n<-length(t);a<-which(t==pattern[1L])
 if(length(pattern)==1L) {
  if(any(mandatory[index[a]])) return(NULL)
  return(index[a])
 }
 b<-which(t==pattern[2L])
 if(pattern[1L]==pattern[2L]) {
  if(length(a)<2L) return(integer())
  fixed<-a[mandatory[index[a]]]
  if(length(fixed)>1L) return(NULL)
  keep<-if(length(fixed)) fixed else a[which.max(cost[index[a]])]
  return(index[setdiff(a,keep)])
 }
 if(!length(a)||!length(b)||min(a)>=max(b)) return(integer())
 ca<-c(0,cumsum(ifelse(t==pattern[1L],cost[index],0)))
 cb<-c(rev(cumsum(rev(ifelse(t==pattern[2L],cost[index],0)))),0)
 ma<-c(0,cumsum(t==pattern[1L]&mandatory[index]))
 mb<-c(rev(cumsum(rev(t==pattern[2L]&mandatory[index]))),0)
 value<-ca+cb;value[ma+mb>0]<-Inf
 if(all(!is.finite(value))) return(NULL)
 cut<-which.min(value)-1L
 index[c(a[a<=cut],b[b>cut])]
}

la_temporal_local_suppress <- function(y,k,L,confidence,preserve,weights,max_patterns,timeout) {
 start<-proc.time()[['elapsed']];e<-y$events;tok<-la_temporal_tokens(e)$tokens
 mandatory<-e$event%in%preserve;cost<-as.numeric(weights[e$event]);keep<-rep(TRUE,nrow(e))
 cases<-lapply(y$subjects$id,function(id) which(e$id==id));order_removed<-0L
 # Preserved-only patterns cannot change under any permitted event deletions.
 # Check them first, avoiding expensive mining of an already impossible fixed
 # fine grid and distinguishing infeasibility from an enumeration budget limit.
 required<-enumerate_sequence_support(lapply(cases,function(index) tok[index[mandatory[index]]]),max_patterns,max_length=L)
 categories<-match(y$subjects$sensitive,unique(y$subjects$sensitive))
 impossible<-vapply(required$supports,function(ids) length(ids)<k||max(tabulate(categories[ids]))/length(ids)>confidence,logical(1))
 if(any(impossible)) stop('Preservation conflicts with joint knowledge in the selected partition; preserved-only patterns are unsafe.')
 for(i in seq_along(cases)) {
  index<-cases[[i]]
  if(!length(index)) next
  chain<-la_temporal_chain(e[index,,drop=FALSE],mandatory[index],cost[index])
  if(is.null(chain)) stop('Preservation conflicts with joint knowledge in the selected partition; mandatory endpoint order is infeasible.')
  removed<-setdiff(index,index[chain]);keep[removed]<-FALSE;order_removed<-order_removed+length(removed);cases[[i]]<-index[chain]
 }
 rounds<-0L;patterns_removed<-0L;levels<-unique(y$subjects$sensitive);category<-match(y$subjects$sensitive,levels)
 contains<-function(index,p) {
  t<-tok[index];a<-which(t==p[1L])
  if(length(p)==1L) return(length(a)>0L)
  if(p[1L]==p[2L]) return(length(a)>1L)
  b<-which(t==p[2L]);length(a)>0L&&length(b)>0L&&min(a)<max(b)
 }
 repeat {
  if(proc.time()[['elapsed']]-start>timeout) stop('Local temporal repair time budget exhausted; no release returned.')
  scan<-enumerate_sequence_support(lapply(cases,function(index) tok[index]),max_patterns,max_length=L)
  bad<-vapply(scan$supports,function(ids) length(ids)<k||max(tabulate(category[ids],nbins=length(levels)))/length(ids)>confidence,logical(1))
  if(!any(bad)) break
  rounds<-rounds+1L;before<-sum(keep)
  order_patterns<-which(bad)[order(lengths(scan$patterns)[bad],lengths(scan$supports)[bad])]
  for(j in order_patterns) {
   if(proc.time()[['elapsed']]-start>timeout) stop('Local temporal repair time budget exhausted; no release returned.')
   p<-scan$patterns[[j]];ids<-scan$supports[[j]]
   ids<-ids[vapply(cases[ids],contains,logical(1),p=p)]
   if(!length(ids)) next
   # Earlier deletions may already have restored the attribute ceiling.
   if(length(ids)>=k&&max(tabulate(category[ids],nbins=length(levels)))/length(ids)<=confidence) next
   for(i in ids) {
    removed<-la_temporal_local_cut(cases[[i]],tok,p,mandatory,cost)
    if(is.null(removed)) stop('Preservation conflicts with joint knowledge in the selected partition; an unsafe preserved pattern cannot be removed.')
    keep[removed]<-FALSE;cases[[i]]<-cases[[i]][!cases[[i]]%in%removed]
   }
   patterns_removed<-patterns_removed+1L
  }
  if(sum(keep)>=before) stop('Local temporal repair made no progress; no release returned.')
 }
 list(keep=keep,objective=sum(cost[!keep]),solver='Local greedy pattern elimination; per-case exact chain/cuts; no global optimum',
  violating_patterns=patterns_removed,order_constraints=order_removed,rounds=rounds,
  removed_cells=data.frame())
}
