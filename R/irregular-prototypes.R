#' Microaggregate native irregular histories with observed prototypes
#'
#' Groups complete people using MDAV on numerical history features and emits a
#' within-group feature medoid's entire observed time/value history for every
#' group member. No interpolation is applied. The representative is an observed
#' person's history, so exact exemplar disclosure and membership leakage remain
#' possible. This is a prototype extension of microaggregation, not LDA and not a
#' claim of a newly published algorithm. The checked contract is complete emitted
#' history k multiplicity only. There is no DP, attribute or repeated-release
#' guarantee and no guarantee of preserving population moments or visit counts.
#' @param x Numeric irregular la_data; one biomarker per history.
#' @param k Minimum group size, at least two.
#' @param features Temporal visit/value-bin features or summary-only ablation.
#' @param time_breaks Fixed increasing finite bin boundaries covering all times.
#' @param return_audit Return separate PRIVATE source groups when TRUE.
#' @return An irregular la_release, or a separate release/audit list.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:8,each=3),time=rep(c(0,.3,1),8),value=1:24)
#' anonymize_irregular_prototypes(la_data(d,"irregular"),k=2)
anonymize_irregular_prototypes <- function(x,k=5L,features=c('temporal','summary'),
                                          time_breaks=seq(0,1,length.out=9),return_audit=FALSE) {
 x<-assert_data(x,'irregular');scalar(k,'k',2,TRUE,FALSE);features<-match.arg(features)
 if(!is.logical(return_audit)||length(return_audit)!=1||is.na(return_audit)) stop('return_audit must be TRUE or FALSE.')
 if(!is.numeric(time_breaks)||is.complex(time_breaks)||length(time_breaks)<2||any(!is.finite(time_breaks))||is.unsorted(time_breaks,strictly=TRUE)) stop('Provide finite increasing time_breaks.')
 if(min(x$data$time)<min(time_breaks)||max(x$data$time)>max(time_breaks)) stop('All times must be covered by time_breaks.')
 parts<-split(x$data,x$data$id);n<-length(parts);if(k>n) stop('k exceeds cohort size.')
 f<-t(vapply(parts,function(p) la_irregular_prototype_features(p,time_breaks,features),
             numeric(9L+if(features=='temporal') 2L*(length(time_breaks)-1L) else 0L)))
 scale<-apply(f,2,stats::sd);scale[!is.finite(scale)|scale<1e-10]<-1
 f<-sweep(f,2,scale,'/');groups<-la_prototype_mdav_groups(f,k)
 out<-origins<-list();idx<-0L
 for(g in groups) {
  distance<-as.matrix(stats::dist(f[g,,drop=FALSE]))
  representative<-g[which.min(rowSums(distance^2))]
  for(j in g) {idx<-idx+1L;p<-parts[[representative]];p$id<-paste0('r',idx)
   out[[idx]]<-p;origins[[idx]]<-names(parts)[g]}
 }
 # Re-key histories independently of input/group order. No source ID map emitted.
 permutation<-sample.int(n);out<-out[permutation];origins<-origins[permutation]
 for(j in seq_len(n)) out[[j]]$id<-paste0('r',j)
 names(origins)<-paste0('r',seq_len(n))
 r<-release(do.call(rbind,out),'irregular','native_irregular_prototype_microaggregation',
  list(k=k,scope='Complete emitted-history k multiplicity only; observed exemplar disclosure possible; no DP/attribute/repeated-release guarantee'),
  list(k=k,features=features,time_breaks=time_breaks,representative='within-group feature medoid',construction='MDAV prototype extension; not LDA'))
 if(audit_signatures(r)$minimum_multiplicity<k) stop('Independent emitted-history k check failed.')
 if(return_audit) return(list(release=r,audit=list(origins=origins,scope='PRIVATE source groups; do not release')))
 r
}

la_irregular_prototype_features <- function(p,breaks,features) {
 gap<-diff(p$time);if(!length(gap)) gap<-0
 centered<-p$time-mean(p$time);den<-sum(centered^2)
 slope<-if(den>0) sum(centered*(p$value-mean(p$value)))/den else 0
 base<-c(log1p(nrow(p)),mean(p$value),if(nrow(p)>1) stats::sd(p$value) else 0,
         min(p$time),max(p$time),slope,stats::quantile(gap,c(.25,.5,.75),names=FALSE))
 if(features=='summary') return(base)
 b<-findInterval(p$time,breaks,rightmost.closed=TRUE,all.inside=TRUE)
 counts<-tabulate(b,nbins=length(breaks)-1L)
 sums<-vapply(seq_along(counts),function(j) sum(p$value[b==j]),numeric(1))
 c(base,log1p(counts),sums/pmax(1,counts))
}

la_prototype_mdav_groups <- function(f,k) {
 remaining<-seq_len(nrow(f));groups<-list()
 near<-function(a,ids) ids[order(rowSums(sweep(f[ids,,drop=FALSE],2,f[a,])^2),ids)][seq_len(k)]
 while(length(remaining)>=3*k) {
  a<-remaining[which.max(rowSums(sweep(f[remaining,,drop=FALSE],2,colMeans(f[remaining,,drop=FALSE]))^2))]
  b<-remaining[which.max(rowSums(sweep(f[remaining,,drop=FALSE],2,f[a,])^2))]
  ga<-near(a,remaining);remaining<-setdiff(remaining,ga)
  if(!b%in%remaining) b<-remaining[1]
  gb<-near(b,remaining);remaining<-setdiff(remaining,gb);groups<-c(groups,list(ga,gb))
 }
 if(length(remaining)>=2*k) {
  a<-remaining[which.max(rowSums(sweep(f[remaining,,drop=FALSE],2,colMeans(f[remaining,,drop=FALSE]))^2))]
  ga<-near(a,remaining);groups<-c(groups,list(ga));remaining<-setdiff(remaining,ga)
 }
 groups<-c(groups,list(remaining));stopifnot(all(lengths(groups)>=k))
 groups
}
