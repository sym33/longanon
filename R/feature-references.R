#' Apply sdcMicro to matched trajectory features and emit full-curve centroids
#'
#' Fits actual sdcMicro MDAV on values, centered values, slopes or publicly
#' smoothed slopes. Feature centroids determine source groups; the output is the
#' mean complete original curve in each group, not a derivative-only release and
#' not a reconstruction with private person-specific offsets. Equal external
#' feature centroids are coalesced into a common source group. This is an explicit
#' adapter convention and can merge unidentifiable external groups. It verifies
#' complete emitted-history k multiplicity only; no membership, attribute or DP
#' guarantee is inferred. Feature-aware general methods are necessary controls
#' when evaluating a specialised temporal distance.
#' @param x Numeric la_data with one identical grid per person.
#' @param k Minimum group size, at least two.
#' @param features Values, centered values, slopes, or smoothed_slopes.
#' @param bandwidth Public Gaussian smoothing bandwidth, positive in time units.
#' @param return_audit Return PRIVATE source groups separately when TRUE.
#' @return A la_release or separate release/audit list.
#' @export
#' @examples
#' if(requireNamespace("sdcMicro",quietly=TRUE)) {
#'   z <- simulate_longitudinal_control("regular",n=12)
#'   anonymize_sdc_features(la_data(z$data,"regular"),k=3,features="slopes")
#' }
anonymize_sdc_features <- function(x,k=5L,
 features=c('values','centered','slopes','smoothed_slopes'),bandwidth=.05,return_audit=FALSE) {
 x<-assert_data(x,c('regular','irregular'));scalar(k,'k',2,TRUE,FALSE);features<-match.arg(features)
 scalar(bandwidth,'bandwidth')
 if(!is.logical(return_audit)||length(return_audit)!=1||is.na(return_audit)) stop('return_audit must be TRUE or FALSE.')
 if(!requireNamespace('sdcMicro',quietly=TRUE)) stop('Install sdcMicro for the actual feature reference.')
 p<-split(x$data,x$data$id);grid<-p[[1]]$time;n<-length(p)
 if(k>n||length(grid)<2||!all(vapply(p,function(d) identical(d$time,grid),logical(1)))) stop('Require k<=n and one identical grid with at least two points.')
 m<-do.call(rbind,lapply(p,`[[`,'value'));f<-m
 if(features=='centered') f<-m-rowMeans(m)
 if(features=='smoothed_slopes') {
  w<-exp(-.5*(outer(grid,grid,'-')/bandwidth)^2);w<-w/rowSums(w);f<-m%*%t(w)
 }
 if(features%in%c('slopes','smoothed_slopes')) f<-sweep(f[,-1,drop=FALSE]-f[,-ncol(f),drop=FALSE],2,diff(grid),'/')
 if(any(!is.finite(f))||any(f== -999)) stop('Invalid/overflowed features or external -999 missing sentinel; rescale explicitly.')
 fit<-sdcMicro::microaggregation(as.data.frame(f),aggr=k,method='mdav');mx<-as.matrix(fit$mx)
 if(!identical(dim(mx),dim(f))||any(!is.finite(mx))) stop('Invalid external feature output.')
 keys<-apply(mx,1,function(v) paste(as.integer(serialize(as.numeric(v),NULL,version=2)),collapse=','))
 groups<-lapply(seq_len(n),function(i) which(keys==keys[i]));if(any(lengths(groups)<k)) stop('External feature group smaller than k.')
 out<-t(vapply(groups,function(g) colMeans(m[g,,drop=FALSE]),numeric(ncol(m))))
 if(any(!is.finite(out))) stop('Full-curve centroid overflow.')
 permutation<-sample.int(n);out<-out[permutation,,drop=FALSE]
 d<-data.frame(id=rep(paste0('r',seq_len(n)),each=length(grid)),time=rep(grid,n),value=as.vector(t(out)))
 r<-release(d,x$type,'sdcMicro_feature_mdav',
  list(k=k,scope='Complete emitted-history k only; no membership/attribute/DP guarantee'),
  list(features=features,k=k,bandwidth=if(features=='smoothed_slopes') bandwidth else NULL,
       external_package='sdcMicro',external_version=as.character(utils::packageVersion('sdcMicro')),
       reconstruction='Raw complete-curve group means; equal feature-centroid groups coalesced'))
 if(audit_signatures(r)$minimum_multiplicity<k) stop('Full emitted-history verification failed.')
 if(return_audit) {
  origins<-lapply(groups[permutation],function(g) names(p)[g]);names(origins)<-paste0('r',seq_len(n))
  return(list(release=r,audit=list(origins=origins,scope='PRIVATE source sets; never release')))
 }
 r
}
