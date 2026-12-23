la_integer_query <- function(values,bounds,resolution,n,epsilon) {
 scalar(resolution,'resolution')
 if(!is.numeric(bounds)||length(bounds)!=2L||any(!is.finite(bounds))||bounds[2L]<=bounds[1L]||max(abs(bounds))>1e9) stop('Declare finite public contribution bounds.')
 scalar(n,'public_n',2,TRUE,FALSE)
 if(length(values)!=n||any(!is.finite(values))) stop('Input must match the fixed public roster.')
 if(resolution<256*.Machine$double.eps*max(1,abs(bounds))) stop('Resolution is too small for declared floating-point units.')
 diameter<-ceiling(diff(bounds)/resolution)
 if(diameter<1||diameter>1e9||n*diameter>=2^51) stop('Integer query allocation exceeds exact-transport bounds; rescale public units.')
 value<-pmax(bounds[1L],pmin(bounds[2L],values))
 encoded<-pmax(0,pmin(diameter,floor((value-bounds[1L])/resolution+.5)))
 guard<-64*.Machine$double.eps*max(1,abs(bounds),diameter*resolution)
 list(sum=sum(encoded),diameter=diameter,public_n=n,epsilon=epsilon,
  resolution=resolution,offset=bounds[1L],range=diff(bounds),quantization_bound=resolution/2+guard)
}

la_opendp_integer <- function(queries,epsilon,python,module_path,allow_contrib) {
 if(!isTRUE(allow_contrib)) stop('OpenDP requires explicit allow_contrib=TRUE; no unreviewed opt-in or seeded-noise fallback is substituted.')
 if(!requireNamespace('jsonlite',quietly=TRUE)) stop('Install jsonlite for local OpenDP transport.')
 if(!is.character(python)||length(python)!=1L||is.na(python)||!nzchar(python)) stop('Provide a local Python executable with OpenDP.')
 if(!is.null(module_path)&&(!is.character(module_path)||length(module_path)!=1L||!dir.exists(module_path))) stop('module_path must be a local OpenDP directory.')
 helper<-system.file('python','opendp_integer_queries.py',package='longanon')
 if(!nzchar(helper)) stop('Installed OpenDP helper is missing.')
 input<-tempfile('longanon-private-in-',fileext='.json');output<-tempfile('longanon-private-out-',fileext='.json');errors<-tempfile('longanon-private-errors-')
 on.exit(unlink(c(input,output,errors)),add=TRUE)
 file.create(input);Sys.chmod(input,'0600')
 payload<-lapply(queries,function(q) q[c('sum','diameter','public_n','epsilon')])
 jsonlite::write_json(list(queries=payload,epsilon=epsilon,allow_contrib=TRUE),input,auto_unbox=TRUE,digits=NA)
 env<-if(is.null(module_path)) character() else paste0('PYTHONPATH=',shQuote(normalizePath(module_path)))
 status<-system2(python,shQuote(helper),stdin=input,stdout=output,stderr=errors,env=env)
 if(status!=0L) stop('Local bounded-query backend failed; private transport/error files removed; no release returned.')
 result<-jsonlite::fromJSON(output)
 if(!isTRUE(result$relation_checked)||!is.data.frame(result$queries)||nrow(result$queries)!=length(queries)||
   any(!result$queries$relation_checked)||any(!is.finite(result$queries$value))||
   !is.finite(result$checked_epsilon)||result$checked_epsilon>epsilon) stop('Invalid checked backend response; no release returned.')
 result
}

#' Release selected longitudinal estimates with whole-unit DP and honest intervals
#'
#' Computes ONE bounded contribution per original unit/component before noise.
#' Public fixed cohort/group counts define replace-one adjacency: an entire
#' unit (including its private identifier/history) can be replaced within its stratum. Add/remove membership,
#' changes of group counts/roles and unreported prior releases are outside
#' this contract. This releases ANALYSIS RESULTS, not anonymous point histories.
#'
#' Integer quantization bounds each complete unit's contribution. Actual local
#' OpenDP integer Laplace primitives check their component relations; basic
#' sequential composition allocates the total budget across all components,
#' including both groups and both censoring endpoints. No R-seeded noise fallback.
#' OpenDP contrib must be explicitly enabled. Integration/input assumptions and
#' private failure channels are not certified as a hardened release service.
#'
#' Joint confidence intervals combine a conservative discrete-noise tail bound,
#' public quantization error and Hoeffding bounds across independent original
#' units. Completion yields a population PARTIAL-identification confidence set,
#' without assuming independent censoring. Known-design means need correctly
#' specified positive sequential observation probabilities; fitted weights,
#' arbitrary MNAR and unsupported tails are not solved by clipping.
#' @param x Private native history.
#' @param estimands Public longitudinal_estimand definitions.
#' @param epsilon Total positive pure-DP budget for this complete call.
#' @param public_n Public fixed unit count, or complete named group counts for
#'   contrast definitions. Every definition in one call uses the same partition.
#' @param confidence Joint confidence across this call's estimands, in (0,1).
#' @param resolution Public quantization step of unit contributions.
#' @param python,module_path Local Python executable and optional OpenDP path.
#' @param allow_contrib Explicit OpenDP feature opt-in, default FALSE.
#' @param aggregation For a group contrast, direct combines centered weighted
#'   unit scores BEFORE noise; separate retains two independently protected
#'   group means as a richer reference output. Ungrouped estimands are unchanged.
#' @return Public la_analysis_release: estimates, checked component metadata,
#'   public definitions and assurance boundaries. No original estimates,
#'   contributions, fitted weights, source identifiers or private audits.
#' @export
release_longitudinal_estimates <- function(x,estimands,epsilon,public_n,
 confidence=.95,resolution=1e-4,python=Sys.which('python3'),module_path=NULL,allow_contrib=FALSE,
 aggregation=c('direct','separate')) {
 aggregation<-match.arg(aggregation)
 specs<-la_estimands(estimands)
 p<-if(aggregation=='direct'&&!is.null(specs[[1L]]$group)) la_prepare_direct_contrast(x,specs,epsilon,public_n,confidence,resolution) else
  la_prepare_estimates(x,specs,epsilon,public_n,confidence,resolution)
 raw<-la_opendp_integer(p$queries,epsilon,python,module_path,allow_contrib)
 result<-do.call(la_assemble_estimates,c(p,list(raw=raw)))
 audit_longitudinal_estimates(result)
 result
}

la_prepare_estimates <- function(x,estimands,epsilon,public_n,confidence=.95,resolution=1e-4) {
 scalar(epsilon,'epsilon');scalar(confidence,'confidence');scalar(resolution,'resolution')
 if(confidence>=1) stop('Confidence must be below one.')
 specs<-la_estimands(estimands);scores<-longitudinal_contributions(x,specs)
 contrast<-specs[[1L]]$contrast;group<-specs[[1L]]$group
 if(any(!vapply(specs,function(t) identical(t$group,group)&&identical(t$contrast,contrast),logical(1)))) stop('One release must use one fixed public group partition.')
 if(is.null(group)) {
  if(length(public_n)!=1L||!is.null(names(public_n))) stop('Ungrouped release requires one unnamed public count.')
  ns<-c(all=public_n);levels<-'all'
 } else {
  if(is.null(names(public_n))||anyDuplicated(names(public_n))||!setequal(names(public_n),contrast)) stop('Provide the two complete named public group counts.')
  ns<-public_n[contrast];levels<-contrast
 }
 for(n in ns) scalar(n,'public_n',2,TRUE,FALSE)
 Q<-sum(vapply(scores,function(s) ncol(s$values),integer(1)))*length(levels)
 # Leave a public rounding reserve in component allocation.
 allocation<-epsilon/Q*(1-1e-12);queries<-list();index<-list();j<-0L
 for(name in names(specs)) for(level in levels) for(component in colnames(scores[[name]]$values)) {
  s<-scores[[name]];at<-s$groups==level
  if(sum(at)!=ns[level]) stop('Private input does not match the declared fixed public stratum roster; no release returned.')
  j<-j+1L;queries[[j]]<-la_integer_query(s$values[at,component],s$bounds,resolution,unname(ns[level]),allocation)
  index[[j]]<-data.frame(task=name,stratum=level,component=component,public_n=unname(ns[level]))
 }
 scores<-lapply(scores,function(s) list(bounds=s$bounds,target=s$target,reference=lapply(levels,function(level) colMeans(s$values[s$groups==level,,drop=FALSE]))))
 list(specs=specs,scores=scores,index=index,queries=queries,epsilon=epsilon,public_n=public_n,confidence=confidence,resolution=resolution,time_unit=x$time_unit,group=group,contrast=contrast,levels=levels)
}

la_assemble_estimates <- function(specs,scores,index,queries,epsilon,public_n,confidence,resolution,time_unit,group,contrast,levels,raw,aggregation='separate') {
 Q<-length(queries)
 parts<-do.call(rbind,index);alpha<-(1-confidence)/2
 parts$estimate<-vapply(seq_len(Q),function(i) queries[[i]]$offset+resolution*raw$queries$value[i]/queries[[i]]$public_n,numeric(1))
 parts$noise_bound<-vapply(seq_len(Q),function(i) (ceiling(raw$queries$scale[i]*log(2*Q/alpha))+1)*resolution/queries[[i]]$public_n,numeric(1))
 parts$quantization_bound<-vapply(queries,`[[`,numeric(1),'quantization_bound')
 parts$sampling_bound<-vapply(queries,function(q) q$range*sqrt(log(2*Q/alpha)/(2*q$public_n)),numeric(1))
 parts$radius<-parts$noise_bound+parts$quantization_bound+parts$sampling_bound
 parts$checked_epsilon<-raw$queries$checked_epsilon
 parts$integer_diameter<-vapply(queries,`[[`,numeric(1),'diameter')
 parts$noise_scale<-raw$queries$scale
 rows<-lapply(names(specs),function(name) {
  t<-specs[[name]];p<-parts[parts$task==name,,drop=FALSE]
  bound<-scores[[name]]$bounds
  if(t$kind=='design_mean') domain<-t$value_bounds else if(t$kind=='completion') domain<-c(0,1) else domain<-bound
  if(aggregation=='direct') {
   if(t$kind=='completion') {
    lo<-p$estimate[p$component=='lower']-p$radius[p$component=='lower']
    hi<-p$estimate[p$component=='upper']+p$radius[p$component=='upper'];point<-NA_real_
    domain<-c(-1,1)
   } else {
    point<-p$estimate;lo<-point-p$radius;hi<-point+p$radius
    R<-if(t$kind=='change')2*diff(t$value_bounds) else diff(t$value_bounds)
    domain<-c(-R,R)
   }
  } else if(is.null(group)) {
   if(t$kind=='completion') {
    lo<-p$estimate[p$component=='lower']-p$radius[p$component=='lower']
    hi<-p$estimate[p$component=='upper']+p$radius[p$component=='upper'];point<-NA_real_
   } else {lo<-p$estimate-p$radius;hi<-p$estimate+p$radius;point<-p$estimate}
  } else {
   a<-p[p$stratum==contrast[1L],];b<-p[p$stratum==contrast[2L],]
   if(t$kind=='completion') {
    lo<-a$estimate[a$component=='lower']-a$radius[a$component=='lower']-b$estimate[b$component=='upper']-b$radius[b$component=='upper']
    hi<-a$estimate[a$component=='upper']+a$radius[a$component=='upper']-b$estimate[b$component=='lower']+b$radius[b$component=='lower'];point<-NA_real_
   } else {point<-a$estimate-b$estimate;lo<-point-a$radius-b$radius;hi<-point+a$radius+b$radius}
   domain<-c(domain[1L]-domain[2L],domain[2L]-domain[1L])
  }
  lo<-max(domain[1L],lo);hi<-min(domain[2L],hi)
  fallback<-lo>hi
  if(fallback) {lo<-domain[1L];hi<-domain[2L]}
  data.frame(task=name,estimate=point,lower=lo,upper=hi,confidence=confidence,
   interval_type=if(t$kind=='completion') 'population_partial_identification_confidence' else 'population_confidence',
   status=if(fallback) 'full_domain_noise_fallback' else 'ok',target=scores[[name]]$target,
   scope='Joint conservative sampling + mechanism + quantization uncertainty; independent original units and declared observation model')
 })
 result<-structure(list(estimates=do.call(rbind,rows),components=parts,estimands=specs,
  privacy=list(epsilon=epsilon,delta=0,checked_epsilon=raw$checked_epsilon,
   unit='whole_unit_replace_one_at_fixed_public_counts_within_strata',
   composition='Basic sequential composition across every component in this call; separate calls spend additional budget',
   assurance=paste0('OpenDP ',raw$opendp_version,' integer components relation checked; explicit contrib enabled; complete integration not independently security audited')),
  parameters=list(public_n=public_n,resolution=resolution,confidence=confidence,time_unit=time_unit,
   independence='Independent original units; all within-unit dependence retained in one contribution',
   output='Analysis results only, not individual synthetic or anonymous trajectories')),
  class='la_analysis_release')
 if(aggregation=='direct') result$parameters$aggregation<-'direct_contrast'
 result
}

#' Print public longitudinal analysis results
#' @param x Public la_analysis_release.
#' @param ... Unused.
#' @return Invisibly returns the input list of class `la_analysis_release`.
#'   The printed table shows each analysis estimate, interval and status,
#'   together with the release's privacy budget.
#' @export
print.la_analysis_release <- function(x,...) {
 cat('Longitudinal analysis release; total epsilon',x$privacy$epsilon,'; fixed public count replace-one contract\n')
 print(x$estimates[c('task','estimate','lower','upper','interval_type','status')],row.names=FALSE)
 invisible(x)
}
