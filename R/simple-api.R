#' Anonymise numeric tables and typed longitudinal histories
#'
#' A common entry for explicitly typed regular curves, native irregular
#' measurements, event cohorts, numeric tables and observed paired intervals.
#' The typed route delegates to the established producer and its checked options.
#' Numeric tables release group centroids in original units. Interval products
#' contain endpoint/duration bounds; native measurements retain possible sets.
#' Source correspondence is kept separately from the default public product.
#'
#' With no sensitive column, confidence defaults to 1 (no attribute ceiling).
#' With a sensitive column it defaults to .8. Native input families declare
#' their own protection model. Actual whole curves, numeric/interval signatures,
#' measurement blocks or bounded event patterns are audited as appropriate.
#' Mixed/categorical tables and tables with explicit NA cells use joint sets;
#' complete numeric tables retain centroid output. Nonfinite observed numbers
#' require meaningful source values; no missing cell is imputed.
#' @section When to declare the question:
#' For regular curves and timed events, pass the question to [analyse_anon()]
#' after creating the product. For native measurements or table sets, pass
#' scalar definitions in `tasks` at construction so that the product includes
#' the required counts and extrema. [longanon-workflows] lists the supported
#' choices. With `return_audit = TRUE`, share only the returned `$release`.
#'
#' @param data Typed private history, for example from prepare_longitudinal(),
#'   numeric data.frame or private interval_cohort. For intervals a data.frame
#'   must contain a consistent sensitive category per unit.
#' @param id Optional ID column (unique per row for a numeric cross-section).
#' @param sensitive Optional sensitive-category column; never inferred.
#' @param variables Columns to protect; defaults to all columns except declared
#'   identifiers/sensitive category in a cross-section. Numeric, categorical,
#'   logical and explicit NA cells are supported; structured columns need an
#'   explicit atomic representation.
#' @param label,start,end All three column names select the interval route.
#' @param k Requested minimum support for the selected protection model.
#'   Regular curves and numeric tables count identical emitted profiles.
#'   Native sets and event products count compatible units as defined by
#'   their model. Use [audit_anonymized()] for the achieved support.
#' @param confidence Maximum sensitive-category share. The default is .8
#'   for events, native paired intervals and routes with a sensitive category,
#'   and 1 otherwise. A value of 1 places no limit on the category share.
#' @param method Method name from anonymize_options(type) for a typed history;
#'   range or actual optional mdav for numeric/paired-interval frames.
#' @param product Full interval release or compact synopsis; numeric tables
#'   support full only.
#' @param time_width,duration_width Interval outward rounding widths.
#' @param return_audit Include a separate PRIVATE source correspondence.
#' @param type NULL uses the declared class of a typed history, or selects
#'   numeric/paired-interval data-frame handling. Explicit regular, irregular,
#'   events remain available. Regular inputs are common-grid la_data;
#'   irregular inputs are native longitudinal_history; events use event_cohort.
#' @param tasks Declared longitudinal_task definitions for native or table sets.
#'   Categorical table questions use category_fraction; scalar sets need saved tasks.
#' @param breaks Public time partition for event histories.
#' @param control Named method-specific options, checked against the selected
#'   producer. Regular methods are euclidean (default), sts and mdav;
#'   irregular methods are farthest (default) and mdav; event methods are
#'   recurrent (default), fixed, adaptive and mdav. Mixed sets also accept
#'   mixed_metric (standardized_counts or native-only hellinger),
#'   max_dense_bytes (actual MDAV raw-table budget) and category_repair
#'   (auto, capacity, feasible_first or nearest). Auto uses native capacity
#'   construction when feasible, otherwise feasible-first merging.
#' @return Audited typed public product, or a separate release/audit bundle
#'   when explicitly requested. analyse_anon() reads every supported family.
#' @seealso [longanon-workflows], [anonymize_options()], [audit_anonymized()], [analyse_anon()], [compare_anon()]
#' @export
#' @examples
#' d <- data.frame(age=rep(20:27,each=2), income=seq_len(16),
#'                 sex=rep(c("a","b"),8))
#' a <- anonymize(d,variables=c("age","income"),sensitive="sex",k=4)
#' a
#' audit_anonymized(a)
#' head(extract_anon(a))
anonymize <- function(data,id=NULL,sensitive=NULL,variables=NULL,label=NULL,start=NULL,end=NULL,
 k=5L,confidence=NULL,method=c('range','mdav'),product=c('full','synopsis'),
 time_width=.1,duration_width=.1,return_audit=FALSE,
 type=NULL,tasks=NULL,breaks=NULL,control=list()) {
 # Simulation/example containers carry an already declared native schema.
 # Truth, estimands and design metadata are not part of the release input.
 if(is.list(data)&&!inherits(data,'la_clinical_history')&&inherits(data$data,'la_clinical_history'))data<-data$data
 if(is.null(type)) {
  if(inherits(data,'la_event_cohort'))type<-'events' else
  if(inherits(data,c('la_longitudinal_history','la_clinical_history')))type<-'irregular' else
  if(inherits(data,'la_data')) {
   if(identical(data$type,'regular'))type<-'regular' else
    stop('This point-only la_data needs roster and clock declarations. Use prepare_longitudinal() or longitudinal_history() for irregular measurements, or event_cohort(events, subjects) for events. See vignette("own-data", package="longanon").',call.=FALSE)
  }
 }
 if(!is.null(type)) {
  if(any(!vapply(list(id,sensitive,variables,label,start,end),is.null,logical(1)))||
   !missing(product)||!missing(time_width)||!missing(duration_width))
   stop('Typed histories declare their schema in the input. Supply method options in control.',call.=FALSE)
  return(la_anonymize_history(data,type,k,confidence,
   if(missing(method))NULL else method,tasks,breaks,control,return_audit))
 }
 if(!is.null(breaks))
  stop('Select type="regular", "irregular" or "events" for history tasks, breaks and control.',call.=FALSE)
 if(!is.list(control)||length(control)&&(is.null(names(control))||anyNA(names(control))||anyDuplicated(names(control))||
    any(!names(control)%in%c('mixed_metric','max_dense_bytes','category_repair'))))stop('Table control accepts uniquely named mixed_metric, max_dense_bytes and category_repair only.')
 method<-match.arg(method);product<-match.arg(product)
 if(is.null(confidence))confidence<-if(inherits(data,'la_interval_cohort')||!is.null(sensitive)).8 else 1
 scalar(k,'k',2,TRUE,FALSE);scalar(confidence,'confidence')
 if(confidence>1)stop('confidence must be at most 1.')
 if(!is.logical(return_audit)||length(return_audit)!=1L||is.na(return_audit))stop('Invalid audit flag.')
 if(inherits(data,'la_interval_cohort')) {
  if(length(control))stop('Mixed-feature control is not used by the observed-interval route.')
  if(!is.null(tasks))stop('Interval questions belong in analyse_anon(), not tasks at release construction.')
  if(any(!vapply(list(id,sensitive,variables,label,start,end),is.null,logical(1))))stop('Native interval_cohort already declares its columns.')
  r<-anonymize_interval_profiles(data,k,confidence,method,time_width=time_width,duration_width=duration_width,return_audit=return_audit)
  if(return_audit) {
   if(product=='synopsis')r$release<-interval_synopsis(r$release)
   return(r)
  }
  return(if(product=='synopsis')interval_synopsis(r) else r)
 }
 if(!is.data.frame(data)||!nrow(data)||anyDuplicated(names(data)))stop('data must be a nonempty data.frame with unique column names.',call.=FALSE)
 column<-function(n,role) {
  if(!is.character(n)||length(n)!=1L||is.na(n)||!nzchar(n))
   stop(sprintf("%s must name one column, for example %s = \"column_name\".",role,role),call.=FALSE)
  if(!n%in%names(data))stop(sprintf("Column '%s' supplied for %s was not found. Available columns: %s.",
   n,role,paste(names(data),collapse=', ')),call.=FALSE)
 }
 roles<-list(id=id,sensitive=sensitive,label=label,start=start,end=end)
 for(role in names(roles))if(!is.null(roles[[role]]))column(roles[[role]],role)
 if(!is.null(id)&&identical(id,sensitive))stop('Use different columns for id and sensitive. The input identifier is excluded from the public product.',call.=FALSE)
 if(!is.null(id)&&anyNA(data[[id]]))stop(sprintf("ID column '%s' has missing values; supply a complete unit identifier.",id),call.=FALSE)
 if(!is.null(sensitive)&&(anyNA(data[[sensitive]])||any(!nzchar(as.character(data[[sensitive]])))))stop(sprintf("Sensitive column '%s' must contain a nonempty category for every row.",sensitive),call.=FALSE)
 interval<-any(!vapply(list(label,start,end),is.null,logical(1)))
 if(interval) {
  if(length(control))stop('Mixed-feature control is not used by the observed-interval route.')
  if(!is.null(tasks))stop('Interval questions belong in analyse_anon(), not tasks at release construction.')
  if(is.null(id)||any(vapply(list(label,start,end),is.null,logical(1)))||!is.null(variables))stop('For observed intervals, supply id, label, start and end column names. Use variables only for one-row-per-unit numeric tables.',call.=FALSE)
  if(anyDuplicated(c(id,label,start,end,sensitive)))stop('Interval column roles must be distinct.')
  ids<-as.character(data[[id]]);u<-unique(ids)
  category<-if(is.null(sensitive))rep('unspecified',nrow(data)) else as.character(data[[sensitive]])
  if(any(vapply(split(category,ids),function(a)length(unique(a))!=1L,logical(1))))stop('The sensitive category changes within a unit. Supply one category per unit; rows must agree for each ID.',call.=FALSE)
  x<-interval_cohort(data.frame(id=ids,label=data[[label]],start=data[[start]],end=data[[end]]),
   data.frame(id=u,sensitive=category[match(u,ids)]))
  return(anonymize(x,k=k,confidence=confidence,method=method,product=product,
   time_width=time_width,duration_width=duration_width,return_audit=return_audit))
 }
 if(product!='full')stop('Use product="full" for numeric tables. product="synopsis" is the compact observed-interval format.',call.=FALSE)
 if(!is.null(id)&&(anyDuplicated(as.character(data[[id]]))||any(!nzchar(as.character(data[[id]])))))stop(sprintf("ID column '%s' must be unique and nonempty for a numeric table. Repeated interval records require label, start and end column names.",id),call.=FALSE)
 if(is.null(variables))variables<-setdiff(names(data),c(id,sensitive))
 if(is.character(variables)&&!anyNA(variables)) {
  missing<-setdiff(variables,names(data))
  if(length(missing))stop(sprintf('Unknown protected columns: %s. Available columns: %s.',
   paste(missing,collapse=', '),paste(names(data),collapse=', ')),call.=FALSE)
 }
 if(!is.character(variables)||!length(variables)||anyNA(variables)||anyDuplicated(variables)||
  !all(variables%in%names(data))||any(variables%in%c(id,sensitive,'.anon_id','.sensitive'))||
  (!is.null(sensitive)&&sensitive%in%c('.anon_id','.sensitive')))stop('variables must name distinct existing columns, excluding the ID, sensitive column and reserved names .anon_id/.sensitive.',call.=FALSE)
 nonnumeric<-variables[!vapply(data[variables],function(v)is.numeric(v)&&!inherits(v,c('Date','POSIXt','difftime'))&&!is.complex(v)&&is.null(dim(v)),logical(1))]
 missing_cells<-any(vapply(data[variables],anyNA,logical(1)))
 if(length(nonnumeric)||missing_cells||!is.null(tasks)||length(control))return(do.call(la_anonymize_table_sets,
  c(list(data=data,id=id,sensitive=sensitive,variables=variables,k=k,confidence=confidence,method=method,tasks=tasks,return_audit=return_audit),control)))
 incomplete<-vapply(data[variables],function(v)sum(!is.finite(v)),integer(1))
 if(any(incomplete))stop(sprintf('Missing or non-finite values in %s. Resolve these explicitly before anonymize(); rows are not automatically dropped or imputed.',
  paste(paste0(names(incomplete)[incomplete>0],' (',incomplete[incomplete>0],')'),collapse=', ')),call.=FALSE)
 if(k>nrow(data))stop(sprintf('k = %s requires at least %s units; this table has %s rows. Supply more units or choose k explicitly.',k,k,nrow(data)),call.=FALSE)
 f<-as.matrix(data[variables]);category<-if(is.null(sensitive))rep('unspecified',nrow(data)) else as.character(data[[sensitive]])
 share<-max(table(category))/length(category)
 if(share>confidence+1e-12)stop(sprintf('The largest sensitive category covers %.1f%% of this cohort, exceeding confidence = %.3g. Check the sensitive column and the requested protection; the cohort cannot meet this ceiling without changing those assumptions.',100*share,confidence),call.=FALSE)
 groups<-la_profile_groups(f,category,k,confidence,method)
 values<-matrix(NA_real_,nrow(f),ncol(f),dimnames=list(NULL,variables))
 for(g in groups)values[g,]<-matrix(rep(colMeans(f[g,,drop=FALSE]),each=length(g)),nrow=length(g))
 order<-sample.int(nrow(f))
 r<-structure(list(data=data.frame(.anon_id=paste0('r',seq_len(nrow(f))),.sensitive=category[order],
   as.data.frame(values[order,,drop=FALSE]),check.names=FALSE,row.names=NULL),
  parameters=list(variables=variables,sensitive_column=sensitive,method=method,
   external_version=if(method=='mdav')as.character(utils::packageVersion('sdcMicro')) else NULL),
  privacy=list(k=k,confidence=confidence,model='Complete numeric-profile multiplicity and category composition; not DP or membership')),
  class='la_tabular_release')
 if(!audit_anonymized(r)$passed)stop('Actual numeric-profile audit failed.')
 if(return_audit)return(list(release=r,audit=list(source=data[unique(c(id,sensitive,variables))],
  groups=groups,subject_map=data.frame(source_row=order,released_id=r$data$.anon_id),
  scope='PRIVATE numeric source correspondence; never publish')))
 r
}

#' Audit the actual public output of anonymize
#'
#' Recalculate the property of the emitted object under its declared model.
#' Use `passed` to check the requested constraints and `minimum_support`
#' for the smallest supported candidate set. Where applicable the audit also
#' checks category shares. Read the reported scope before comparing results.
#' Assess membership, additional attacker knowledge and release composition
#' separately. A count of compatible candidates does not estimate a probability
#' of reidentification.
#'
#' @seealso [anonymize()], [compare_anon()], [longanon-workflows]
#' @param x Public numeric, regular-curve, measurement-set, temporal-event or
#'   paired-interval product.
#' @return Recomputed profile support, category composition and scope.
#' @export
audit_anonymized <- function(x) {
 if(inherits(x,'la_measurement_release'))return(audit_measurements(x))
 if(inherits(x,'la_temporal_index'))return(audit_temporal_events(la_expand_temporal_index(x)))
 if(inherits(x,'la_temporal_release'))return(audit_temporal_events(x))
 if(inherits(x,'la_release')) {
  x<-validate_release(x)
  if(!x$method%in%c('native_mdav_sts','native_mdav_euclidean','sdcMicro_mdav'))
   stop('Use the method-specific auditor for this point product.',call.=FALSE)
  a<-audit_signatures(x)
  return(list(complete=TRUE,passed=is.finite(a$minimum_multiplicity)&&a$minimum_multiplicity>=x$privacy$k,
   minimum_support=a$minimum_multiplicity,units=a$subjects,signatures=a$signatures,
   scope='Multiplicity of complete emitted time/value curves'))
 }
 if(inherits(x,'la_interval_envelope_release'))return(audit_interval_envelopes(x))
 if(inherits(x,'la_interval_synopsis'))return(audit_interval_synopsis(x))
 if(inherits(x,'la_interval_release'))return(audit_intervals(x))
 if(!inherits(x,'la_tabular_release')||!is.list(x)||!identical(names(x),c('data','parameters','privacy')))
  stop('Require a public anonymize() product; private bundles are rejected.')
 d<-x$data;p<-x$parameters;v<-x$privacy
 if(!is.list(p)||!identical(names(p),c('variables','sensitive_column','method','external_version'))||
  !is.character(p$variables)||!length(p$variables)||anyNA(p$variables)||anyDuplicated(p$variables)||
  any(p$variables%in%c('.anon_id','.sensitive'))||
  !is.character(p$method)||length(p$method)!=1L||!p$method%in%c('range','mdav')||
  !(is.null(p$external_version)||(is.character(p$external_version)&&length(p$external_version)==1L&&!is.na(p$external_version)&&nzchar(p$external_version)))||
  !(is.null(p$sensitive_column)||(is.character(p$sensitive_column)&&length(p$sensitive_column)==1L&&!is.na(p$sensitive_column)&&nzchar(p$sensitive_column)&&!p$sensitive_column%in%c('.anon_id','.sensitive',p$variables))))stop('Invalid numeric product metadata.')
 if(!is.data.frame(d)||!nrow(d)||!identical(names(d),c('.anon_id','.sensitive',p$variables))||anyNA(d)||
  !is.character(d$.anon_id)||!is.character(d$.sensitive)||anyDuplicated(d$.anon_id)||
  any(!nzchar(d$.anon_id))||any(!nzchar(d$.sensitive))||
  !all(vapply(d[p$variables],function(a)is.numeric(a)&&!is.complex(a)&&all(is.finite(a)),logical(1))))stop('Invalid public numeric payload.')
 if(!is.list(v)||!identical(names(v),c('k','confidence','model'))||
  !identical(v$model,'Complete numeric-profile multiplicity and category composition; not DP or membership'))stop('Invalid numeric protection metadata.')
 scalar(v$k,'k',2,TRUE,FALSE);scalar(v$confidence,'confidence');if(v$confidence>1)stop('Invalid category ceiling.')
 key<-apply(as.matrix(d[p$variables]),1,function(a)la_interval_key(as.numeric(a)))
 groups<-split(seq_len(nrow(d)),key);size<-lengths(groups)
 shares<-vapply(groups,function(g)max(table(d$.sensitive[g]))/length(g),numeric(1))
 list(complete=TRUE,passed=all(size>=v$k)&&all(shares<=v$confidence+1e-12),
  signatures=length(groups),minimum_support=min(size),maximum_sensitive_proportion=max(shares),
  scope='Actual complete numeric profile; conditional finite-roster category composition, not DP or membership')
}

#' Extract an audited public table
#'
#' Numeric products give centroids in the original variables and sensitive-column
#' name (when supplied). Interval products give endpoint bounds. Compact products
#' give a profile dictionary and anonymous roster; they have no paired endpoints.
#' Regular products give their time/value frame. Measurement sets and event
#' intervals retain their complete public object and clock metadata.
#' @param x Public product of anonymize.
#' @return Data frame, or dictionary/roster list for a compact synopsis.
#' @export
extract_anon <- function(x) {
 if(!audit_anonymized(x)$passed)stop('Public output fails audit.')
 if(inherits(x,'la_release'))return(x$data)
 if(inherits(x,c('la_measurement_release','la_temporal_release','la_temporal_index')))return(x)
 if(inherits(x,'la_tabular_release')) {
  d<-x$data
  if(is.null(x$parameters$sensitive_column))d$.sensitive<-NULL else names(d)[2]<-x$parameters$sensitive_column
  return(d)
 }
 if(inherits(x,'la_interval_synopsis'))return(list(subjects=x$subjects,profiles=x$profiles,subsets=x$subsets))
 x$intervals
}

#' @rdname extract_anon
#' @param row.names,optional,... Standard data-frame method arguments, unused.
#' @export
as.data.frame.la_tabular_release <- function(x,row.names=NULL,optional=FALSE,...)extract_anon(x)

#' Summarise actual public protection coordinates
#' @param object Public product.
#' @param ... Unused.
#' @return Recomputed public audit and basic product dimensions.
#' @export
summary.la_tabular_release <- function(object,...) {
 structure(list(units=nrow(object$data),variables=object$parameters$variables,method=object$parameters$method,
  audit=audit_anonymized(object),product='numeric_centroids',requested=object$privacy[c('k','confidence')]),class='la_anon_summary')
}

#' Print an anonymised numeric table without dumping records
#' @param x Public product.
#' @param ... Unused.
#' @return Invisibly x.
#' @export
print.la_tabular_release <- function(x,...) {
 print(summary(x))
 invisible(x)
}

#' Print an enriched interval release
#' @param x Public product.
#' @param ... Unused.
#' @return Invisibly x.
#' @export
print.la_interval_envelope_release <- function(x,...) {
 print(summary(x))
 invisible(x)
}
