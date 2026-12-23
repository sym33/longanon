#' Preserve native clinical histories without imposing a common measurement grid
#'
#' A PRIVATE input/evaluation object, not a protected release. Repeated values,
#' simultaneous observations and event order ties are retained. No missing cells
#' are filled. An absent row does not establish that a measurement was planned.
#' Canonical tables retain additional supplied columns without publishing them.
#' A case roster does not establish unique people across admissions.
#' @param subjects Data frame with unique id and optional static attributes.
#' @param episodes Data frame with globally unique episode_id, id, start, end.
#'   Bounds and observations use time_unit and the declared clock reference.
#' @param measurements Data frame with unique observation_id, episode_id,
#'   variable, time, numeric value, status. Optional label holds categorical
#'   values. Status is observed, missing or not_measured; the last two have no
#'   value/label. Different variables and replicates can share an exact time.
#' @param events Data frame with unique event_id, episode_id, time, event.
#'   Optional source_order records documentary order; it is not biological order.
#' @param dictionary Data frame with unique variable, kind and unit. Kind is
#'   numeric, integer, ordinal, binary or categorical. Ordinals use integer codes.
#' @param event_attributes Sparse data frame with event_id, attribute, type,
#'   value. Values are original strings; type describes their source storage.
#' @param time_unit One nonempty documented unit, for example hours or seconds.
#' @param protection_unit Person or case; this is a caller declaration, not proof.
#' @param time_reference Episode-relative or person-relative clocks.
#' @return A private la_clinical_history with native tables and explicit scope.
#' @export
clinical_history <- function(subjects,episodes,measurements=NULL,events=NULL,
                             dictionary=NULL,event_attributes=NULL,time_unit,
                             protection_unit=c('person','case'),
                             time_reference=c('episode','person')) {
 protection_unit<-match.arg(protection_unit);time_reference<-match.arg(time_reference)
 if(!is.character(time_unit)||length(time_unit)!=1L||is.na(time_unit)||!nzchar(time_unit)) stop('Declare a nonempty time_unit.')
 if(is.null(measurements)) measurements<-la_clinical_empty('measurements')
 if(is.null(events)) events<-la_clinical_empty('events')
 if(is.null(dictionary)) dictionary<-la_clinical_empty('dictionary')
 if(is.null(event_attributes)) event_attributes<-la_clinical_empty('attributes')
 for(d in list(subjects,episodes,measurements,events,dictionary,event_attributes))
  if(!is.data.frame(d)||anyDuplicated(names(d))) stop('Clinical tables require data frames with unique column names.')
 required<-function(d,cols) if(!all(cols%in%names(d))) stop(paste('Missing clinical columns:',paste(setdiff(cols,names(d)),collapse=', ')))
 required(subjects,'id');required(episodes,c('id','episode_id','start','end'))
 required(measurements,c('observation_id','episode_id','variable','time','value','status'))
 required(events,c('event_id','episode_id','time','event'))
 required(dictionary,c('variable','kind','unit'))
 required(event_attributes,c('event_id','attribute','type','value'))
 text<-function(v,name,unique=FALSE) {
  if(!is.atomic(v)||!is.null(dim(v))||anyNA(v)) stop(paste('Invalid',name))
  v<-as.character(v)
  if(any(!nzchar(v))||unique&&anyDuplicated(v)) stop(paste('Invalid or repeated',name))
  v
 }
 finite<-function(v,name) if(!is.numeric(v)||is.complex(v)||any(!is.finite(v))) stop(paste('Require finite numeric',name))
 subjects$id<-text(subjects$id,'subject ids',TRUE)
 if(!nrow(subjects)) stop('A complete nonempty subject roster is required.')
 episodes$id<-text(episodes$id,'episode subject ids');episodes$episode_id<-text(episodes$episode_id,'episode ids',TRUE)
 if(any(!episodes$id%in%subjects$id)) stop('Episodes refer to undeclared subjects.')
 finite(episodes$start,'episode starts');finite(episodes$end,'episode ends')
 if(any(episodes$start>episodes$end)) stop('Episode bounds are reversed.')
 dictionary$variable<-text(dictionary$variable,'dictionary variables',TRUE)
 dictionary$kind<-text(dictionary$kind,'variable kinds')
 dictionary$unit<-as.character(dictionary$unit)
 if(anyNA(dictionary$unit)||any(!dictionary$kind%in%c('numeric','integer','ordinal','binary','categorical'))) stop('Invalid clinical dictionary kinds/units.')
 measurements$observation_id<-text(measurements$observation_id,'observation ids',TRUE)
 measurements$episode_id<-text(measurements$episode_id,'measurement episodes')
 measurements$variable<-text(measurements$variable,'measurement variables')
 measurements$status<-text(measurements$status,'measurement statuses')
 if(any(!measurements$status%in%c('observed','missing','not_measured'))) stop('Invalid observation status.')
 if(any(!measurements$variable%in%dictionary$variable)) stop('Measurement variable absent from dictionary.')
 if(!is.numeric(measurements$value)||is.complex(measurements$value)) stop('Numeric value column required; categorical cells use label.')
 if(!'label'%in%names(measurements)) measurements$label<-rep(NA_character_,nrow(measurements))
 if(!is.character(measurements$label)) stop('Categorical label column must be character.')
 kind<-dictionary$kind[match(measurements$variable,dictionary$variable)]
 observed<-measurements$status=='observed';numeric<-observed&kind!='categorical';categorical<-observed&kind=='categorical'
 if(any(!is.finite(measurements$value[numeric]))||anyNA(measurements$label[categorical])) stop('Observed cells need their typed value.')
 if(any(!is.na(measurements$value[!numeric]))||any(!is.na(measurements$label[!categorical]))) stop('Unobserved/inapplicable cells must have missing value and label.')
 integer<-numeric&kind%in%c('integer','ordinal','binary')
 if(any(measurements$value[integer]!=floor(measurements$value[integer]))||any(!measurements$value[numeric&kind=='binary']%in%c(0,1))) stop('Integer/ordinal/binary codes are invalid.')
 events$event_id<-text(events$event_id,'event ids',TRUE);events$episode_id<-text(events$episode_id,'event episodes')
 events$event<-text(events$event,'event labels')
 if(!'source_order'%in%names(events)) events$source_order<-rep(NA_integer_,nrow(events))
 so<-events$source_order
 if(!is.numeric(so)||is.complex(so)||any(!is.na(so)&(!is.finite(so)|so<1|so!=floor(so)))) stop('source_order must be positive integer or missing.')
 known<-!is.na(so)
 if(anyDuplicated(events[known,c('episode_id','source_order')])) stop('Repeated source_order within an episode.')
 for(d in list(measurements,events)) {
  finite(d$time,'observation/event times');at<-match(d$episode_id,episodes$episode_id)
  if(anyNA(at)||any(d$time<episodes$start[at]|d$time>episodes$end[at])) stop('Record is outside its declared episode.')
 }
 event_attributes$event_id<-text(event_attributes$event_id,'attribute event ids')
 event_attributes$attribute<-text(event_attributes$attribute,'attribute names')
 event_attributes$type<-text(event_attributes$type,'attribute storage types')
 event_attributes$value<-as.character(event_attributes$value)
 if(any(!event_attributes$event_id%in%events$event_id)||anyNA(event_attributes$value)||
    anyDuplicated(event_attributes[c('event_id','attribute')])) stop('Invalid or repeated event attributes.')
 for(name in c('subjects','episodes','measurements','events','dictionary','event_attributes')) {
  d<-get(name);rownames(d)<-NULL;assign(name,d)
 }
 structure(list(subjects=subjects,episodes=episodes,measurements=measurements,events=events,
  dictionary=dictionary,event_attributes=event_attributes,time_unit=time_unit,
  time_reference=time_reference,protection_unit=protection_unit,
  scope='PRIVATE native clinical data; no anonymisation or privacy certification'),class='la_clinical_history')
}
la_clinical_empty <- function(type) switch(type,
 measurements=data.frame(observation_id=character(),episode_id=character(),variable=character(),time=numeric(),value=numeric(),status=character(),label=character()),
 events=data.frame(event_id=character(),episode_id=character(),time=numeric(),event=character(),source_order=integer()),
 dictionary=data.frame(variable=character(),kind=character(),unit=character()),
 attributes=data.frame(event_id=character(),attribute=character(),type=character(),value=character()))
la_assert_clinical <- function(x) {
 if(!inherits(x,'la_clinical_history')) stop('Require a private clinical_history.')
 args<-x[c('subjects','episodes','measurements','events','dictionary','event_attributes','time_unit','protection_unit','time_reference')]
 y<-do.call(clinical_history,args)
 if(!is.null(x$source)) y$source<-x$source
 y
}
#' Print clinical schema counts without printing records
#' @param x A clinical_history.
#' @param ... Unused.
#' @return Invisibly returns the input list of class `la_clinical_history`,
#'   which holds a private roster and its episodes, measurements and events.
#'   The printed summary gives counts and the declared clock.
#' @export
print.la_clinical_history <- function(x,...) {
 cat('PRIVATE clinical history:',nrow(x$subjects),x$protection_unit,'units;',nrow(x$episodes),'episodes\n')
 cat(nrow(x$measurements),'measurement rows;',nrow(x$events),'events;',nrow(x$event_attributes),'event attributes\n')
 cat('Clock:',x$time_reference,'relative, in',x$time_unit,'; no privacy guarantee.\n')
 invisible(x)
}
#' Subset whole declared clinical protection units
#' @param x Private clinical_history.
#' @param ids Distinct declared subject ids to retain, including empty subjects.
#' @return Clinical history retaining all associated episodes/records/attributes.
#' @export
subset_clinical <- function(x,ids) {
 x<-la_assert_clinical(x)
 if(!is.character(ids)||!length(ids)||anyNA(ids)||anyDuplicated(ids)||any(!ids%in%x$subjects$id)) stop('Select distinct declared subject ids.')
 x$subjects<-x$subjects[x$subjects$id%in%ids,,drop=FALSE]
 x$episodes<-x$episodes[x$episodes$id%in%ids,,drop=FALSE]
 ep<-x$episodes$episode_id
 x$measurements<-x$measurements[x$measurements$episode_id%in%ep,,drop=FALSE]
 x$events<-x$events[x$events$episode_id%in%ep,,drop=FALSE]
 x$event_attributes<-x$event_attributes[x$event_attributes$event_id%in%x$events$event_id,,drop=FALSE]
 la_assert_clinical(x)
}

#' Describe native observation processes and retained clinical structure
#' @param x Private clinical_history.
#' @return PRIVATE roster counts and per-variable observed/status/gap profiles.
#'   Gaps are pooled positive within-episode/variable gaps, in the supplied units.
#' @export
clinical_profile <- function(x) {
 x<-la_assert_clinical(x);m<-x$measurements;e<-x$events
 ids<-x$episodes$id[match(m$episode_id,x$episodes$episode_id)]
 observed<-m$status=='observed'
 per<-lapply(x$dictionary$variable,function(v) {
  a<-m[m$variable==v&observed,,drop=FALSE];at<-m$variable==v&observed
  counts<-table(ids[at]);parts<-split(a$time,a$episode_id)
  gap<-unlist(lapply(parts,function(t) diff(sort(unique(t)))),use.names=FALSE)
  row<-x$dictionary[x$dictionary$variable==v,c('variable','kind','unit'),drop=FALSE]
  row$observed<-nrow(a);row$explicit_missing<-sum(m$variable==v&m$status=='missing')
  row$not_measured<-sum(m$variable==v&m$status=='not_measured')
  row$units_observed<-length(counts);row$median_count_among_observed<-if(length(counts)) stats::median(as.numeric(counts)) else NA_real_
  row$median_positive_gap<-if(length(gap)) stats::median(gap[gap>0]) else NA_real_
  row$replicate_rows<-sum(duplicated(a[c('episode_id','time')]))
  row
 })
 vars<-unique(data.frame(id=ids[observed],variable=m$variable[observed]))
 total<-tabulate(match(ids[observed],x$subjects$id),nbins=nrow(x$subjects))
 vtotal<-tabulate(match(vars$id,x$subjects$id),nbins=nrow(x$subjects))
 eventids<-x$episodes$id[match(e$episode_id,x$episodes$episode_id)]
 list(summary=c(units=nrow(x$subjects),episodes=nrow(x$episodes),measurement_rows=nrow(m),
  observed_values=sum(observed),empty_measurement_units=sum(total==0),median_observed_values=stats::median(total),
  median_observed_variables=stats::median(vtotal),events=nrow(e),event_attributes=nrow(x$event_attributes),
  event_units=length(unique(eventids)),extra_simultaneous_events=sum(duplicated(e[c('episode_id','time')]))),
  variables=if(length(per)) do.call(rbind,per) else x$dictionary,
  time_unit=x$time_unit,protection_unit=x$protection_unit,
  scope='PRIVATE descriptive input profile only; no latent missingness or privacy inference')
}
