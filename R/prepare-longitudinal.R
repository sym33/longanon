#' Prepare your own long-format data for the common workflow
#'
#' Map source column names to canonical roles without reshaping observations,
#' imputing values or estimating follow-up. The result is a PRIVATE input for
#' [anonymize()], not an anonymised dataset. Existing constructors remain valid.
#'
#' Regular curves require id/time/value. Irregular measurements require
#' episode_id/variable/time/value/status, a complete roster, explicit episode
#' bounds and a variable dictionary. Optional observation_id and label retain
#' source identifiers and categorical values; otherwise technical observation
#' IDs are generated in input row order. Events require id/time/value and a
#' complete roster with sensitive categories. Mapping source_order explicitly
#' permits tied events with complete, chronological documentary positions.
#' It does not establish strict temporal precedence at equal times.
#'
#' Column maps are named character vectors: canonical role = source column.
#' NULL selects existing canonical names, including recognised optional roles.
#' Additional roster/episode columns are retained for the native joint-set route.
#' Other unmapped columns are excluded, not protected; their names are listed in
#' attr(x, "preparation") along with maps and row counts. This report is private.
#' Numeric times must already use the declared common unit. Dates, unit
#' conversions, episode offsets and missingness classifications are never guessed.
#' @param data Long-format data frame. NULL with type="irregular" declares no
#'   measurements; native events/metadata can still be supplied.
#' @param type Explicitly regular, irregular or events.
#' @param columns Named column map for data; see Details.
#' @param subjects Complete roster, required for irregular measurements/events.
#'   Regular curves may omit it: all IDs in data then define the cohort. A
#'   supplied regular roster must agree exactly; empty curves are not supported.
#' @param subject_columns Roster map: id, optionally sensitive and native static
#'   attributes. Unmapped native roster/episode attributes keep their source names. Events
#'   require sensitive; regular curves cannot protect a sensitive roster field.
#' @param episodes Irregular episode table with id, episode_id, start, end.
#' @param episode_columns Column map for episodes.
#' @param dictionary Irregular variable dictionary with variable, kind, unit.
#' @param dictionary_columns Column map for dictionary.
#' @param time_unit Required nonempty description of the numeric input time unit.
#'   The common workflow retains it in public metadata without changing the
#'   producer's clock origin or converting numeric coordinates.
#' @param protection_unit Required person or case declaration. Declaring cases
#'   does not establish protection across several cases belonging to one person.
#' @param time_reference Required for irregular inputs: episode or person.
#'   Other families use their existing recorded numeric clock; leave NULL.
#' @param time_width Event input bin width, in the declared unit. Default 1.
#' @param events,event_columns Optional native event table and column map for
#'   type="irregular": episode_id/time/event and optional event_id/source_order.
#'   Native events may coexist with typed measurements in one joint product.
#' @param event_attributes,attribute_columns Optional native sparse attribute
#'   table and map: event_id/attribute/type/value. Requires mapped source event_id.
#' @return Validated la_data (regular), la_longitudinal_history (irregular) or
#'   la_event_cohort (events), with a private preparation attribute. No source
#'   row or roster unit is silently dropped. Unmapped columns are excluded.
#' @seealso [longanon-workflows], [longitudinal_history()], [anonymize()]
#' @export
#' @examples
#' visits <- data.frame(person=rep(1:6, each=3), day=rep(0:2,6), score=1:18)
#' x <- prepare_longitudinal(visits, "regular",
#'   columns=c(id="person", time="day", value="score"),
#'   time_unit="days", protection_unit="person")
#' attr(x, "preparation")$rows
#' audit_anonymized(anonymize(x, k=3))
prepare_longitudinal <- function(data,type,columns=NULL,subjects=NULL,
 subject_columns=NULL,episodes=NULL,episode_columns=NULL,dictionary=NULL,
 dictionary_columns=NULL,time_unit,protection_unit,time_reference=NULL,time_width=1,
 events=NULL,event_columns=NULL,event_attributes=NULL,attribute_columns=NULL) {
 if(missing(type)||!is.character(type)||length(type)!=1L||is.na(type)||
    !type%in%c('regular','irregular','events'))
  stop('Declare type="regular", "irregular" or "events". See ?prepare_longitudinal.',call.=FALSE)
 if(missing(time_unit)||!is.character(time_unit)||length(time_unit)!=1L||
    is.na(time_unit)||!nzchar(trimws(time_unit)))
  stop('Declare time_unit for existing numeric times, for example "days". Convert dates explicitly first.',call.=FALSE)
 if(missing(protection_unit)||!is.character(protection_unit)||length(protection_unit)!=1L||
    is.na(protection_unit)||!protection_unit%in%c('person','case'))
  stop('Declare protection_unit="person" or "case" for the complete roster.',call.=FALSE)
 maps<-unused<-list()
 mapped<-function(d,map,required,optional=character(),table,keep_extra=FALSE) {
  if(!is.data.frame(d)||anyNA(names(d))||anyDuplicated(names(d))||any(!nzchar(names(d))))
   stop(table, ': supply a data frame with distinct, nonempty column names.')
  allowed<-c(required,optional)
  if(is.null(map))map<-stats::setNames(intersect(allowed,names(d)),intersect(allowed,names(d)))
  if(!is.character(map)||is.null(names(map))||anyNA(map)||anyNA(names(map))||
     any(!nzchar(map))||any(!nzchar(names(map)))||anyDuplicated(names(map))||anyDuplicated(map))
   stop(table, ': use distinct roles and columns, for example c(id="person", time="day", value="score").')
  if(!keep_extra&&length(setdiff(names(map),allowed)))stop(table, ': unsupported roles: ',paste(setdiff(names(map),allowed),collapse=', '),'.')
  if(length(setdiff(required,names(map))))stop(table, ': map required roles: ',paste(setdiff(required,names(map)),collapse=', '),'.')
  if(length(setdiff(unname(map),names(d))))stop(table, ': source columns not found: ',paste(setdiff(unname(map),names(d)),collapse=', '),'.')
  if(keep_extra) {
   extra<-setdiff(names(d),unname(map))
   if(any(extra%in%names(map)))stop(table, ': unmapped source names collide with mapped roles; rename those extra source columns explicitly.')
   map<-c(map,stats::setNames(extra,extra))
  }
  maps[[table]]<<-map;unused[[table]]<<-setdiff(names(d),unname(map))
  ans<-d[unname(map)];names(ans)<-names(map);rownames(ans)<-NULL;ans
 }
 result<-tryCatch({
  if(type!='irregular'&&(!is.null(episodes)||!is.null(episode_columns)||!is.null(dictionary)||!is.null(dictionary_columns)||!is.null(time_reference)||
     !is.null(events)||!is.null(event_columns)||!is.null(event_attributes)||!is.null(attribute_columns)))
   stop('episodes, dictionary and time_reference are for irregular measurements. Use longitudinal_history() for richer native histories.')
  if(type!='events'&&!missing(time_width))stop('time_width is only for events.')
  if(type=='irregular'&&(is.null(time_reference)||!is.character(time_reference)||length(time_reference)!=1L||
      is.na(time_reference)||!time_reference%in%c('episode','person')))
   stop('Declare time_reference="episode" or "person"; episode offsets are never inferred.')
  if(type!='regular'&&is.null(subjects))stop('subjects: supply the complete roster, including units with no records.')
  if(is.null(subjects)&&!is.null(subject_columns))stop('subjects: subject_columns needs a roster.')
  s<-if(!is.null(subjects))mapped(subjects,subject_columns,
   if(type=='events')c('id','sensitive')else 'id',
   if(type=='irregular')'sensitive'else character(),'subjects',keep_extra=type=='irregular')else NULL
  if(type=='regular') {
   d<-mapped(data,columns,c('id','time','value'),table='data')
   x<-la_data(d,'regular')
   if(!is.null(s)) {
    ids<-s$id
    if(!is.atomic(ids)||!is.null(dim(ids))||anyNA(ids)||anyDuplicated(as.character(ids))||
       any(!nzchar(as.character(ids)))||!setequal(as.character(ids),x$data$id))
     stop('subjects: regular curves require exactly one roster entry for every recorded ID, with no empty units. Use the native irregular schema to retain empty units.')
   }
  } else if(type=='irregular') {
   if(is.null(episodes))stop('episodes: supply explicit id/episode_id/start/end bounds; observed extrema are not follow-up bounds.')
   if(is.null(dictionary)&&!is.null(data))stop('dictionary: declare variable/kind/unit; storage does not determine measurement meaning.')
   ep<-mapped(episodes,episode_columns,c('id','episode_id','start','end'),table='episodes',keep_extra=TRUE)
   di<-if(is.null(dictionary))la_clinical_empty('dictionary')else mapped(dictionary,dictionary_columns,c('variable','kind','unit'),table='dictionary')
   if(is.null(data)&&!is.null(columns))stop('data: columns requires a measurement table.')
   d<-if(is.null(data))la_clinical_empty('measurements')else mapped(data,columns,c('episode_id','variable','time','value','status'),c('observation_id','label'),table='data')
   if(!'observation_id'%in%names(d))d$observation_id<-if(nrow(d))paste0('import_observation_',seq_len(nrow(d)))else character()
   if(is.null(events)&&!is.null(event_columns))stop('events: event_columns requires an event table.')
   if(is.null(event_attributes)&&!is.null(attribute_columns))stop('event_attributes: attribute_columns requires an attribute table.')
   ev<-if(is.null(events))NULL else mapped(events,event_columns,c('episode_id','time','event'),c('event_id','source_order'),'events')
   at<-if(is.null(event_attributes))NULL else mapped(event_attributes,attribute_columns,c('event_id','attribute','type','value'),table='event_attributes')
   if(!is.null(ev)&&!'event_id'%in%names(ev)) {
    if(!is.null(at)&&nrow(at))stop('events: map event_id when source event attributes refer to it.')
    ev$event_id<-if(nrow(ev))paste0('import_event_',seq_len(nrow(ev)))else character()
   }
   x<-longitudinal_history(s,ep,d,events=ev,dictionary=di,event_attributes=at,time_unit=time_unit,
    protection_unit=protection_unit,time_reference=time_reference)
  } else {
   d<-mapped(data,columns,c('id','time','value'),'source_order','data')
   if(!is.character(d$value)&&!is.factor(d$value))stop('data: event labels must be character or factor, not numeric codes with undeclared meaning.')
   if(!'source_order'%in%names(d)) {
    if(anyDuplicated(d[c('id','time')]))
     stop('data: tied event times need a mapped source_order column with documented chronological positions. Do not jitter timestamps.')
    x<-event_cohort(d,s,time_width)
   } else {
    # Reuse native validation/projection for explicit ties. Technical episodes
    # only group existing events here; they assert no observation/follow-up time.
    if(!is.atomic(d$id)||!is.null(dim(d$id))||anyNA(d$id))stop('data: invalid event IDs.')
    ids<-as.character(d$id);roster<-as.character(s$id)
    if(any(!ids%in%roster))stop('data: events refer to IDs outside subjects.')
    if(!is.numeric(d$time)||is.complex(d$time)||any(!is.finite(d$time)))stop('data: time must be finite numeric; convert dates explicitly.')
    if(!is.numeric(d$source_order)||is.complex(d$source_order)||anyNA(d$source_order))
     stop('data: source_order must contain complete positive integer documentary positions.')
    present<-unique(ids);key<-if(length(present))paste0('import_episode_',seq_along(present))else character()
    ep<-data.frame(id=present,episode_id=key,
     start=vapply(present,function(i)min(d$time[ids==i]),numeric(1)),
     end=vapply(present,function(i)max(d$time[ids==i]),numeric(1)))
    ev<-data.frame(event_id=if(nrow(d))paste0('import_event_',seq_len(nrow(d)))else character(),
     episode_id=key[match(ids,present)],time=d$time,event=d$value,source_order=d$source_order)
    h<-longitudinal_history(s,ep,events=ev,time_unit=time_unit,protection_unit=protection_unit)
    x<-clinical_event_cohort(h,stats::setNames(s$sensitive,roster),time_width,
     ties='source_order')$cohort
   }
  }
  x
 },error=function(e)stop('prepare_longitudinal [',type,']: ',conditionMessage(e),
  '\nSee ?prepare_longitudinal and vignette("own-data", package="longanon").',call.=FALSE))
 if(type=='events') {
  result$time_unit<-time_unit;result$protection_unit<-protection_unit
 }
 units<-if(type=='regular')length(unique(result$data$id))else nrow(result$subjects)
 input_rows<-if(is.null(data))0L else nrow(data)
 if(type=='irregular')input_rows<-input_rows+if(is.null(events))0L else nrow(events)
 if(type=='irregular')input_rows<-input_rows+if(is.null(event_attributes))0L else nrow(event_attributes)
 rows<-c(input_records=input_rows,roster_units=units,
  retained_records=if(type=='regular')nrow(result$data)else if(type=='events')nrow(result$events)else nrow(result$measurements)+nrow(result$events)+nrow(result$event_attributes))
 attr(result,'preparation')<-list(type=type,rows=rows,columns=maps,unmapped_columns=unused,
  generated_observation_ids=type=='irregular'&&!is.null(data)&&!'observation_id'%in%names(maps$data),
  time_unit=time_unit,protection_unit=protection_unit,time_reference=time_reference,
  scope='PRIVATE import report; unmapped columns excluded; no protection applied')
 result
}

la_print_preparation <- function(x) {
 p<-attr(x,'preparation',exact=TRUE)
 if(is.null(p))return(invisible(NULL))
 cat('Import:',p$rows[['retained_records']],'of',p$rows[['input_records']],
  'records retained; input time unit:',p$time_unit,'\n')
 excluded<-vapply(p$unmapped_columns,length,integer(1))
 if(any(excluded>0))cat('Excluded unmapped columns:',
  paste(paste0(names(excluded)[excluded>0],'=',excluded[excluded>0]),collapse=', '),
  '; inspect attr(x, "preparation")$unmapped_columns.\n')
 cat('Next:',switch(p$type,regular='anonymize(x, k=...)',
  irregular='anonymize(x, tasks=..., k=..., control=list(feature_window=...))',
  events='anonymize(x, breaks=..., k=..., confidence=...)'),'\n')
 invisible(NULL)
}

#' Preview private regular or point histories without printing records
#' @param x A private la_data object.
#' @param ... Unused.
#' @return Invisibly x. Use x$data explicitly to inspect private records.
#' @export
print.la_data <- function(x,...) {
 cat('PRIVATE',x$type,'input:',length(unique(x$data$id)),'recorded units;',
  nrow(x$data),'rows; no protection applied.\n')
 la_print_preparation(x)
 invisible(x)
}

#' Preview a private complete event cohort without printing records
#' @param x A private la_event_cohort object.
#' @param ... Unused.
#' @return Invisibly x. Use x$events explicitly to inspect private records.
#' @export
print.la_event_cohort <- function(x,...) {
 cat('PRIVATE event cohort:',nrow(x$subjects),'roster units;',nrow(x$events),
  'events; no protection applied.\n')
 la_print_preparation(x)
 invisible(x)
}
