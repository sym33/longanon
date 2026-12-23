#' Read native PhysioNet 2012 ICU records from a local directory
#'
#' Reads every record without resampling, imputation, deduplication or channel
#' selection. Source -1 codes become explicit missing cells while their original
#' strings/times/row numbers are retained. Weight remains a repeated variable.
#' RecordID identifies an ICU stay, so protection_unit is case, not person.
#' The 48-hour window is not a discharge/death time. Access is entirely local.
#' @param path Directory of original numeric-named .txt record files.
#' @param outcomes Optional original Outcomes-a.txt CSV; retained as roster fields.
#' @return A PRIVATE clinical_history with the documented source dictionary.
#' @export
read_physionet2012 <- function(path,outcomes=NULL) {
 if(!is.character(path)||length(path)!=1||!dir.exists(path)) stop('Provide a local extracted PhysioNet record directory.')
 files<-list.files(path,pattern='^[0-9]+[.]txt$',full.names=TRUE)
 if(!length(files)) stop('No original PhysioNet record files found.')
 dict<-la_physionet_dictionary();static<-c('RecordID','Age','Gender','Height','ICUType')
 subjects<-measurements<-vector('list',length(files))
 for(i in seq_along(files)) {
  raw<-utils::read.csv(files[i],colClasses='character',check.names=FALSE,na.strings=character())
  if(!identical(names(raw),c('Time','Parameter','Value'))||anyNA(raw)) stop('Invalid original PhysioNet columns.')
  id<-sub('[.]txt$','',basename(files[i]));a<-raw[raw$Parameter%in%static,,drop=FALSE]
  if(anyDuplicated(a$Parameter)||!all(static%in%a$Parameter)||a$Value[a$Parameter=='RecordID']!=id) stop('Invalid source descriptor roster.')
  s<-data.frame(id=id,RecordID=id,stringsAsFactors=FALSE)
  for(v in setdiff(static,'RecordID')) {
   at<-which(raw$Parameter==v);value<-suppressWarnings(as.numeric(raw$Value[at]))
   if(!is.finite(value)) stop('Invalid source descriptor value.')
   s[[v]]<-if(value == -1) NA_real_ else value
   s[[paste0('raw_',v)]]<-raw$Value[at];s[[paste0('raw_',v,'_time')]]<-raw$Time[at]
   s[[paste0('raw_',v,'_row')]]<-at
  }
  subjects[[i]]<-s
  at<-which(!raw$Parameter%in%static);d<-raw[at,,drop=FALSE]
  if(any(!d$Parameter%in%dict$variable)||any(!grepl('^[0-9]+:[0-5][0-9]$',d$Time))) stop('Unknown variable or invalid source clock.')
  time<-strsplit(d$Time,':',fixed=TRUE)
  time<-vapply(time,function(z) as.numeric(z[1])+as.numeric(z[2])/60,numeric(1))
  value<-suppressWarnings(as.numeric(d$Value))
  if(any(!is.finite(value))) stop('Invalid original numeric measurements.')
  missing<-value == -1;value[missing]<-NA_real_
  measurements[[i]]<-data.frame(observation_id=if(length(at)) paste0(id,'_row',at) else character(),episode_id=rep(id,length(at)),
   variable=d$Parameter,time=time,value=value,status=ifelse(missing,'missing','observed'),
   raw_value=d$Value,raw_time=d$Time,source_row=at,stringsAsFactors=FALSE)
 }
 s<-do.call(rbind,subjects)
 if(!is.null(outcomes)) {
  out<-utils::read.csv(outcomes,check.names=FALSE,colClasses='character',na.strings=character())
  if(!'RecordID'%in%names(out)||anyDuplicated(out$RecordID)||any(!s$RecordID%in%out$RecordID)) stop('Incomplete or duplicated outcome roster.')
  extra<-setdiff(names(out),'RecordID')
  if(any(extra%in%names(s))) stop('Outcome/source column collision.')
  for(v in extra) s[[v]]<-out[[v]][match(s$RecordID,out$RecordID)]
 }
 episodes<-data.frame(id=s$id,episode_id=s$id,start=0,end=48,end_status='observation_window',stringsAsFactors=FALSE)
 x<-clinical_history(s,episodes,do.call(rbind,measurements),dictionary=dict,time_unit='hours',protection_unit='case')
 x$source<-list(name='PhysioNet Challenge 2012',version='1.0.0',
  url='https://physionet.org/content/challenge-2012/1.0.0/',
  limitation='ICU stays shorter than 48 hours excluded; no distinct-person mapping; outcomes are not predictor inputs automatically')
 x
}
la_physionet_dictionary <- function() {
 units<-c(Albumin='g/dL',ALP='IU/L',ALT='IU/L',AST='IU/L',Bilirubin='mg/dL',BUN='mg/dL',
  Cholesterol='mg/dL',Creatinine='mg/dL',DiasABP='mmHg',FiO2='fraction',GCS='score',Glucose='mg/dL',
  HCO3='mmol/L',HCT='percent',HR='beats/min',K='mEq/L',Lactate='mmol/L',Mg='mmol/L',MAP='mmHg',
  MechVent='indicator',Na='mEq/L',NIDiasABP='mmHg',NIMAP='mmHg',NISysABP='mmHg',PaCO2='mmHg',
  PaO2='mmHg',pH='pH',Platelets='cells/nL',RespRate='breaths/min',SaO2='percent',SysABP='mmHg',
  Temp='degrees C',TroponinI='micrograms/L',TroponinT='micrograms/L',Urine='mL',WBC='cells/nL',Weight='kg')
 kind<-rep('numeric',length(units));kind[names(units)=='GCS']<-'ordinal';kind[names(units)=='MechVent']<-'binary'
 data.frame(variable=names(units),kind=kind,unit=unname(units),stringsAsFactors=FALSE)
}

#' Read a native local Sepsis-style XES event log
#'
#' Keeps exact source timestamps, tied events, documented source order and all
#' scalar event attributes. Elapsed hours are an additional view, not substituted
#' timestamps. The recorded total order is not a claim of clinical precedence.
#' Nested source attributes are rejected rather than silently flattened/lost.
#' Every XES trace is a case, not an inferred distinct lifelong patient.
#' @param file Local .xes or .xes.gz file; no download is performed.
#' @return A PRIVATE clinical_history. Requires the optional xml2 package.
#' @export
read_sepsis_xes <- function(file) {
 if(!requireNamespace('xml2',quietly=TRUE)) stop('Install optional xml2 for local XES import.')
 if(!is.character(file)||length(file)!=1||!file.exists(file)) stop('Provide an existing local XES file.')
 con<-if(grepl('[.]gz$',file)) gzfile(file,'rb') else base::file(file,'rb')
 on.exit(close(con),add=TRUE);doc<-xml2::read_xml(con,options='NONET')
 traces<-xml2::xml_find_all(doc,"//*[local-name()='trace']")
 if(!length(traces)) stop('No XES traces found.')
 attributes<-function(node,exclude=character()) {
  a<-xml2::xml_children(node);a<-a[!xml2::xml_name(a)%in%exclude]
  if(any(xml2::xml_length(a)>0)) stop('Nested source attributes require an explicit importer.')
  data.frame(attribute=xml2::xml_attr(a,'key'),type=xml2::xml_name(a),value=xml2::xml_attr(a,'value'),stringsAsFactors=FALSE)
 }
 subjects<-episodes<-events<-attrs<-vector('list',length(traces));counter<-0L
 for(i in seq_along(traces)) {
  ta<-attributes(traces[[i]],'event');ids<-ta$value[ta$attribute=='concept:name']
  if(length(ids)!=1||is.na(ids)||!nzchar(ids)) stop('Every trace needs one explicit case id.')
  id<-ids;subjects[[i]]<-data.frame(id=id,source_case_id=id)
  ev<-xml2::xml_find_all(traces[[i]],"./*[local-name()='event']")
  a<-lapply(ev,attributes)
  pick<-function(row,key) {
   v<-row$value[row$attribute==key]
   if(length(v)!=1||is.na(v)||!nzchar(v)) stop('Missing/ambiguous XES event field.')
   v
  }
  timestamps<-vapply(a,pick,character(1),'time:timestamp')
  parse_stamp<-sub('Z$','+0000',timestamps)
  parse_stamp<-sub('([+-][0-9]{2}):([0-9]{2})$','\\1\\2',parse_stamp)
  parsed<-as.POSIXct(strptime(parse_stamp,'%Y-%m-%dT%H:%M:%OS%z',tz='UTC'))
  if(anyNA(parsed)) stop('XES timestamps require explicit ISO timezone offsets.')
  seconds<-as.numeric(parsed);time<-if(length(seconds)) (seconds-min(seconds))/3600 else numeric()
  n<-length(ev);eid<-if(n) paste0('event_',counter+seq_len(n)) else character();counter<-counter+n
  episodes[[i]]<-data.frame(id=id,episode_id=id,start=0,end=if(n) max(time) else 0,end_status='last_documented',stringsAsFactors=FALSE)
  episodes[[i]]$source_attributes<-I(list(ta))
  events[[i]]<-data.frame(event_id=eid,episode_id=rep(id,n),time=time,
   event=vapply(a,pick,character(1),'concept:name'),source_order=seq_len(n),raw_timestamp=timestamps,stringsAsFactors=FALSE)
  pieces<-lapply(seq_len(n),function(j) {
   z<-a[[j]][!a[[j]]$attribute%in%c('concept:name','time:timestamp'),,drop=FALSE]
   data.frame(event_id=rep(eid[j],nrow(z)),z,stringsAsFactors=FALSE)
  })
  attrs[[i]]<-if(length(pieces)) do.call(rbind,pieces) else la_clinical_empty('attributes')
 }
 x<-clinical_history(do.call(rbind,subjects),do.call(rbind,episodes),events=do.call(rbind,events),
  event_attributes=do.call(rbind,attrs),time_unit='hours',protection_unit='case')
 x$source<-list(name='Local XES case log',
  url='https://doi.org/10.4121/uuid:915d2bfb-7e84-49ad-a286-dc35f063a460',
  limitation='Case linkage only; source documentary order does not establish clinical precedence at tied times')
 x
}
