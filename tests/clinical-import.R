library(longanon)
folder<-tempfile('clinical-import-');dir.create(folder)
make<-function(id,body) {
 head<-c('Time,Parameter,Value',paste0('00:00,RecordID,',id),'00:00,Age,65','00:00,Gender,1','00:00,Height,-1','00:00,ICUType,3')
 writeLines(c(head,body),file.path(folder,paste0(id,'.txt')))
}
make('1',c('00:00,Weight,72','00:00,HR,70','00:00,HR,72','00:00,Creatinine,-1','01:00,TroponinI,0.125'))
make('2',character())
x<-read_physionet2012(folder)
stopifnot(nrow(x$subjects)==2,nrow(x$measurements)==5,x$protection_unit=='case',
 sum(x$measurements$status=='missing')==1,x$measurements$raw_value[x$measurements$variable=='Creatinine']=='-1',
 x$dictionary$unit[x$dictionary$variable=='TroponinI']=='micrograms/L',
 clinical_profile(x)$summary['empty_measurement_units']==1)
if(requireNamespace('xml2',quietly=TRUE)) {
 f<-file.path(folder,'fixture.xes')
 writeLines(c('<log xmlns="http://www.xes-standard.org/">','<trace><string key="concept:name" value="case1"/>',
 '<event><string key="concept:name" value="A"/><date key="time:timestamp" value="2020-01-01T10:00:00+01:00"/><int key="Age" value="65"/></event>',
 '<event><string key="concept:name" value="B"/><date key="time:timestamp" value="2020-01-01T10:00:00+01:00"/></event>',
 '</trace><trace><string key="concept:name" value="empty"/></trace></log>'),f)
 z<-read_sepsis_xes(f)
 stopifnot(nrow(z$subjects)==2,nrow(z$events)==2,identical(z$events$time,c(0,0)),
  nrow(z$event_attributes)==1,z$event_attributes$value=='65',nrow(subset_clinical(z,'empty')$events)==0,
  z$events$raw_timestamp[1]=='2020-01-01T10:00:00+01:00')
}
unlink(folder,recursive=TRUE)
cat('Native local source readers retain raw missing codes, replications, exact timestamp strings and empty source units.\n')
