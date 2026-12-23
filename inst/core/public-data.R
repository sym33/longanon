# Public teaching-data provenance and unmodified raw exports are saved by runner.
core_public_data <- function() {
 orthodont<-as.data.frame(nlme::Orthodont)
 indometh<-as.data.frame(datasets::Indometh)
 pbc<-as.data.frame(survival::pbcseq)
 pbc<-pbc[order(pbc$id,pbc$day),]
 baseline<-pbc[!duplicated(pbc$id),]
 subjects<-data.frame(id=as.character(baseline$id),sensitive=as.character(baseline$trt))
 stopifnot(!anyNA(subjects),!anyDuplicated(subjects$id))
 observed<-pbc[is.finite(pbc$day)&is.finite(pbc$bili),]
 events<-data.frame(id=as.character(observed$id),time=observed$day/365.25,
   value=ifelse(observed$bili<2,'L',ifelse(observed$bili<5,'M','H')))
 list(Orthodont=list(raw=orthodont,numeric=la_data(data.frame(id=as.character(orthodont$Subject),
   time=orthodont$age,value=orthodont$distance),'regular'),k=3L),
   Indometh=list(raw=indometh,numeric=la_data(data.frame(id=as.character(indometh$Subject),
     time=indometh$time,value=indometh$conc),'irregular'),k=2L),
   pbcseq=list(raw=pbc,events=events,subjects=subjects,k=4L,
     excluded_measurements=nrow(pbc)-nrow(events)))
}
