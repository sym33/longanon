## ----setup, include=FALSE-----------------------------------------------------
library(longanon)
knitr::opts_chunk$set(collapse=TRUE,comment="#>")

## -----------------------------------------------------------------------------
visits <- data.frame(person=rep(1:12,each=4),day=rep(0:3,12),score=1:48)
curves <- prepare_longitudinal(visits,"regular",
  columns=c(id="person",time="day",value="score"),
  time_unit="days",protection_unit="person")
regular <- anonymize(curves,k=3)
change <- longitudinal_task("change","change",variable="value",
                            baseline=c(0,2),window=c(2,4))
analyse_anon(regular,change)

## -----------------------------------------------------------------------------
people <- data.frame(person=paste0("p",1:12))
followup <- data.frame(person=people$person,stay=paste0("e",1:12),from=0,to=10)
recordings <- data.frame(stay=rep(paste0("e",1:11),each=4),channel="score",
  hour=rep(c(1,1,4,8),11),reading=rep(c(1,2,3,NA_real_),11),
  recording_status=rep(c("observed","observed","observed","missing"),11))
channels <- data.frame(variable="score",kind="numeric",unit="points")
histories <- prepare_longitudinal(recordings,"irregular",
  columns=c(episode_id="stay",variable="channel",time="hour",value="reading",
            status="recording_status"),
  subjects=people,subject_columns=c(id="person"),
  episodes=followup,
  episode_columns=c(id="person",episode_id="stay",start="from",end="to"),
  dictionary=channels,time_unit="hours",protection_unit="person",
  time_reference="person")
attr(histories,"preparation")$rows
clinical_profile(histories)$summary

## -----------------------------------------------------------------------------
task <- longitudinal_task("mean","mean_score",variable="score",window=c(0,10))
diagnose_longitudinal_tasks(histories,task)
irregular <- anonymize(histories,tasks=task,k=3,confidence=1,
                       control=list(feature_window=c(0,10)))
audit_anonymized(irregular)
analyse_anon(irregular)

## -----------------------------------------------------------------------------
accounts <- data.frame(account=paste0("a",1:12),category=rep(c("A","B"),6))
log <- data.frame(account=rep(accounts$account[1:10],each=2),
                  day=rep(c(2,5),10),activity=rep(c("open","close"),10))
cohort <- prepare_longitudinal(log,"events",
  columns=c(id="account",time="day",value="activity"),
  subjects=accounts,subject_columns=c(id="account",sensitive="category"),
  time_unit="days",protection_unit="person")
release <- anonymize(cohort,breaks=c(0,10),k=3,confidence=1)
audit_anonymized(release)
question <- temporal_query(c("open","close"),c(0,10))
analyse_anon(release,list(open_then_close=question))

