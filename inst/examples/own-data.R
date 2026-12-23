# Replace these artificial frames with your own read.csv() results.
# All objects returned by prepare_longitudinal() are private inputs.
library(longanon)

# 1. Complete curves on a common regular grid: rename via a column map.
visits <- data.frame(person=rep(1:12,each=4),day=rep(0:3,12),score=1:48)
curves <- prepare_longitudinal(visits,'regular',
 columns=c(id='person',time='day',value='score'),
 time_unit='days',protection_unit='person')
regular_release <- anonymize(curves,k=3)
change <- longitudinal_task('change','change',variable='value',
 baseline=c(0,2),window=c(2,4))
analyse_anon(regular_release,change)

# 2. Native irregular measurements: observation time is NOT follow-up time.
# The last person has no rows; the explicit roster keeps that person included.
people <- data.frame(person=paste0('p',1:12))
followup <- data.frame(person=people$person,stay=paste0('e',1:12),from=0,to=10)
recordings <- data.frame(stay=rep(paste0('e',1:11),each=4),
 channel='score',hour=rep(c(1,1,4,8),11),reading=rep(c(1,2,3,NA_real_),11),
 recording_status=rep(c('observed','observed','observed','missing'),11))
channels <- data.frame(variable='score',kind='numeric',unit='points')
histories <- prepare_longitudinal(recordings,'irregular',
 columns=c(episode_id='stay',variable='channel',time='hour',value='reading',
           status='recording_status'),
 subjects=people,subject_columns=c(id='person'),
 episodes=followup,episode_columns=c(id='person',episode_id='stay',start='from',end='to'),
 dictionary=channels,time_unit='hours',protection_unit='person',time_reference='person')
attr(histories,'preparation')$rows
clinical_profile(histories)$summary
mean_score <- longitudinal_task('mean','mean_score',variable='score',window=c(0,10))
irregular_release <- anonymize(histories,tasks=mean_score,k=3,confidence=1,
 control=list(feature_window=c(0,10)))
audit_anonymized(irregular_release)
analyse_anon(irregular_release)

# 3. Timed events: a complete roster retains units that originally had no events.
accounts <- data.frame(account=paste0('a',1:12),category=rep(c('A','B'),6))
log <- data.frame(account=rep(accounts$account[1:10],each=2),
 day=rep(c(2,5),10),activity=rep(c('open','close'),10))
cohort <- prepare_longitudinal(log,'events',
 columns=c(id='account',time='day',value='activity'),
 subjects=accounts,subject_columns=c(id='account',sensitive='category'),
 time_unit='days',protection_unit='person')
event_release <- anonymize(cohort,breaks=c(0,10),k=3,confidence=1)
audit_anonymized(event_release)
question <- temporal_query(c('open','close'),c(0,10))
analyse_anon(event_release,list(open_then_close=question))

# Save only a public product for recipient use; retain the complete metadata.
public_copy <- unserialize(serialize(event_release,NULL))
stopifnot(identical(analyse_anon(public_copy,list(open_then_close=question)),
                    analyse_anon(event_release,list(open_then_close=question))))
