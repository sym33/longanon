# Run after installing longanon. Own artificial inputs; base R only.
library(longanon)
local({
 cat("Choose a method only when you need a different grouping emphasis.
")
 print(anonymize_options("events"))
 # 1. Regular curves: point statistics of the released histories.
 x <- la_data(data.frame(id=rep(1:12,each=4),time=rep(0:3,12),value=1:48))
 q <- longitudinal_task("change","change",variable="value",
                         baseline=c(0,2),window=c(2,4))
 regular <- anonymize(x,k=3)
 stopifnot(audit_anonymized(regular)$passed)
 print(analyse_anon(regular,q))

 # 2. Native irregular measurements: declared observed-statistic bounds.
 data(long_irregular)
 task <- longitudinal_task("mean","observed_mean",variable="signal1")
 irregular <- anonymize(long_irregular$data,tasks=task,k=4,
                        control=list(feature_window=c(0,3)))
 stopifnot(audit_anonymized(irregular)$passed)
 print(analyse_anon(irregular,task))

 # 3. Event histories: reuse the file for window and gap questions.
 data(customer_histories)
 questions <- list(repeat90=temporal_query(rep("purchase",2),c(0,90)),
   burst=temporal_query(rep("purchase",3),c(0,300),max_gap=14))
 events <- anonymize(customer_histories,breaks=0:300,
                      k=5,confidence=1)
 stopifnot(audit_anonymized(events)$passed)
 print(analyse_anon(events,questions))
 coarse <- anonymize(customer_histories,breaks=c(0,300),
                      k=5,confidence=1)
 comparison <- compare_anon(list(joint=events,coarse=coarse),questions)
 print(comparison[c("release","achieved_support","query","lower","upper","width")])
 invisible(list(regular=regular,irregular=irregular,events=events,comparison=comparison))
})
