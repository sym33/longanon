# Deterministic artificial level-shift witness; run with installed longanon.
# Method geometry, public dispersion and achieved support are separate outputs.
library(longanon)
local({
 offsets <- c(-10,10,-9,9,-8,8,-7,7)
 x <- la_data(data.frame(id=rep(paste0('u',1:8),each=4),time=rep(0:3,8),
                         value=rep(0:3,8)+rep(offsets,each=4)))
 q <- longitudinal_task('mean','level_sd',variable='value',options=list(summary='sd'))
 values <- anonymize(x,type='regular',k=2)
 slopes <- anonymize(x,type='regular',method='sts',k=2)
 result <- compare_anon(list(values=values,slopes=slopes),q)
 result$source_sd <- stats::sd(offsets)
 stopifnot(result$method[1]=='native_mdav_euclidean',
  result$method[2]=='native_mdav_sts',result$estimate[1]>9,result$estimate[2]==0,
  identical(result$achieved_support,c(2L,8L)))
 result[c('release','method','grouping','achieved_support','query','estimate','source_sd')]
})
