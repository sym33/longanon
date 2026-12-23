# Frozen held-out definitions; never passed to the grouping constructor.
gr_queries<-function()c(fv_queries(),list(
 new_BC_late=list(type='overlap',labels=c('B','C'),window=c(10,30),threshold=2.6),
 new_AC_partial=list(type='overlap',labels=c('A','C'),window=c(4,15),threshold=1.3),
 new_ABC_recurrence=list(type='recurrence',labels=c('A','B','C'),window=c(0,30),threshold=1.65,slots=1:2),
 new_C_first_end=list(type='time',label='C',slot=1,endpoint='end',threshold=4.8),
 new_B_end_lag=list(type='lag',first=list(label='B',slot=1,endpoint='end'),second=list(label='B',slot=2,endpoint='end'),threshold=10.2),
 new_AC_start_lag=list(type='lag',first=list(label='A',slot=2,endpoint='start'),second=list(label='C',slot=2,endpoint='start'),threshold=.6)))
