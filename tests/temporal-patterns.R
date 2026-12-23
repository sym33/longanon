library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
ids<-letters[1:8]
d<-do.call(rbind,lapply(ids,function(id)data.frame(id=id,time=c(0,1,2,3,4),
 value=c('origin','A','B','A','context'))))
x<-event_cohort(d,data.frame(id=ids,sensitive=rep(c('a','b'),4)))
r<-anonymize_temporal_events(x,0:6,k=4,confidence=.8,preserve=c('A','B'),suppression='local')
q<-list(recurrent=temporal_query(c('A','B','A'),c(0,5),max_gap=2),
   narrow=temporal_query(c('A','B','A'),c(0,5),max_gap=.25),
   absent=temporal_query('unseen',c(0,5)))
z<-temporal_patterns(r,q,return_units=TRUE)
stopifnot(z$fractions$lower[1]==1,z$fractions$upper[2]==0,
 z$fractions$lower[3]==0,z$fractions$upper[3]==1)
index<-temporal_index(r,c('A','B'))
a<-temporal_patterns(index,q[1:2])
stopifnot(identical(a$fractions,z$fractions[1:2,]),!any(c('audit','subject_map')%in%names(index)))
err(temporal_patterns(index,q[3]))
err(temporal_patterns(list(release=r,audit=list()),q))
err(temporal_query(c('A','B'),min_gap=3,max_gap=2))
err(temporal_query('A',window=c(1,1)))
err(temporal_patterns(r,q,max_states=1))

# Exhaust all nondecreasing integer realisations inside each released interval.
# The oracle searches explicit index combinations, not the production DP.
oracle<-function(labels,t,q) {
 if(length(labels)<length(q$pattern))return(FALSE)
 choices<-combn(seq_along(labels),length(q$pattern),simplify=FALSE)
 any(vapply(choices,function(at)identical(labels[at],q$pattern)&&
   all(t[at]>=q$window[1]&t[at]<q$window[2])&&
   all(diff(t[at])>=q$min_gap&diff(t[at])<=q$max_gap),logical(1)))
}
broad<-anonymize_temporal_events(x,c(0,5),k=4,confidence=.8,
 preserve=c('A','B'),suppression='local')
qq<-list(window=temporal_query(c('A','B','A'),c(1,4),min_gap=.5,max_gap=2),
  full=temporal_query(c('A','B','A'),c(0,5),max_gap=4),
  single=temporal_query('B',c(2,3)))
result<-temporal_patterns(broad,qq)
e<-broad$events[broad$events$id==broad$subjects$id[1],]
grid<-expand.grid(rep(list(0:4),nrow(e)))
for(i in seq_len(nrow(grid))) {
 t<-as.numeric(grid[i,]);if(any(diff(t)<0))next
 for(j in seq_along(qq)) {
  truth<-oracle(e$event,t,qq[[j]])
  stopifnot(result$fractions$lower[j]<=truth,result$fractions$upper[j]>=truth)
 }
}
# Suppressed/unpreserved context may have existed: upper cannot be set to zero.
lost<-r;lost$parameters$preserve<-'B'
lost$events<-lost$events[lost$events$event!='A',]
out<-temporal_patterns(lost,temporal_query(c('A','B','A'),c(0,5),max_gap=2))
stopifnot(out$fractions$lower==0,out$fractions$upper==1)

# The feasible pair (1, 2) survives when shifting a cell one ULP wide.
# The rounded-nearest upper endpoint of the shifted A cell is exactly 2.
four <- letters[1:4]
roster <- data.frame(id = four, sensitive = rep(c("a", "b"), 2))
edge_history <- function(times) {
  event_cohort(data.frame(id = rep(four, each = length(times)),
                          time = rep(times, 4),
                          value = rep(c("origin", "A", "B"), 4)),
               roster)
}
narrow <- anonymize(edge_history(c(0, 1, 2)),
                    breaks = c(0, 1, 1 + 2^-52, 2, 2 + 2^-51, 3), k = 2)
exact_gap <- temporal_query(c("A", "B"), c(0, 3), min_gap = 1, max_gap = 1)
edge_bounds <- temporal_patterns(narrow, exact_gap)$fractions
stopifnot(edge_bounds$lower == 0, edge_bounds$upper == 1,
          identical(temporal_patterns(temporal_index(narrow, c("A", "B")),
                                      exact_gap)$fractions, edge_bounds))

# A occurs strictly after zero, so B at time 2 cannot certify a gap of 2.
# Subtracting the A cell's upper endpoint from 2 rounds up to 2.
not_certain <- anonymize(edge_history(c(0, 2^-54, 2)),
                         breaks = c(0, 2^-53, 2, 3), k = 2)
min_two <- temporal_query(c("A", "B"), c(0, 3), min_gap = 2)
gap_bounds <- temporal_patterns(not_certain, min_two)$fractions
stopifnot(gap_bounds$lower == 0, gap_bounds$upper == 1)

# Removing X projects two gaps onto A and B. Enclose both rounding directions
# and leave a valid query if the mathematical gap exceeds the finite range.
project <- getFromNamespace("la_project_temporal_query", "longanon")
pattern <- c("A", "X", "B")
keep <- c("A", "B")
gaps <- temporal_query(pattern, min_gap = c(2, 3 * 2^-52),
                       max_gap = c(2, 5 * 2^-52))
projected <- project(gaps, keep)
stopifnot(projected$min_gap == 2 + 2^-51, projected$max_gap == 2 + 3 * 2^-51)
overflow <- project(temporal_query(pattern, min_gap = .Machine$double.xmax,
                                   max_gap = .Machine$double.xmax), keep)
stopifnot(overflow$min_gap == .Machine$double.xmax, overflow$max_gap == Inf)
cat("Timed-pattern tests passed, including outward rounding at exact gaps.\n")
