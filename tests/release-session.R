library(longanon)
expect_error <- function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
args <- list(epsilon=.2,delta=1e-6,bound=40,components=2,public_n=6,grid=1:3)
set.seed(121); s <- release_session(.4,2e-6)
set.seed(777); global <- .Random.seed
a <- session_release(s,"dp_mean_curve",x,args)
stopifnot(identical(global,.Random.seed))
set.seed(777)
b <- session_release(s,"dp_mean_curve",x,args)
stopifnot(!identical(a$data$value,b$data$value),identical(global,.Random.seed),
          session_status(s)$epsilon_used==.4,!any(c("rng","session") %in% names(a)))
# Data and RNG are untouched on over-budget requests.
forced <- 0L; before <- .Random.seed
expect_error(session_release(s,"dp_mean_curve",{forced <- forced+1L; x},args))
stopifnot(forced==0L,identical(before,.Random.seed),nrow(session_status(s)$calls)==2)
# Failing attempts retain a conservative reservation.
f <- release_session(.5,1e-5)
bad <- args; bad$public_n <- 99
expect_error(session_release(f,"dp_mean_curve",x,bad))
stopifnot(session_status(f)$epsilon_used==.2,session_status(f)$calls$status=="failed_charged")
expect_error(session_release(f,"anonymize_curves",x,list(k=3)))
# Session object from another PID is not silently accepted after fork/restore.
foreign <- release_session(.5,1e-5); foreign$pid <- -1L
expect_error(session_status(foreign))
expect_error(release_session(1,1))
cat("Session preflight, failure charging, RNG isolation and process boundary passed.\n")
