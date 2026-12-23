library(longanon)
expect_error <- function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
a <- dp_mean_curve(x,.2,1e-6,40,2,6,1:3)
b <- dp_mean_curve(x,.3,2e-6,40,2,6,1:3)
panel <- la_panel(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),a=1:18,b=18:1),c("a","b"))
c <- dp_mean_panel(panel,.4,3e-6,40,2,6,1:3)
events <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value="A"),"events")
d <- rr_event_states(events,.5,c("A","B"),1:3,6)
account <- dp_budget(list(a,b,c,d),epsilon_limit=1.4,delta_limit=1e-5)
stopifnot(abs(account$epsilon-1.4)<1e-12,abs(account$delta-6e-6)<1e-15,
          account$nontrivial_bound,account$within_limits,
          !any(c("id","data","value") %in% names(account)))
stopifnot(!dp_budget(list(a,b),epsilon_limit=.4)$within_limits,
          !dp_budget(list(a,b),delta_limit=0)$within_limits,
          is.na(dp_budget(list(a))$within_limits))
# No claimed parallel savings from differing public cohort sizes, and repeated
# object references are conservatively charged rather than guessed as free.
repeated <- dp_budget(list(a,a))
stopifnot(abs(repeated$epsilon-.4)<1e-12,abs(repeated$delta-2e-6)<1e-15)
expect_error(dp_budget(list(anonymize_curves(x,2))))
expect_error(dp_budget(list(anonymize_panel(panel,2))))
expect_error(dp_budget(list()))
expect_error(dp_budget(list(a),delta_limit=1))
expect_error(dp_budget(list(a),epsilon_limit=0))
bad <- a; bad$privacy$epsilon <- -.1; expect_error(dp_budget(list(bad)))
bad <- d; bad$privacy$delta <- .1; expect_error(dp_budget(list(bad)))
# Large delta sums remain visible as trivial bounds, never 'within budget'.
large <- a; large$privacy$delta <- .6
trivial <- dp_budget(list(large,large),epsilon_limit=1,delta_limit=.99)
stopifnot(!trivial$nontrivial_bound,!trivial$within_limits,trivial$delta==1.2)
cat("Declared composition, mixed mechanisms, policy limits and rejection checks passed.\n")
