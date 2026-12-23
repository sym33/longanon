#' Create a private, process-local DP release session
#'
#' Reserves each declared budget before invoking one of the package's registered
#' DP constructors. Failed attempts remain charged conservatively; rejected
#' over-budget calls do not execute a mechanism or force its data argument.
#' R-based mechanisms use a private L'Ecuyer stream, so resetting the application's
#' global seed does not reuse their noise within this session. OpenDP uses its
#' own backend randomness. Standard-R noise is still not hardened secure noise.
#'
#' This is an accidental-misuse guard in ONE trusted R process, not an adversarial
#' publication service. Cloning, serialising/restoring state, bypassing the API,
#' omitted calls and private audit publication remain outside its enforcement.
#' Forked-process use is rejected. The session contains secret RNG state: NEVER
#' publish it. Requires the Inversion normal sampler for exact state restoration.
#' @param epsilon_limit Positive finite whole-patient sequential budget limit.
#' @param delta_limit Finite limit in [0,1).
#' @return PRIVATE la_release_session environment with process-local state.
#' @export
#' @examples
#' s <- release_session(.5,1e-5)
#' print(s)
release_session <- function(epsilon_limit,delta_limit) {
  scalar(epsilon_limit,"epsilon_limit"); scalar(delta_limit,"delta_limit",0,strict=FALSE)
  if(delta_limit>=1) stop("delta_limit must be < 1.")
  if(RNGkind()[2L]!="Inversion") stop("Use the Inversion normal sampler for isolated session RNG.")
  initial <- sample.int(.Machine$integer.max,1L)
  s <- new.env(parent=emptyenv())
  s$epsilon_limit <- epsilon_limit; s$delta_limit <- delta_limit
  s$pid <- Sys.getpid()
  s$rng <- withr::with_seed(initial, rngtools::RNGseed(),
                            .rng_kind = "L'Ecuyer-CMRG",
                            .rng_normal_kind = "Inversion",
                            .rng_sample_kind = "Rejection")
  s$ledger <- data.frame(call=integer(),method=character(),epsilon=numeric(),delta=numeric(),status=character())
  class(s) <- "la_release_session"
  s
}
assert_session <- function(s) {
  if(!inherits(s,"la_release_session")||!is.environment(s)||!identical(s$pid,Sys.getpid()))
    stop("Session must be used in its creating R process; cloned/forked use is unsupported.")
  scalar(s$epsilon_limit,"session epsilon limit"); scalar(s$delta_limit,"session delta limit",0,strict=FALSE)
  if(s$delta_limit>=1||!is.data.frame(s$ledger)||!is.integer(s$rng)) stop("Malformed session state.")
  invisible(s)
}
with_session_rng <- function(s,expr) {
  if(RNGkind()[2L]!="Inversion") stop("Use the Inversion normal sampler for session RNG restoration.")
  la_preserve_rng()
  rngtools::RNGseed(s$rng)
  tryCatch(force(expr), finally = {
    s$rng <- rngtools::RNGseed()
  })
}

#' Request one registered DP release within a private session
#' @param session Private release_session object.
#' @param method Registered constructor name: dp_mean_curve, dp_mean_panel,
#'   dp_functional_mean, opendp_functional_mean, or rr_event_states.
#' @param x Input object; not forced if budget preflight fails.
#' @param args Fully named public constructor arguments, excluding x.
#' @return Only the public release object. Session ledger/RNG state is not attached.
#'   Reservations persist on failure; public diagnostic publication is not covered.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
#' s <- release_session(.5,1e-5)
#' session_release(s,"dp_mean_curve",x,list(epsilon=.2,delta=1e-6,bound=40,
#'   components=2,public_n=6,grid=1:3))
session_release <- function(session,method,x,args) {
  assert_session(session)
  allowed <- c("dp_mean_curve","dp_mean_panel","dp_functional_mean","opendp_functional_mean","rr_event_states")
  if(!is.character(method)||length(method)!=1L||is.na(method)||!method %in% allowed)
    stop("Use a registered whole-patient DP constructor.")
  if(!is.list(args)||!length(args)||is.null(names(args))||anyNA(names(args))||
     any(!nzchar(names(args)))||anyDuplicated(names(args))||"x" %in% names(args))
    stop("Provide fully named public arguments excluding x.")
  fn <- get(method,envir=asNamespace("longanon"),inherits=FALSE)
  if(!all(names(args) %in% names(formals(fn)))) stop("Unknown constructor argument.")
  epsilon <- args$epsilon
  pure <- method %in% c("rr_event_states","opendp_functional_mean")
  delta <- if(pure) 0 else args$delta
  scalar(epsilon,"epsilon"); scalar(delta,"delta",0,strict=FALSE)
  if(!pure && (epsilon>=1||delta<=0||delta>=1)) stop("Invalid Gaussian budget.")
  if(RNGkind()[2L]!="Inversion") stop("Use the Inversion normal sampler for isolated session RNG.")
  used_epsilon <- sum(session$ledger$epsilon); used_delta <- sum(session$ledger$delta)
  if(used_epsilon+epsilon>session$epsilon_limit||used_delta+delta>session$delta_limit)
    stop("Session budget exceeded before mechanism execution.")
  i <- nrow(session$ledger)+1L
  session$ledger <- rbind(session$ledger,data.frame(call=i,method=method,epsilon=epsilon,delta=delta,status="reserved"))
  success <- FALSE
  on.exit(if(!success) session$ledger$status[i] <- "failed_charged",add=TRUE)
  result <- with_session_rng(session,do.call(fn,c(list(x=x),args)))
  result <- if(inherits(result,"la_panel_release")) validate_panel_release(result) else validate_release(result)
  if(!identical(as.numeric(result$privacy$epsilon),as.numeric(epsilon))||
     !identical(as.numeric(result$privacy$delta),as.numeric(delta)))
    stop("Returned privacy declaration does not match reserved budget.")
  session$ledger$status[i] <- "returned"; success <- TRUE
  result
}

#' Inspect a private session's reservations without its RNG state
#' @param session Private process-local session.
#' @return PRIVATE limits, used budgets and call ledger. This is not a public DP audit.
#' @export
session_status <- function(session) {
  assert_session(session)
  list(epsilon_limit=session$epsilon_limit,delta_limit=session$delta_limit,
       epsilon_used=sum(session$ledger$epsilon),delta_used=sum(session$ledger$delta),
       calls=session$ledger,scope="PRIVATE local reservations, not an external publication certificate.")
}
#' @export
#' @rdname release_session
#' @param x A private session.
#' @param ... Unused.
print.la_release_session <- function(x,...) {
  z <- session_status(x)
  cat("PRIVATE process-local release session\n")
  cat("Reserved epsilon:",z$epsilon_used,"/",z$epsilon_limit,"; delta:",z$delta_used,"/",z$delta_limit,"\n")
  cat("Do not publish session/RNG state; not a hardened privacy service.\n")
  invisible(x)
}
