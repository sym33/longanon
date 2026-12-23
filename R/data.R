#' Construct a validated longitudinal data object
#'
#' Times must be finite numeric values in a documented common unit. Convert dates
#' explicitly before construction. Each subject-time pair must be unique; event
#' ties require an explicit ordering/time convention. Missing values are rejected.
#' Regular data require a common equally spaced grid. Numeric observations must
#' be finite. Event values must be nonempty character or factor labels.
#' @param data A data frame in long format.
#' @param type One of regular, irregular, events.
#' @param id,time,value Names of subject, time and observation columns.
#' @return A validated `la_data` object; identifiers remain private.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:4, each=3), time=rep(1:3,4),
#'                         value=seq_len(12)), "regular")
la_data <- function(data, type = c("regular", "irregular", "events"),
                    id = "id", time = "time", value = "value") {
  type <- match.arg(type)
  if(!all(vapply(list(id,time,value),function(s)
    is.character(s)&&length(s)==1L&&!is.na(s)&&nzchar(s),logical(1))))
    stop("Column names must be single nonempty strings.")
  cols <- c(id, time, value)
  if (!is.data.frame(data) || anyDuplicated(names(data)) || anyDuplicated(cols) ||
      !all(cols %in% names(data))) stop("Provide distinct existing column names.")
  if(!is.atomic(data[[id]]) || !is.null(dim(data[[id]])) || anyNA(data[[id]])) stop("Invalid subject identifiers.")
  d <- data.frame(id=as.character(data[[id]]), time=data[[time]],
                  value=data[[value]], stringsAsFactors=FALSE)
  if (!nrow(d) || anyNA(d) || any(!nzchar(d$id)))
    stop("Data must be nonempty and complete, with nonempty identifiers.")
  if ((!is.numeric(d$time) || is.complex(d$time) || !is.null(dim(d$time))) || any(!is.finite(d$time)))
    stop("Time must be finite numeric in a common explicit unit.")
  if (type == "events") {
    if (!is.character(d$value) && !is.factor(d$value))
      stop("Events must be character or factor labels.")
    d$value <- as.character(d$value)
    if (any(!nzchar(d$value))) stop("Event labels must be nonempty.")
  } else if ((!is.numeric(d$value) || is.complex(d$value) || !is.null(dim(d$value))) || any(!is.finite(d$value))) {
    stop("Measurements must be finite numeric.")
  }
  d <- d[order(d$id, d$time), , drop=FALSE]
  if (anyDuplicated(d[c("id", "time")])) stop("Duplicate subject-time pairs.")
  rownames(d) <- NULL
  if (type == "regular") {
    grids <- split(d$time, d$id)
    g <- grids[[1L]]
    if (length(g) < 2L || !all(vapply(grids, identical, logical(1), g)))
      stop("Regular trajectories require an identical grid of at least two points.")
    if (length(g)>2L && max(abs(diff(g)-diff(g)[1L])) >
        1e-8 * max(1, abs(diff(g)[1L]))) stop("Grid must be equally spaced.")
  }
  structure(list(data=d, type=type), class="la_data")
}

assert_data <- function(x, type=NULL) {
  if (!inherits(x, "la_data") || !is.list(x) ||
      !is.character(x$type) || length(x$type)!=1L ||
      !x$type %in% c("regular","irregular","events")) stop("Expected valid la_data.")
  # Revalidate objects that may have been modified after construction.
  y <- la_data(x$data, x$type)
  if (!is.null(type) && !y$type %in% type) stop("Unsupported data type.")
  y
}
scalar <- function(x, name, lower=0, integer=FALSE, strict=TRUE) {
  if (!is.numeric(x) || is.complex(x) || length(x)!=1L || !is.finite(x) ||
      (if(strict) x<=lower else x<lower) || (integer && x!=floor(x)))
    stop(paste("Invalid", name))
  invisible(x)
}
trajectory_matrix <- function(x) {
  ids <- unique(x$data$id)
  matrix(x$data$value,nrow=length(ids),byrow=TRUE)
}
release <- function(d, type, method, privacy, parameters) {
  structure(list(data=d, type=type, method=method, privacy=privacy,
                 parameters=parameters), class="la_release")
}
#' Print release scope without exposing input data
#' @param x A release.
#' @param ... Unused.
#' @return Invisibly returns x.
#' @export
print.la_release <- function(x, ...) {
  cat("longanon release:", x$method, "[", x$type, "]\n")
  cat("Scope:", x$privacy$scope, "\n")
  if(!is.null(x$privacy$assurance)) cat("Implementation:",x$privacy$assurance,"\n")
  cat("Rows:", nrow(x$data), "\n")
  invisible(x)
}

validate_release <- function(x) {
  if(!inherits(x,"la_release") || !is.list(x) ||
     !is.character(x$type) || length(x$type)!=1L ||
     !x$type %in% c("regular","irregular","events") ||
     !is.data.frame(x$data) || !identical(names(x$data),c("id","time","value")))
    stop("Malformed release object.")
  if(!is.character(x$method)||length(x$method)!=1L||is.na(x$method)||!nzchar(x$method)||
     !is.list(x$privacy)||!is.character(x$privacy$scope)||length(x$privacy$scope)!=1L||
     is.na(x$privacy$scope)||!is.list(x$parameters)) stop("Malformed release metadata.")
  if(nrow(x$data)) {
    x$data <- la_data(x$data,x$type)$data
  } else {
    if(!is.character(x$data$id)||!is.numeric(x$data$time)||
       (if(x$type=="events") !is.character(x$data$value) else !is.numeric(x$data$value)))
      stop("Malformed empty release schema.")
  }
  x
}

#' Count complete released trajectory signatures
#'
#' Checks the representation actually present in the release, independent of its
#' claimed method or k. A signature comprises every time and value, preserving
#' order and sequence length. This is a representation-level diagnostic and does
#' not establish protection against external knowledge or attribute inference.
#' Aggregate releases are excluded. Empty releases have no minimum group size.
#' @param released An individual-record la_release.
#' @return A list with subject count, signature count and minimum multiplicity.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
#' audit_signatures(anonymize_curves(x,2))
audit_signatures <- function(released) {
  r <- validate_release(released)
  if(is_aggregate_release(r)) stop("Aggregate has no microdata k claim.")
  z <- split(r$data,r$data$id)
  sig <- vapply(z,function(d) paste(as.integer(serialize(
    list(time=d$time,value=d$value),NULL,version=2)),collapse=","),character(1))
  sizes <- table(sig)
  list(subjects=length(z),signatures=length(sizes),
       minimum_multiplicity=if(length(sizes)) as.integer(min(sizes)) else NA_integer_,
       scope="Multiplicity of complete released signatures only.")
}

is_aggregate_release <- function(x) x$method %in% c("dp_projected_mean","dp_functional_mean","opendp_functional_mean")
