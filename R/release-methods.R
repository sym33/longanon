#' Summarise a release's emitted representation and declared scope
#' @param object A numeric/event la_release.
#' @param ... Unused.
#' @return A list of method, type, emitted subject/row counts and declared scope.
#'   These are output descriptions, not an independent privacy assessment.
#' @export
summary.la_release <- function(object,...) {
  object <- validate_release(object)
  list(method=object$method,type=object$type,subjects=length(unique(object$data$id)),
       rows=nrow(object$data),aggregate=is_aggregate_release(object),
       declared_scope=object$privacy$scope)
}
#' Plot the emitted numeric curves or event histories
#'
#' Displays only released rows. A visually smooth or plausible result does not
#' establish privacy, fidelity or inferential validity. Selection is by emitted
#' record order; max_curves is a display limit, not a sampling design.
#' @param x la_release.
#' @param y Unused.
#' @param max_curves Positive integer display limit.
#' @param ... Passed to graphics::plot.
#' @return Invisibly returns displayed emitted rows.
#' @export
plot.la_release <- function(x,y=NULL,max_curves=20L,...) {
  x <- validate_release(x); scalar(max_curves,"max_curves",1,TRUE,FALSE)
  ids <- utils::head(unique(x$data$id),max_curves)
  d <- x$data[x$data$id %in% ids,,drop=FALSE]
  if(!nrow(d)) stop("No emitted rows to plot.")
  if(x$type=="events") {
    labels <- sort(unique(d$value)); v <- match(d$value,labels)
    graphics::plot(d$time,v,xlab="Time",ylab="Released event",yaxt="n",...)
    graphics::axis(2,at=seq_along(labels),labels=labels)
  } else {
    graphics::plot(range(d$time),range(d$value),type="n",xlab="Time",ylab="Released value",...)
    for(i in seq_along(ids)) {
      z <- d[d$id==ids[i],]; graphics::lines(z$time,z$value,col=i)
    }
  }
  invisible(d)
}
