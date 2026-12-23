# The auxiliary reader computes comparison bounds for the centroid table.
# For longanon products it calls the public API.
read_pbc_answer <- function(public, threshold=1) {
  if (inherits(public, "la_history_release")) {
    task <- public$parameters$tasks[["bilirubin_change"]]
    a <- longanon::analyse_anon(public, queries=task,
                                thresholds=list(bilirubin_change=threshold))$answers
    mean <- a[is.na(a$threshold), ]
    fraction <- a[!is.na(a$threshold), ]
    stopifnot(nrow(mean) == 1L, nrow(fraction) == 1L,
              mean$eligible_units == fraction$eligible_units)
    return(data.frame(eligible=fraction$eligible_units,
                      proportion_lower=fraction$lower, proportion_upper=fraction$upper,
                      point_fraction=NA_real_, mean_lower=mean$lower, mean_upper=mean$upper))
  }
  groups <- split(public$data, public$data$group)
  eligible <- Filter(function(g) all(g$eligible), groups)
  n <- vapply(eligible, nrow, integer(1))
  change <- vapply(eligible, function(g) g$late[1] - g$early[1], numeric(1))
  domain <- public$change_domain
  limits <- t(vapply(seq_along(n), function(i) {
    if (threshold <= domain[1]) return(rep(n[i], 2L))
    if (threshold > domain[2]) return(c(0, 0))
    r <- 0:n[i]
    total <- n[i]*change[i]
    # Closing the upper endpoint gives a conservative bound when some
    # changes must be strictly below the cutoff.
    candidates <- r[total >= r*threshold + (n[i]-r)*domain[1] - 1e-10 &
                    total <= r*domain[2] + (n[i]-r)*threshold + 1e-10]
    stopifnot(length(candidates) > 0L)
    range(candidates)
  }, numeric(2)))
  data.frame(eligible=sum(n),proportion_lower=sum(limits[,1])/sum(n),
             proportion_upper=sum(limits[,2])/sum(n),
             point_fraction=sum(n*(change >= threshold))/sum(n),
             mean_lower=sum(n*change)/sum(n),mean_upper=sum(n*change)/sum(n))
}
