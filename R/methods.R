#' Microaggregate complete regular trajectories
#'
#' Greedily forms groups of size k by distance to a farthest trajectory, appends
#' any remainder to the last group, and replaces each group by its mean curve.
#' This is a simple deterministic whole-curve baseline, not an implementation of
#' FLIP or a claim of optimal microaggregation. All numeric coordinates and the
#' entire common time grid form the released signature. Identical signatures
#' occur at least k times. It does not provide differential privacy or protection
#' against sensitive-attribute inference, external knowledge or repeated releases.
#' @param x Regular la_data.
#' @param k Minimum group size, at least two.
#' @return A la_release with new identifiers and no source mapping.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
#' anonymize_curves(x, k=2)
anonymize_curves <- function(x, k=5L) {
  x <- assert_data(x, "regular")
  scalar(k,"k",2,TRUE,FALSE)
  m <- trajectory_matrix(x); n <- nrow(m)
  if (k>n) stop("k exceeds subject count.")
  groups <- curve_groups(m,k)
  grid <- unique(x$data$time)
  values <- unlist(lapply(groups,function(g)
    rep(colMeans(m[g,,drop=FALSE]),times=length(g))),use.names=FALSE)
  if(any(!is.finite(values))) stop("Mean trajectory overflow; rescale units.")
  out <- data.frame(id=rep(paste0("r",seq_len(n)),each=length(grid)),
                    time=rep(grid,n),value=values)
  release(out,x$type,"curve_microaggregation",
          list(scope="k-anonymity of complete released curve signatures only",k=k),
          list(k=k))
}

#' Generalise and suppress irregular trajectories or event sequences
#'
#' Time and numeric values are represented by midpoints of fixed bins. Events
#' may be mapped through a public, named generalisation vector. Colliding times
#' within a subject are rejected rather than silently aggregated. Entire records
#' with fewer than k identical generalised full sequences are suppressed. This
#' is an exact-signature baseline, not FCLA or (k,beta)-privacy. Sequence length,
#' order, generalised times and values all enter the signature. Suppression may
#' remove every subject. No sensitive-attribute or DP guarantee is made.
#' @param x Irregular or events la_data.
#' @param k Minimum signature frequency, at least two.
#' @param time_width Positive time-bin width, with origin zero.
#' @param value_width Positive measurement-bin width for irregular data.
#' @param event_map Named character vector covering all input event labels,
#'   or NULL to retain labels. Define from public domain knowledge.
#' @return A la_release; suppression counts are private diagnostics.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:4,each=2),time=rep(c(1,4),4),
#'                 value=rep(c("A","B"),4))
#' anonymize_sequences(la_data(d,"events"),k=2,time_width=2)
anonymize_sequences <- function(x, k=5L, time_width=1, value_width=NULL,
                                event_map=NULL) {
  x <- assert_data(x,c("irregular","events"))
  scalar(k,"k",2,TRUE,FALSE); scalar(time_width,"time_width")
  d <- x$data
  d$time <- (floor(d$time/time_width)+0.5)*time_width
  if (anyDuplicated(d[c("id","time")]))
    stop("Time bins merge observations; use a smaller time_width.")
  if (x$type=="irregular") {
    scalar(value_width,"value_width")
    d$value <- (floor(d$value/value_width)+0.5)*value_width
  } else if (!is.null(event_map)) {
    if (!is.character(event_map) || is.null(names(event_map)) ||
        anyDuplicated(names(event_map)) || anyNA(event_map) ||
        any(!nzchar(event_map)) || !all(d$value %in% names(event_map)))
      stop("event_map must unambiguously cover every event.")
    d$value <- unname(event_map[d$value])
  }
  if (any(!is.finite(d$time)) || (is.numeric(d$value) && any(!is.finite(d$value))))
    stop("Binning overflow; change widths or units.")
  parts <- split(d,d$id)
  # serialize avoids delimiter collisions and numeric rounding collisions.
  signatures <- vapply(parts,function(z) paste(as.integer(serialize(
    list(time=z$time,value=z$value),NULL,version=2)),collapse=","),character(1))
  counts <- table(signatures)
  keep <- which(unname(counts[signatures])>=k)
  out <- d[FALSE,,drop=FALSE]
  if (length(keep)) {
    # Randomize retained-subject order before assigning aliases; sorted source
    # roster order must not supply an implicit linkage map.
    keep <- keep[sample.int(length(keep))]
    out <- do.call(rbind,lapply(seq_along(keep),function(j) {
      z <- parts[[keep[j]]]; z$id <- paste0("r",j); z
    }))
    rownames(out) <- NULL
  }
  release(out,x$type,"sequence_generalisation_suppression",
    list(scope="k-anonymity of full generalised sequence signatures only",k=k),
    list(k=k,time_width=time_width,value_width=value_width,event_map=event_map))
}

#' Release a differentially private projected mean curve
#'
#' Uses a fixed orthonormal discrete cosine basis, L2 clipping of each patient's
#' coefficient vector, and the classical Gaussian mechanism. Adjacency replaces
#' one entire trajectory in a fixed, public-size cohort. Sensitivity is 2C/n.
#' Sigma = sensitivity * sqrt(2 log(1.25/delta))/epsilon for 0 < epsilon < 1.
#' Grid, basis size, bound, n and tuning choices must be public or independently
#' privatised. No input-dependent diagnostics are included in the release.
#' The target is the projected, clipped mean, not the unmodified population mean.
#' R's RNG is suitable for research, not a hardened cryptographic DP service;
#' do not disclose seeds/state or reuse noise across releases. Budgets compose.
#' @param x Regular la_data.
#' @param epsilon Privacy parameter strictly between zero and one.
#' @param delta Failure probability strictly between zero and one.
#' @param bound Public positive L2 bound for each coefficient vector.
#' @param components Number of fixed cosine basis components.
#' @param public_n Public fixed cohort size; must equal input subject count.
#' @param grid Public fixed numeric time grid; must match every subject.
#' @return A la_release containing a single aggregate curve.
#' @references Dwork and Roth (2014), The Algorithmic Foundations of
#' Differential Privacy, Appendix A. doi:10.1561/0400000042.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
#' dp_mean_curve(x,epsilon=.5,delta=1e-6,bound=40,components=2,public_n=6,grid=1:3)
dp_mean_curve <- function(x, epsilon, delta, bound, components, public_n, grid) {
  x <- assert_data(x,"regular")
  scalar(epsilon,"epsilon"); scalar(delta,"delta"); scalar(bound,"bound")
  if (epsilon>=1 || delta>=1) stop("Require epsilon < 1 and delta < 1.")
  scalar(components,"components",1,TRUE,FALSE)
  scalar(public_n,"public_n",1,TRUE,FALSE)
  check_grid(grid)
  m <- trajectory_matrix(x); tt <- ncol(m)
  if(length(grid)!=tt || !all(grid==unique(x$data$time)))
    stop("Input times do not match the fixed public grid.")
  if (public_n!=nrow(m)) stop("Input size does not match public_n.")
  if (components>tt) stop("Too many components.")
  b <- cosine_basis(tt,components)
  a <- clip_coefficients(m %*% b,bound)
  sigma <- gaussian_noise_scale(epsilon,delta,bound,public_n)
  noisy <- colMeans(a)+stats::rnorm(components,sd=sigma)
  d <- data.frame(id="aggregate",time=grid,value=as.vector(b%*%noisy))
  if(any(!is.finite(d$value))) stop("DP reconstruction overflow; rescale units.")
  release(d,x$type,"dp_projected_mean",
    list(scope="Mathematical whole-patient replace-one DP aggregate; public grid and n",
         assurance="Textbook mechanism; standard R RNG/floating point, not security-audited",
         epsilon=epsilon,delta=delta),
    list(bound=bound,components=components,public_n=public_n,grid=grid,sigma=sigma))
}

curve_groups <- function(m,k) {
  # A common positive rescaling preserves Euclidean ordering while avoiding
  # squared-distance overflow/underflow at extreme measurement units.
  scale <- max(abs(m))
  distance_data <- if(scale>0) m/scale else m
  n <- nrow(m)
  left <- seq_len(n); groups <- list()
  while (length(left)>=2*k) {
    a <- distance_data[left,,drop=FALSE]
    center <- colMeans(a)
    dist <- rowSums(sweep(a,2,center)^2)
    anchor <- left[which.max(dist)]
    near <- order(rowSums(sweep(a,2,distance_data[anchor,])^2))
    chosen <- left[near[seq_len(k)]]
    groups[[length(groups)+1L]] <- chosen
    left <- setdiff(left,chosen)
  }
  groups[[length(groups)+1L]] <- left
  groups
}

cosine_basis <- function(tt,components) {
  b <- outer((seq_len(tt)-.5)/tt,0:(components-1L),function(a,j) cos(pi*a*j))
  sweep(b,2,c(1/sqrt(tt),rep(sqrt(2/tt),components-1L)),"*")
}
clip_coefficients <- function(a,bound) {
  if(any(!is.finite(a))) stop("Projection overflow; rescale input.")
  for(i in seq_len(nrow(a))) {
    largest <- max(abs(a[i,]))
    if(largest>0) {
      unit <- a[i,]/largest
      norm_unit <- sqrt(sum(unit^2))
      if(largest>bound/norm_unit) a[i,] <- unit*(bound/norm_unit)
    }
  }
  a
}
gaussian_noise_scale <- function(epsilon,delta,bound,n) {
  sigma <- (bound/n*2)*sqrt(2*(log(1.25)-log(delta)))/epsilon
  if(!is.finite(sigma)||sigma<=0) stop("Noise scale overflow/underflow.")
  sigma
}
