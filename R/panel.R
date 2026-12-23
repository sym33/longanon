#' Construct aligned regular multichannel trajectories
#'
#' One row per subject and time, with at least two finite numeric channels.
#' Every subject shares one equally spaced grid. Missingness, asynchronous
#' channels and interpolation require explicit preprocessing. Additional columns
#' are excluded. Channels named id or time conflict with canonical columns.
#' @param data Wide data frame.
#' @param channels Distinct channel column names, in public declared order.
#' @param id,time Single subject/time column names.
#' @return A PRIVATE la_panel with canonical wide data and declared channels.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:6,each=4),time=rep(1:4,6),a=1:24,b=24:1)
#' la_panel(d,c("a","b"))
la_panel <- function(data,channels,id="id",time="time") {
  if(!all(vapply(list(id,time),function(z)
      is.character(z)&&length(z)==1L&&!is.na(z)&&nzchar(z),logical(1))))
    stop("Subject/time column names must be single nonempty strings.")
  if(!is.character(channels)||length(channels)<2L||anyNA(channels)||
     any(!nzchar(channels))||anyDuplicated(channels)||any(channels %in% c("id","time")))
    stop("Declare at least two distinct channel names, excluding id and time.")
  if(!is.data.frame(data)||!all(channels %in% names(data))||id %in% channels||time %in% channels)
    stop("Provide existing channels distinct from subject/time columns.")
  reference <- la_data(data,"regular",id,time,channels[1L])
  for(ch in channels) if(!is.numeric(data[[ch]])||is.complex(data[[ch]])||!is.null(dim(data[[ch]]))||
                        any(!is.finite(data[[ch]]))) stop("Channels must be finite real numeric.")
  o <- order(as.character(data[[id]]),data[[time]])
  d <- reference$data[c("id","time")]
  for(ch in channels) d[[ch]] <- data[[ch]][o]
  structure(list(data=d,channels=channels,type="regular_panel"),class="la_panel")
}
assert_panel <- function(x) {
  if(!inherits(x,"la_panel")||!is.list(x)||!identical(x$type,"regular_panel"))
    stop("Expected la_panel.")
  la_panel(x$data,x$channels)
}
panel_matrix <- function(x) {
  n <- length(unique(x$data$id))
  do.call(cbind,lapply(x$channels,function(ch) matrix(x$data[[ch]],nrow=n,byrow=TRUE)))
}
panel_scales <- function(scales,channels) {
  if(is.null(scales)) return(stats::setNames(rep(1,length(channels)),channels))
  if(!is.numeric(scales)||is.complex(scales)||any(!is.finite(scales))||any(scales<=0)||
     is.null(names(scales))||anyNA(names(scales))||anyDuplicated(names(scales))||
     !setequal(names(scales),channels)) stop("scales must be positive finite public values named by channel.")
  scales[channels]
}
panel_frame <- function(m,grid,channels,ids) {
  tt <- length(grid)
  d <- data.frame(id=rep(ids,each=tt),time=rep(grid,length(ids)))
  for(j in seq_along(channels))
    d[[channels[j]]] <- as.vector(t(m[,(j-1L)*tt+seq_len(tt),drop=FALSE]))
  d
}
panel_release <- function(data,channels,method,privacy,parameters,unit="individual") {
  structure(list(data=data,channels=channels,type="regular_panel",method=method,
    privacy=privacy,parameters=parameters,output_unit=unit),class="la_panel_release")
}
validate_panel_release <- function(x) {
  if(!inherits(x,"la_panel_release")||!is.list(x)||!identical(x$type,"regular_panel")||
     !is.character(x$method)||length(x$method)!=1L||is.na(x$method)||!nzchar(x$method)||
     !is.list(x$privacy)||!is.character(x$privacy$scope)||length(x$privacy$scope)!=1L||
     is.na(x$privacy$scope)||!is.list(x$parameters)||
     !is.character(x$output_unit)||length(x$output_unit)!=1L||
     !x$output_unit %in% c("individual","aggregate")||
     !is.data.frame(x$data)||!identical(names(x$data),c("id","time",x$channels)))
    stop("Malformed panel release.")
  x$data <- la_panel(x$data,x$channels)$data
  if(x$output_unit=="aggregate" && length(unique(x$data$id))!=1L)
    stop("Aggregate panel must have exactly one curve per channel.")
  x
}
#' Print a multichannel release without displaying values
#' @param x A la_panel_release.
#' @param ... Unused.
#' @return Invisibly x.
#' @export
print.la_panel_release <- function(x,...) {
  cat("longanon panel release:",x$method,"[",x$output_unit,"]\n")
  cat("Channels:",paste(x$channels,collapse=", "),"\nScope:",x$privacy$scope,"\n")
  if(!is.null(x$privacy$assurance)) cat("Implementation:",x$privacy$assurance,"\n")
  invisible(x)
}

#' Jointly microaggregate complete multichannel profiles
#'
#' Groups concatenated channel-time vectors and assigns the same group mean
#' profile and new subject ID consistently across every channel. This provides
#' k repeated COMPLETE multichannel signatures, not just marginal signatures.
#' Public channel scales define the Euclidean distance units. No DP, attribute
#' inference or repeated-release protection is provided.
#' @param x A la_panel.
#' @param k Minimum group size, integer at least two.
#' @param scales Public positive vector named by channel, or NULL for all ones.
#' @return Individual-record la_panel_release without original ID mapping.
#' @export
#' @examples
#' x <- la_panel(data.frame(id=rep(1:6,each=4),time=rep(1:4,6),a=1:24,b=24:1),c("a","b"))
#' anonymize_panel(x,k=2)
anonymize_panel <- function(x,k=5L,scales=NULL) {
  x <- assert_panel(x); scalar(k,"k",2,TRUE,FALSE)
  scales <- panel_scales(scales,x$channels)
  m <- panel_matrix(x); n <- nrow(m); grid <- unique(x$data$time); tt <- length(grid)
  if(k>n) stop("k exceeds subject count.")
  distance <- sweep(m,2,rep(scales,each=tt),"/")
  if(any(!is.finite(distance))) stop("Channel scaling overflow; change units/scales.")
  groups <- curve_groups(distance,k)
  out <- do.call(rbind,lapply(groups,function(g)
    matrix(rep(colMeans(m[g,,drop=FALSE]),times=length(g)),nrow=length(g),byrow=TRUE)))
  d <- panel_frame(out,grid,x$channels,paste0("r",seq_len(n)))
  if(any(!is.finite(as.matrix(d[x$channels])))) stop("Mean profile overflow; rescale units.")
  panel_release(d,x$channels,"joint_panel_microaggregation",
    list(scope="k-anonymity of complete joint channel-time signatures only",k=k),
    list(k=k,scales=scales))
}

#' Audit complete joint multichannel signature multiplicity
#'
#' Separate per-channel k counts do not imply joint k. This diagnostic counts the
#' entire time grid and all channel values together. It establishes no attribute
#' diversity or general identity-protection claim.
#' @param released Individual-record la_panel_release.
#' @return Subject/signature counts and minimum complete-profile multiplicity.
#' @export
#' @examples
#' x <- la_panel(data.frame(id=rep(1:6,each=4),time=rep(1:4,6),a=1:24,b=24:1),c("a","b"))
#' audit_panel_signatures(anonymize_panel(x,2))
audit_panel_signatures <- function(released) {
  r <- validate_panel_release(released)
  if(r$output_unit!="individual") stop("Aggregate panel has no microdata k claim.")
  parts <- split(r$data,r$data$id)
  sig <- vapply(parts,function(d) paste(as.integer(serialize(
    unname(as.list(d[c("time",r$channels)])),NULL,version=2)),collapse=","),character(1))
  sizes <- table(sig)
  list(subjects=length(parts),signatures=length(sizes),minimum_multiplicity=as.integer(min(sizes)),
       scope="Multiplicity of complete joint channel-time signatures only.")
}

#' Release a jointly clipped differentially private multichannel mean
#'
#' Projects every channel on the same public orthonormal cosine basis after
#' dividing by public scales. Clips the CONCATENATED coefficient vector of each
#' entire patient to one L2 bound. Sensitivity of its fixed-n mean is 2C/n,
#' regardless of channel dependence. One Gaussian mechanism releases all channel
#' means together; epsilon is not a per-channel budget. Reversing public scaling
#' is postprocessing. Output estimates the projected jointly clipped target,
#' not the unmodified mean. No private clipping diagnostics are released.
#' Grid, channels, scales, n, bound and basis size must be public or accounted for
#' separately. Repeated releases compose. Standard R RNG/floating-point caveats
#' apply; this is not a hardened DP deployment.
#' @param x A la_panel.
#' @param epsilon Privacy parameter strictly between zero and one.
#' @param delta Failure probability strictly between zero and one.
#' @param bound Public positive L2 bound for the complete coefficient vector.
#' @param components Positive number of cosine components per channel.
#' @param public_n Fixed public patient count.
#' @param grid Fixed public common grid.
#' @param scales Public positive channel scales, named vector or NULL for ones.
#' @return Aggregate la_panel_release; no patient distribution is released.
#' @export
#' @examples
#' x <- la_panel(data.frame(id=rep(1:6,each=4),time=rep(1:4,6),a=1:24,b=24:1),c("a","b"))
#' dp_mean_panel(x,.5,1e-6,50,2,6,1:4)
dp_mean_panel <- function(x,epsilon,delta,bound,components,public_n,grid,scales=NULL) {
  x <- assert_panel(x); scales <- panel_scales(scales,x$channels)
  scalar(epsilon,"epsilon"); scalar(delta,"delta"); scalar(bound,"bound")
  if(epsilon>=1||delta>=1) stop("Require epsilon < 1 and delta < 1.")
  scalar(components,"components",1,TRUE,FALSE); scalar(public_n,"public_n",1,TRUE,FALSE)
  check_grid(grid)
  n <- length(unique(x$data$id)); tt <- length(unique(x$data$time))
  if(n!=public_n||length(grid)!=tt||!all(grid==unique(x$data$time)))
    stop("Panel must match the fixed public cohort size and grid.")
  if(components>tt) stop("Too many components.")
  basis <- cosine_basis(tt,components)
  coefficients <- do.call(cbind,lapply(x$channels,function(ch)
    (matrix(x$data[[ch]],nrow=n,byrow=TRUE)/scales[[ch]]) %*% basis))
  coefficients <- clip_coefficients(coefficients,bound)
  sigma <- gaussian_noise_scale(epsilon,delta,bound,public_n)
  noisy <- colMeans(coefficients)+stats::rnorm(ncol(coefficients),sd=sigma)
  means <- matrix(unlist(lapply(seq_along(x$channels),function(j)
    as.vector(basis %*% noisy[(j-1L)*components+seq_len(components)])*scales[[j]]),
    use.names=FALSE),nrow=1)
  if(any(!is.finite(means))) stop("Panel reconstruction overflow; rescale units.")
  d <- panel_frame(means,grid,x$channels,"aggregate")
  panel_release(d,x$channels,"dp_joint_panel_mean",
    list(scope="Mathematical whole-patient replace-one DP joint mean; public grid, channels and n",
         assurance="Textbook mechanism; standard R RNG/floating point, not security-audited",epsilon=epsilon,delta=delta),
    list(bound=bound,components=components,public_n=public_n,grid=grid,scales=scales,sigma=sigma),"aggregate")
}
