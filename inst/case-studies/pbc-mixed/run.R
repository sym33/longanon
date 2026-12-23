# Usage: Rscript --vanilla run.R NEW_LOCAL_OUTPUT
args <- commandArgs(TRUE)
if (length(args) != 1L || file.exists(args[1])) stop("Supply one new output directory.")
if (!requireNamespace("sdcMicro", quietly=TRUE) ||
    !requireNamespace("survival", quietly=TRUE)) stop("Install survival and sdcMicro.")
library(longanon)
source(system.file("case-studies","pbc-mixed","reader.R",package="longanon"))
set.seed(62813)
out <- args[1]
dir.create(out, recursive=TRUE)
raw <- survival::pbcseq
ids <- sort(unique(raw$id))
window <- c(0,365,1095)
# The domain is part of the publicly declared statistic.
log_domain <- c(-4,6)
recorded <- is.finite(raw$bili) & raw$bili > 0
stopifnot(all(is.na(raw$bili) | recorded))
raw$log_bili <- pmax(log_domain[1], pmin(log_domain[2], log2(raw$bili)))
clipped <- sum(recorded & abs(raw$log_bili-log2(raw$bili)) > 0)
at <- match(ids,raw$id)
roster <- data.frame(id=as.character(ids), sensitive=as.character(raw$trt[at]))
stopifnot(!anyNA(roster$sensitive), all(raw$trt == raw$trt[at][match(raw$id,ids)]))
visits <- split(raw, factor(raw$id, levels=ids))
ends <- vapply(visits, function(d) max(d$day), numeric(1))
episodes <- data.frame(id=roster$id, episode_id=roster$id, start=0,end=ends)
measure <- function(variable,value,categorical=FALSE) {
  data.frame(observation_id=paste(variable,seq_len(nrow(raw)),sep="_"),
    episode_id=as.character(raw$id),variable=variable,time=raw$day,
    value=if(categorical) NA_real_ else value,
    status=ifelse(is.na(value),"missing","observed"),
    label=if(categorical) as.character(value) else NA_character_)
}
measurements <- rbind(measure("log_bili",raw$log_bili),
  measure("albumin",raw$albumin),measure("edema",raw$edema,TRUE),
  measure("ascites",raw$ascites,TRUE))
dictionary <- data.frame(variable=c("log_bili","albumin","edema","ascites"),
  kind=c("numeric","numeric","categorical","categorical"),
  unit=c("log2 bilirubin","recorded albumin","category","category"))
history <- longitudinal_history(roster,episodes,measurements,dictionary=dictionary,
                                 time_unit="days",time_reference="person")
change_task <- longitudinal_task("change","bilirubin_change",variable="log_bili",
                                  baseline=window[1:2],window=window[2:3])
# An explicit per-person projection gives MDAV both windows as well as
# recording intensity and numerical and categorical follow-up summaries.
average <- function(x) if (all(is.na(x))) 0 else mean(x,na.rm=TRUE)
summary <- function(d) {
  early <- d$day < window[2]
  late <- d$day >= window[2] & d$day < window[3]
  bili_early <- early & !is.na(d$log_bili)
  bili_late <- late & !is.na(d$log_bili)
  c(early=average(d$log_bili[bili_early]),late=average(d$log_bili[bili_late]),
    eligible=as.numeric(any(bili_early) && any(bili_late)),
    n_early=sum(bili_early),n_late=sum(bili_late),
    albumin=average(d$albumin[early | late]),
    edema=average(d$edema[early | late] > 0),
    ascites=average(d$ascites[early | late] == 1),
    ascites_observed=sum(!is.na(d$ascites[early | late])))
}
projection <- as.data.frame(do.call(rbind,lapply(visits,summary)))
eligible <- as.logical(projection$eligible)
projection$eligible <- NULL
# Eligibility is conveyed in both matched products. Group within its two
# levels so the centroid means are preserved over exactly the eligible roster.
centroid_rows <- projection
for (flag in c(FALSE,TRUE)) {
  ix <- which(eligible == flag)
  fit <- sdcMicro::microaggregation(projection[ix,],aggr=8,method="mdav")
  centroid_rows[ix,] <- fit$mx
}
key <- paste(eligible,apply(centroid_rows,1,function(z) paste(sprintf("%.17g",z),collapse="|")))
group <- sprintf("g%03d",match(key,unique(key)))
public_centroids <- data.frame(group=group,eligible=eligible,sensitive=roster$sensitive,centroid_rows)
public_centroids <- public_centroids[sample.int(nrow(public_centroids)),]
rownames(public_centroids) <- NULL
centroids <- list(data=public_centroids,change_domain=c(-diff(log_domain),diff(log_domain)),
                  windows=window,target="recorded within-patient change >= 1 log2 unit")
sets <- anonymize(history,k=8,confidence=1,tasks=change_task,
                  control=list(strata=setNames(group,roster$id),time_width=30))
stopifnot(all(table(sets$subjects$stratum)==table(group)),
          all(vapply(split(sets$subjects$block,sets$subjects$stratum),
                     function(z) length(unique(z))==1L,logical(1))))
native <- anonymize(history,k=8,confidence=.75,tasks=change_task,
                    control=list(mixed_metric="hellinger",time_width=30))
truth <- with(projection, (late-early)[eligible])
endpoint_match <- function(points) {
  mean(vapply(truth,function(value) any(abs(points-value) <= 1e-12),logical(1)))
}
protection <- function(g,sensitive) {
  size <- table(g)
  data.frame(minimum=min(size), median_unit=median(as.integer(size[g])),
             maximum=max(size), largest_share=max(prop.table(table(g,sensitive),1)))
}
describe_sets <- function(public) {
  audit <- audit_anonymized(public)
  profile <- protection(public$subjects$block,public$subjects$sensitive)
  stopifnot(audit$passed, profile$minimum == audit$minimum_support,
            abs(profile$largest_share-audit$maximum_posterior)<1e-12)
  b <- subset(public$task_bounds,eligible > 0)
  cbind(profile,exact_statistic_match=endpoint_match(c(b$lower,b$upper)))
}
result <- rbind(
  cbind(product="sdcMicro MDAV centroids",read_pbc_answer(centroids),
    protection(group,roster$sensitive),
    exact_statistic_match=endpoint_match(with(public_centroids,(late-early)[eligible]))),
  cbind(product="longanon matched groups",read_pbc_answer(sets),describe_sets(sets)),
  cbind(product="longanon native Hellinger",read_pbc_answer(native),describe_sets(native)))
source_fraction <- mean(truth>=1)
source_mean <- mean(truth)
stopifnot(all(result$eligible==length(truth)),all(result$minimum>=8),
          all(source_fraction>=result$proportion_lower-1e-12),
          all(source_fraction<=result$proportion_upper+1e-12),
          all(source_mean>=result$mean_lower-1e-12),
          all(source_mean<=result$mean_upper+1e-12),
          all(unlist(result[1,c("minimum","median_unit","maximum","largest_share")]) ==
              unlist(result[2,c("minimum","median_unit","maximum","largest_share")])),
          abs(result$mean_lower[1]-source_mean)<1e-12, result$largest_share[3]<=.75)
write.csv(result,file.path(out,"profiles.csv"),row.names=FALSE)
write.csv(data.frame(roster=length(ids),visits=nrow(raw),eligible=length(truth),
                     clipped=clipped,source_fraction=source_fraction,source_mean=source_mean,
                     survival_version=as.character(packageVersion("survival")),
                     sdcmicro_version=as.character(packageVersion("sdcMicro")),
                     longanon_version=as.character(packageVersion("longanon"))),
          file.path(out,"source-summary.csv"),row.names=FALSE)
saveRDS(centroids,file.path(out,"centroids.rds"))
saveRDS(sets,file.path(out,"matched-sets.rds"))
saveRDS(native,file.path(out,"native-sets.rds"))
# After writing the products, choose further questions. The public
# threshold reader receives only the reloaded product and the cutoffs.
ratio <- c(1, 1.5, 2, 3, 4)
cutoffs <- log2(ratio)
read_thresholds <- function(file) {
  analyse_anon(readRDS(file.path(out, file)),
               thresholds=list(bilirubin_change=cutoffs))$answers
}
matched <- read_thresholds("matched-sets.rds")
native_grid <- read_thresholds("native-sets.rds")
centroid_file <- readRDS(file.path(out,"centroids.rds"))
centroid_grid <- do.call(rbind,lapply(cutoffs,function(t) read_pbc_answer(centroid_file,t)))
source_grid <- vapply(cutoffs,function(t) mean(truth >= t),numeric(1))
# Baseline: an exact direct count for the single predeclared question.
direct <- data.frame(task="bilirubin_change",threshold=1,
                     crossings=sum(truth >= 1),eligible=length(truth))
write.csv(direct,file.path(out,"direct-count.csv"),row.names=FALSE)
grid <- data.frame(ratio=ratio,threshold=cutoffs,eligible=matched$eligible_units,
  source=source_grid,centroid_lower=centroid_grid$proportion_lower,
  centroid_upper=centroid_grid$proportion_upper,sets_lower=matched$lower,
  sets_upper=matched$upper,native_lower=native_grid$lower,native_upper=native_grid$upper,
  direct_lower=ifelse(cutoffs<=1,direct$crossings/direct$eligible,0),
  direct_upper=ifelse(cutoffs>=1,direct$crossings/direct$eligible,1))
stopifnot(all(matched$eligible_units==length(truth)),all(native_grid$eligible_units==length(truth)),
  all(centroid_grid$eligible==length(truth)),identical(matched$threshold,cutoffs),
  identical(native_grid$threshold,cutoffs))
for (prefix in c("centroid","sets","native","direct")) {
  lower <- grid[[paste0(prefix,"_lower")]]
  upper <- grid[[paste0(prefix,"_upper")]]
  stopifnot(all(lower<=source_grid+1e-12),all(upper>=source_grid-1e-12),
            all(diff(lower)<=0),all(diff(upper)<=0))
}
write.csv(grid,file.path(out,"threshold-profiles.csv"),row.names=FALSE)
print(result,row.names=FALSE)
print(grid,row.names=FALSE)
