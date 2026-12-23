# Usage: Rscript --vanilla receive.R SAVED_PRODUCT.rds [RATIO ...]
args <- commandArgs(TRUE)
if (!length(args)) stop("Supply one saved public product and optional positive ratios.")
ratio <- if (length(args) > 1L) as.numeric(args[-1L]) else c(1,1.5,2,3,4)
if (any(!is.finite(ratio)) || any(ratio <= 0) || anyDuplicated(ratio))
  stop("Supply distinct positive finite ratios.")
public <- readRDS(args[1])
if (inherits(public,"la_history_release")) {
  print(longanon::analyse_anon(public,thresholds=list(bilirubin_change=log2(ratio))))
} else {
  source(system.file("case-studies","pbc-mixed","reader.R",package="longanon"))
  sizes <- table(public$data$group)
  print(list(minimum_support=min(sizes),
             maximum_category_share=max(prop.table(table(public$data$group,
                                                         public$data$sensitive),1))))
  result <- do.call(rbind,lapply(ratio,function(r) cbind(ratio=r,read_pbc_answer(public,log2(r)))))
  print(result,row.names=FALSE)
}
