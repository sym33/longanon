args<-commandArgs(TRUE);stopifnot(length(args)==3L,!file.exists(args[3]))
library(longanon)
r<-readRDS(args[1]);queries<-readRDS(args[2])
saveRDS(evaluate_interval_product(r,queries,return_units=TRUE),args[3])
