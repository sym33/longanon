library(longanon)
expect_error <- function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
spec <- functional_spec(c(0,2),6,degree=3,lambda=.02)
# Partition of unity implies 1' G 1 equals domain length.
stopifnot(abs(sum(spec$gram)-2)<1e-12,all(eigen(spec$gram,symmetric=TRUE)$values>0))
# Independent numerical integration, not the implementation's quadrature rule.
knots <- spec$knots
for(j in 1:6) for(k in 1:6) {
  reference <- integrate(function(t) {
    b <- splines::splineDesign(knots,t,ord=4,outer.ok=TRUE)
    b[,j]*b[,k]
  },0,2,subdivisions=1000,rel.tol=1e-10)$value
  stopifnot(abs(reference-spec$gram[j,k])<1e-9)
}
set.seed(893)
d <- do.call(rbind,lapply(1:12,function(i) {
  t <- sort(c(0,runif(5),1))*2
  data.frame(id=i,time=t,value=1+i/10+sin(t))
}))
x <- la_data(d,"irregular")
f <- fit_functional(x,spec)
stopifnot(all(is.finite(f$coefficients)),nrow(f$diagnostics)==12)
for(i in 1:12) {
  c <- f$coefficients[i,]
  stopifnot(abs(sum(f$coordinates[i,]^2)-as.numeric(crossprod(c,spec$gram%*%c)))<1e-10)
}
# Independent augmented least-squares oracle for the penalised normal equations.
z <- x$data[x$data$id==f$ids[1],]
b <- splines::splineDesign(knots,z$time,ord=4,outer.ok=TRUE)
penalty <- chol(spec$penalty)
augmented <- rbind(b/sqrt(nrow(z)),penalty)
rhs <- c(z$value/sqrt(nrow(z)),rep(0,6))
reference <- qr.solve(augmented,rhs)
stopifnot(max(abs(reference-f$coefficients[1,]))<1e-9)
r <- anonymize_functional(x,spec,seq(0,2,length.out=21),k=3)
stopifnot(audit_signatures(r)$minimum_multiplicity>=3,
          length(unique(r$data$id))==12)
# Fits at actual irregular times, including sparse histories without endpoints.
sparse <- la_data(data.frame(id=rep(1:6,each=2),time=rep(c(.3,1.7),6),value=1:12),"irregular")
expect_error(anonymize_functional(sparse,spec,seq(0,2,length.out=5),2))
rs <- anonymize_functional(sparse,spec,seq(0,2,length.out=5),2,extrapolation="model")
stopifnot(all(is.finite(rs$data$value)))
a <- dp_functional_mean(x,spec,seq(0,2,length.out=21),.5,1e-6,5,12)
stopifnot(length(unique(a$data$id))==1,nrow(a$data)==21,
          abs(dp_budget(list(a))$epsilon-.5)<1e-12,
          evaluate_release(x,a)$aggregate)
expect_error(audit_signatures(a)); expect_error(audit_subsequence(x,a))
expect_error(functional_spec(c(1,0)))
expect_error(functional_spec(c(0,1),3,degree=3))
expect_error(functional_spec(c(0,1),6,ridge=0))
expect_error(dp_functional_mean(x,spec,0:2,1,1e-6,5,12))
expect_error(fit_functional(x,functional_spec(c(0,1),6)))
# Public-spec caches cannot be tampered with to change the clipping norm.
mutated <- spec; mutated$gram[] <- 0; mutated$chol_gram[] <- 0
fm <- fit_functional(x,mutated)
stopifnot(identical(fm$coefficients,f$coefficients),identical(fm$coordinates,f$coordinates))
cat("Functional Gram geometry, independent fit oracle, support policy and release tests passed.\n")
pred <- predict(f,newdata=seq(0,2,length.out=21))
stopifnot(nrow(pred)==12*21,nrow(summary(f))==12)
pdf_file <- tempfile(fileext=".pdf")
grDevices::pdf(pdf_file); invisible(plot(f)); grDevices::dev.off()
stopifnot(file.info(pdf_file)$size>0)
