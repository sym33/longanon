library(longanon)
set.seed(1981)
for(tt in c(7,8)) {
  d <- data.frame(id=rep("original",tt),time=seq_len(tt),a=rnorm(tt),b=rnorm(tt))
  x <- la_panel(d,c("a","b")); r <- augment_phase(x,copies=3)
  a <- fft(d$a); b <- fft(d$b)
  for(z in split(r$data,r$data$id)) {
    aa <- fft(z$a); bb <- fft(z$b)
    stopifnot(max(abs(Mod(aa)^2-Mod(a)^2))<1e-9,
      max(abs(aa*Conj(bb)-a*Conj(b)))<1e-9,
      abs(mean(z$a)-mean(d$a))<1e-12,!any(z$id=="original"))
  }
  single <- la_data(data.frame(id=d$id,time=d$time,value=d$a))
  stopifnot(nrow(augment_phase(single,2)$data)==2*tt)
}
# Gaussian generator: shape, no private model attached, and zero-variance limit.
x <- la_data(data.frame(id=rep(1:8,each=5),time=rep(seq(0,1,length.out=5),8),value=rep(1:5,8)),"irregular")
spec <- functional_spec(c(0,1),6)
r <- synthesize_functional(x,spec,seq(0,1,length.out=9),12)
p <- predict(fit_functional(x,spec),newdata=seq(0,1,length.out=9))
stopifnot(nrow(r$data)==108,max(abs(r$data$value[1:9]-p$value[1:9]))<1e-7,
  is.null(r$coefficients),is.null(r$ids),is.null(r$covariance),!is.null(r$privacy$scope))
cat("Independent Fourier cross-spectrum identities and degenerate Gaussian limit passed.\n")
stopifnot(summary(r)$subjects==12)
pdf_file <- tempfile(fileext=".pdf")
grDevices::pdf(pdf_file); invisible(plot(r,max_curves=3)); grDevices::dev.off()
stopifnot(file.info(pdf_file)$size>0)
