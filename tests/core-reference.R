library(longanon)
if(requireNamespace('flexsynth',quietly=TRUE)&&
   as.character(utils::packageVersion('flexsynth'))=='0.2.1'&&
   requireNamespace('rpart',quietly=TRUE)) {
 source(system.file('core','workflows.R',package='longanon'),local=TRUE)
 original<-getFromNamespace('get_method','flexsynth')('cart');core_register_flex_guard()
 guard<-getFromNamespace('get_method','flexsynth')('cart_singleton_guard')
 set.seed(90);x<-data.frame(a=rnorm(100),b=factor(rep(c('x','y'),50)))
 for(y in list(rnorm(100),factor(rep(c('A','B','C','A'),25)))) {
  control<-flexsynth::synth_control(proper=TRUE)
  set.seed(91);f1<-original$fit(y,x,control);z1<-original$draw(f1,x,100,control)
  set.seed(91);f2<-guard$fit(y,x,control);z2<-guard$draw(f2,x,100,control)
  stopifnot(identical(z1,z2))
 }
 y<-factor(rep('L',100),levels=c('L','M','H'))
 fit<-guard$fit(y,x,control);stopifnot(all(guard$draw(fit,x,100,control)=='L'))
}
if(requireNamespace('sdcMicro',quietly=TRUE)) {
 set.seed(72)
 x<-la_data(data.frame(id=rep(1:12,each=4),time=rep(c(0,.2,.8,2),12),value=rnorm(48)),'irregular')
 r<-anonymize_sdc(x,3);stopifnot(r$type=='irregular',audit_signatures(r)$minimum_multiplicity>=3)
}
