library(longanon)
path<-Sys.getenv('LONGANON_PRETSA_PYTHON_PATH')
if(nzchar(path)) {
  installed <- system.file("python", "pretsa", package="longanon")
  caches <- function() {
    files <- list.files(installed, pattern="\\.pyc$", all.files=TRUE,
                        recursive=TRUE, full.names=TRUE)
    tools::md5sum(files)
  }
  before <- caches()
  d<-data.frame(id=rep(paste0('p',1:8),each=2),position=rep(1:2,8),event=rep(c('A','B'),8),duration=rep(c(1,2),8))
  for(method in c('pretsa','bf_pretsa','pretsa_star')) {
    r<-anonymize_pretsa(d,2,method=method,python_path=path)
    stopifnot(r$verification$prefix_support_passed,nrow(r$events)==16,
      !any(r$subjects$id %in% d$id))
  }
  stopifnot(identical(caches(), before))
} else message('Optional PRETSA integration not run: set LONGANON_PRETSA_PYTHON_PATH for local dependencies.')
