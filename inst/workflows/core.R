# Reproducible synthetic case studies using the public longanon API.
# Source this file after library(longanon). No private real-data input is accepted.
# Every cohort is an independent Monte Carlo unit. Output is NOT a DP release.
case_matrix <- function(x) {
  do.call(rbind, lapply(split(x$data, x$data$id), function(d) d$value))
}
case_long <- function(m, grid, type="regular") {
  la_data(data.frame(id=rep(sprintf("p%04d", seq_len(nrow(m))), each=ncol(m)),
    time=rep(grid, nrow(m)), value=as.vector(t(m))), type)
}
case_dct <- function(m, r) {
  b <- outer((seq_len(m)-.5)/m, 0:(r-1), function(t,j) cos(pi*t*j))
  sweep(b, 2, c(1/sqrt(m), rep(sqrt(2/m), r-1)), "*")
}
case_clip <- function(z, bound) {
  norms <- sqrt(rowSums(z*z))
  z * pmin(1, bound/pmax(norms, .Machine$double.eps))
}
case_estimands <- function(v, grid) {
  t <- grid-mean(grid)
  c(endpoint=tail(v,1), slope=sum(t*v)/sum(t*t),
    area=sum(diff(grid)*(head(v,-1)+tail(v,-1))/2))
}
case_scores <- function(v, target, grid) {
  c(curve_mse=mean((v-target)^2),
    setNames((case_estimands(v,grid)-case_estimands(target,grid))^2,
      c("endpoint_squared_error","slope_squared_error","area_squared_error")))
}
case_latent <- function(t, intercept, slope, scenario) {
  shape <- switch(scenario, smooth=.5*sin(2*pi*t),
    sharp=.8*exp(-((t-.55)/.06)^2),
    informative=.5*sin(2*pi*t))
  .4 + intercept + slope*(t-.5) + shape
}
case_substream <- function(stream, index) {
  for(j in seq_len(index)) stream <- parallel::nextRNGSubStream(stream)
  stream
}

# A deliberately conservative comparator: keep only safe complete-path strata;
# preserve the entire sensitive roster, then verify the SAME subsequence contract.
# If residual attribute disclosure remains, suppress all events. No optimality claim.
case_path_baseline <- function(problem, k=4L, L=2L, beta=.5) {
  out <- structure(list(subjects=problem$subjects, events=problem$events,
    privacy=list(k=k,L=L,beta=beta,reference_prevalence=c(a=.5,b=.5)),
    parameters=list(time_width=problem$time_width),type="event_patterns"),
    class="la_pattern_release")
  parts <- split(out$events, out$events$id)
  # Row names are not part of an event path.
  signatures <- vapply(parts, function(d) paste(d$event,d$time_lower,
    d$time_upper,collapse="|",sep="@"), "")
  keep <- character()
  for(group in split(names(signatures), signatures)) {
    sa <- out$subjects$sensitive[match(group,out$subjects$id)]
    posterior <- table(factor(sa,levels=c("a","b")))/length(group)
    if(length(group)>=k && all(posterior<=.75)) keep <- c(keep,group)
  }
  out$events <- out$events[out$events$id %in% keep,,drop=FALSE]
  audit <- audit_event_patterns(out, max_patterns=20000)
  if(!audit$passed) out$events <- out$events[FALSE,,drop=FALSE]
  audit <- audit_event_patterns(out, max_patterns=20000)
  stopifnot(audit$complete,audit$passed)
  out$verification <- audit[c("complete","passed","checked_patterns")]
  out
}

run_core_cases <- function(output_dir, repetitions=64L, seed=20261118L, n=96L) {
  stopifnot(is.character(output_dir),length(output_dir)==1L,
    length(repetitions)==1L,is.finite(repetitions),repetitions>=2,
    repetitions==as.integer(repetitions),length(n)==1L,is.finite(n),n>=16,n%%2==0,
    length(seed)==1L,is.finite(seed),seed>=0,seed<=.Machine$integer.max)
  if(dir.exists(output_dir) && length(list.files(output_dir,all.files=TRUE,no..=TRUE)))
    stop("Output directory must be new or empty; existing evidence is never overwritten.")
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  previous_kind <- RNGkind()
  withr::local_preserve_seed()
  on.exit(suppressWarnings(do.call(RNGkind, as.list(previous_kind))), add = TRUE, after = FALSE)
  set.seed(seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
  streams <- vector("list",repetitions); streams[[1]] <- rngtools::RNGseed()
  if(repetitions>1) for(i in 2:repetitions) streams[[i]] <- parallel::nextRNGStream(streams[[i-1]])
  rows <- list(); logs <- list(); examples <- list(); audits <- list()
  add <- function(domain,scenario,cohort,method,values) {
    rows[[length(rows)+1L]] <<- data.frame(domain=domain,scenario=scenario,
      cohort=cohort,method=method,metric=names(values),value=as.numeric(values))
  }
  attempt <- function(domain,scenario,cohort,method,fun) {
    start <- proc.time()[["elapsed"]]; ww <- character()
    answer <- tryCatch(withCallingHandlers(fun(),warning=function(w) {
      ww <<- c(ww,conditionMessage(w)); invokeRestart("muffleWarning")
    }),error=function(e) e)
    failed <- inherits(answer,"error")
    logs[[length(logs)+1L]] <<- data.frame(domain=domain,scenario=scenario,
      cohort=cohort,method=method,status=if(failed) "error" else if(length(ww)) "warning" else "ok",
      message=if(failed) conditionMessage(answer) else paste(ww,collapse="; "),
      elapsed=proc.time()[["elapsed"]]-start)
    if(!failed) add(domain,scenario,cohort,method,answer)
    invisible(answer)
  }
  grid <- seq(0,1,length.out=17); m <- length(grid)
  spec <- functional_spec(c(0,1),n_basis=6,lambda=.01)
  epsilon <- .8; delta <- 1e-6; bound <- 1.8
  for(i in seq_len(repetitions)) {
    cohort_stream <- streams[[i]]
    for(scenario in c("smooth","sharp","informative")) {
      scenario_stream <- cohort_stream
      rngtools::RNGseed(scenario_stream)
      cohort_stream <- case_substream(cohort_stream,100L)
      a <- rnorm(n,sd=.2); b <- rnorm(n,sd=.2)
      truth_matrix <- t(vapply(seq_len(n),function(j) case_latent(grid,a[j],b[j],scenario),numeric(m)))
      target <- colMeans(truth_matrix)
      regular <- case_long(truth_matrix+matrix(rnorm(n*m,sd=.08),n),grid)
      # Observation times depend on subject intercept in the informative scenario.
      parts <- lapply(seq_len(n),function(j) {
        inner <- sort(runif(5))
        if(scenario=="informative") inner <- inner^if(a[j]>0) 3 else (1/3)
        tt <- c(0,inner,1)
        data.frame(id=sprintf("p%04d",j),time=tt,
          value=case_latent(tt,a[j],b[j],scenario)+rnorm(length(tt),sd=.08))
      })
      irregular <- la_data(do.call(rbind,parts),"irregular")
      # Independent held-out patients are drawn BEFORE any method is executed.
      ah <- rnorm(n,sd=.2); bh <- rnorm(n,sd=.2)
      holdout <- t(vapply(seq_len(n),function(j) case_latent(grid,ah[j],bh[j],scenario),numeric(m)))
      holdout_target <- colMeans(holdout)
      raster <- interpolate_curves(irregular,grid,max_gap=1)
      rm <- case_matrix(raster)
      fitted <- fit_functional(irregular,spec)
      fm <- case_matrix(structure(list(data=predict(fitted,newdata=grid)),class="list"))
      for(domain in c("irregular","regular")) {
        methods <- if(domain=="irregular") c("linear_unprotected","spline_unprotected","linear_dp","linear_lowrank_dp","spline_dp") else
          c("original_unprotected","lowrank_dp","fullbasis_dp")
        for(method in methods) attempt(domain,scenario,i,method,function() {
          # Isolate each method's noise; adding/changing another method cannot
          # change cohorts or this method's random draws.
          index <- match(method,c("linear_unprotected","spline_unprotected","linear_dp","linear_lowrank_dp","spline_dp",
            "original_unprotected","lowrank_dp","fullbasis_dp"))
          rs <- case_substream(scenario_stream,index)
          rngtools::RNGseed(rs)
          matrix_input <- if(domain=="irregular") rm else case_matrix(regular)
          if(method=="spline_unprotected") v <- colMeans(fm) else
          if(method %in% c("linear_unprotected","original_unprotected")) v <- colMeans(matrix_input) else {
            session <- release_session(epsilon,delta)
            if(method=="spline_dp") {
              release <- session_release(session,"dp_functional_mean",irregular,
                list(spec=spec,grid=grid,epsilon=epsilon,delta=delta,bound=bound,public_n=n))
            } else {
              rank <- if(method=="lowrank_dp") 5L else if(method=="linear_lowrank_dp") 6L else m
              release <- session_release(session,"dp_mean_curve",if(domain=="irregular") raster else regular,
                list(grid=grid,epsilon=epsilon,delta=delta,bound=bound*sqrt(m),components=rank,public_n=n))
            }
            v <- release$data$value
            reference <- if(domain=="regular") regular else if(method=="spline_dp") irregular else raster
            ev <- evaluate_release(reference,release)
            audits[[length(audits)+1L]] <<- cbind(domain=domain,scenario=scenario,
              cohort=i,method=method,ev$metrics)
          }
          scores <- c(case_scores(v,target,grid),holdout_mean_mse=mean((v-holdout_target)^2))
          if(method=="spline_dp") {
            clipped <- case_clip(fitted$coordinates,bound)
            coef <- backsolve(spec$chol_gram,colMeans(clipped))
            design <- splines::splineDesign(spec$knots,grid,ord=spec$degree+1L)
            pre <- as.vector(design%*%coef)
            scores <- c(scores,model_mse=mean((colMeans(fm)-target)^2),
              clipping_shift_mse=mean((pre-colMeans(fm))^2),
              clipped_fraction=mean(sqrt(rowSums(fitted$coordinates^2))>bound))
          } else if(!grepl("unprotected",method)) {
            rank <- if(method=="lowrank_dp") 5L else if(method=="linear_lowrank_dp") 6L else m
            basis <- case_dct(m,rank); co <- matrix_input%*%basis
            pre <- as.vector(basis%*%colMeans(case_clip(co,bound*sqrt(m))))
            projected <- as.vector(basis%*%colMeans(co))
            scores <- c(scores,model_mse=mean((projected-target)^2),
              clipping_shift_mse=mean((pre-projected)^2),
              clipped_fraction=mean(sqrt(rowSums(co^2))>bound*sqrt(m)))
          }
          if(i==1) examples[[paste(domain,scenario,method,sep="/")]] <<-
            data.frame(time=grid,target=target,estimate=v)
          scores
        })
      }
      # Synthesis: equal number of draws, measured against genuinely new people.
      attempt("synthesis",scenario,i,"functional_gaussian",function() {
        rngtools::RNGseed(case_substream(scenario_stream,10L))
        syn <- synthesize_functional(irregular,spec,grid,n=n,shrinkage=.1)
        sm <- case_matrix(syn)
        c(holdout_mean_mse=mean((colMeans(sm)-holdout_target)^2),
          holdout_covariance_mse=mean((cov(sm)-cov(holdout))^2))
      })
      attempt("synthesis",scenario,i,"resample_fitted",function() {
        rngtools::RNGseed(case_substream(scenario_stream,11L))
        sm <- fm[sample.int(n,n,replace=TRUE),,drop=FALSE]
        c(holdout_mean_mse=mean((colMeans(sm)-holdout_target)^2),
          holdout_covariance_mse=mean((cov(sm)-cov(holdout))^2))
      })
      # Forecast next point: all rows from test patients stay outside training.
      # Holdout noise generated once, independently of either training strategy.
      rngtools::RNGseed(case_substream(scenario_stream,12L))
      test <- holdout+matrix(rnorm(n*m,sd=.08),n)
      train <- case_matrix(regular)
      forecast <- function(z) {
        predictor <- as.vector(z[,-m,drop=FALSE]); response <- as.vector(z[,-1,drop=FALSE])
        model <- lm.fit(cbind(1,predictor),response)
        if(any(!is.finite(model$coefficients))) stop("Singular forecast model.")
        prediction <- model$coefficients[1]+model$coefficients[2]*test[,-m,drop=FALSE]
        mean((prediction-test[,-1,drop=FALSE])^2)
      }
      attempt("augmentation",scenario,i,"original_training",function() c(test_forecast_mse=forecast(train)))
      attempt("augmentation",scenario,i,"phase_training",function() {
        rngtools::RNGseed(case_substream(scenario_stream,13L))
        augmented <- augment_phase(regular,copies=1)
        c(test_forecast_mse=forecast(rbind(train,case_matrix(augmented))))
      })
    }
    # Separate event cohort. All cohort members have an initial entry event.
    rngtools::RNGseed(parallel::nextRNGSubStream(cohort_stream))
    ne <- 48L; sensitive <- setNames(rep(c("a","b"),each=ne/2),sprintf("e%03d",seq_len(ne)))
    for(scenario in c("mixed","attribute_linked","rare_paths")) {
      ev <- do.call(rbind,lapply(seq_len(ne),function(j) {
        middle <- if(scenario=="attribute_linked") if(j<=ne/2) "X" else "Y" else sample(c("X","Y"),1)
        if(scenario=="rare_paths" && j<=6) middle <- paste0("rare",j)
        data.frame(id=names(sensitive)[j],time=c(.2,1.2+runif(1,0,.4),2.2),
          value=c("entry",middle,"exit"))
      }))
      problem <- event_problem(la_data(ev,"events"),sensitive,1)
      for(method in c("binning_unprotected","whole_path_suppression","bounded_patterns"))
        attempt("events",scenario,i,method,function() {
          candidate <- if(method=="bounded_patterns")
            anonymize_event_patterns(problem,k=4,L=2,beta=.5,reference=c(a=.5,b=.5),max_patterns=20000) else
            if(method=="whole_path_suppression") case_path_baseline(problem) else
            structure(list(subjects=problem$subjects,events=problem$events,
              privacy=list(k=4,L=2,beta=.5,reference_prevalence=c(a=.5,b=.5))),class="la_pattern_release")
          audit <- evaluate_event_patterns(problem,candidate)
          if(method!="binning_unprotected") stopifnot(audit$privacy$complete,audit$privacy$passed)
          count <- function(e,label) sum(e$event==label)/ne
          original_transition <- mean(vapply(split(problem$events,problem$events$id),function(d)
            any(head(d$event,-1)=="entry" & tail(d$event,-1)=="X"),logical(1)))
          transition <- sum(vapply(split(candidate$events,candidate$events$id),function(d)
            nrow(d)>1 && any(head(d$event,-1)=="entry" & tail(d$event,-1)=="X"),logical(1)))/ne
          c(event_retention=nrow(candidate$events)/nrow(problem$events),
            empty_history_fraction=mean(!candidate$subjects$id %in% candidate$events$id),
            x_burden_squared_error=(count(candidate$events,"X")-count(problem$events,"X"))^2,
            transition_squared_error=(transition-original_transition)^2,
            bounded_contract_pass=as.numeric(audit$privacy$complete && audit$privacy$passed))
        })
    }
    if(i%%16==0) message("Completed ",i," independent cohorts per scenario.")
  }
  raw <- do.call(rbind,rows); runs <- do.call(rbind,logs)
  key <- interaction(raw$domain,raw$scenario,raw$method,raw$metric,drop=TRUE)
  summary <- do.call(rbind,lapply(split(raw,key),function(d) {
    result <- d[1,c("domain","scenario","method","metric")]
    nn <- nrow(d); se <- if(nn>1) sd(d$value)/sqrt(nn) else NA_real_
    cbind(result,attempted=repetitions,estimated=nn,mean=mean(d$value),mcse=se,
      lower=mean(d$value)-qt(.975,nn-1)*se,upper=mean(d$value)+qt(.975,nn-1)*se)
  }))
  comparisons <- list(c("irregular","spline_dp","linear_lowrank_dp"),
    c("irregular","spline_dp","linear_dp"),
    c("irregular","spline_unprotected","linear_unprotected"),
    c("regular","lowrank_dp","fullbasis_dp"),
    c("events","bounded_patterns","whole_path_suppression"),
    c("synthesis","functional_gaussian","resample_fitted"),
    c("augmentation","phase_training","original_training"))
  paired <- list()
  for(comp in comparisons) {
    a <- raw[raw$domain==comp[1] & raw$method==comp[2],]
    b <- raw[raw$domain==comp[1] & raw$method==comp[3],]
    d <- merge(a,b,by=c("domain","scenario","cohort","metric"),suffixes=c("_a","_b"))
    if(!nrow(d)) next
    for(z in split(d,interaction(d$scenario,d$metric,drop=TRUE))) {
      delta_value <- z$value_a-z$value_b; nn <- length(delta_value)
      se <- if(nn>1) sd(delta_value)/sqrt(nn) else NA_real_
      paired[[length(paired)+1]] <- data.frame(domain=comp[1],scenario=z$scenario[1],
        method=comp[2],comparator=comp[3],metric=z$metric[1],attempted=repetitions,paired=nn,
        difference=mean(delta_value),mcse=se,
        lower=mean(delta_value)-qt(.975,nn-1)*se,upper=mean(delta_value)+qt(.975,nn-1)*se)
    }
  }
  pairs <- do.call(rbind,paired)
  write.csv(raw,file.path(output_dir,"cohort-metrics.csv"),row.names=FALSE)
  write.csv(runs,file.path(output_dir,"runs.csv"),row.names=FALSE)
  write.csv(summary,file.path(output_dir,"summary.csv"),row.names=FALSE)
  write.csv(pairs,file.path(output_dir,"paired-comparisons.csv"),row.names=FALSE)
  write.csv(do.call(rbind,audits),file.path(output_dir,"private-temporal-audits.csv"),row.names=FALSE)
  saveRDS(examples,file.path(output_dir,"example-curves.rds"))
  capture.output(sessionInfo(),file=file.path(output_dir,"session-info.txt"))
  writeLines(c(paste("repetitions:",repetitions),paste("seed:",seed),paste("numeric cohort size:",n),
    paste("package version:",packageVersion("longanon")),
    "epsilon: 0.8; delta: 1e-6 per separate mechanism; comparisons are synthetic simulations",
    "public functional norm bound: 1.8; raster bound: 1.8*sqrt(17)",
    "fixed 6-spline basis, lambda=0.01; regular low rank=5; irregular raster comparator rank=6 plus full rank=17; no tuning on study outcomes",
    "intervals: pointwise 95% Monte Carlo t intervals across cohorts; not patient confidence intervals",
    "paired differences use available pairs; failures remain in runs.csv; no multiplicity correction",
    "holdout patients independent; synthesis is unprotected; event methods are not DP"),
    file.path(output_dir,"settings.txt"))
  render_core_cases(output_dir,summary,pairs,runs,examples)
  invisible(list(summary=summary,paired=pairs,runs=runs))
}

render_core_cases <- function(output_dir,summary,pairs,runs,examples) {
  selected <- pairs[pairs$metric %in% c("curve_mse","event_retention","holdout_mean_mse","test_forecast_mse"),]
  text <- c("# Reproduzierbare Anwendungsfälle", "",
    "Synthetische Simulationen; keine klinische Validierung und kein Nachweis allgemeiner Überlegenheit.",
    "Die drei Schutzabläufe und die zusätzlichen Synthese-/Augmentationsprüfungen verwenden feste Parameter.","",
    paste("Pro Szenario:",unique(selected$attempted),"unabhängige Kohorten. Fehler:",sum(runs$status=="error"),
      "; Warnungen:",sum(runs$status=="warning"),"."),"",
    "Differenz = ausgewähltes Verfahren minus Vergleich. Bei Fehlermaßen ist negativ günstiger; bei Retention positiv.",
    "Intervalle quantifizieren Monte-Carlo-Unsicherheit, nicht Patientenunsicherheit. Sie sind punktweise und nicht simultan.","",
    "| Bereich | Szenario | Verfahren / Vergleich | Metrik | Differenz | 95%-MC-Intervall | Paare |",
    "|---|---|---|---|---:|---:|---:|")
  for(j in seq_len(nrow(selected))) {
    d <- selected[j,]
    text <- c(text,sprintf("| %s | %s | %s / %s | %s | %.5f | [%.5f, %.5f] | %d/%d |",
      d$domain,d$scenario,d$method,d$comparator,d$metric,d$difference,d$lower,d$upper,d$paired,d$attempted))
  }
  text <- c(text,"","## Interpretation und Grenzen","",
    "Der Vergleich von P-Splines mit Rasterung betrifft vollständige beobachtete Zeitbereiche. Beide Ansätze modellieren zwischen Messpunkten; keiner identifiziert unbeobachtete Endstücke oder korrigiert informative Besuche automatisch.",
    "Das Raster verwendet eine diskrete RMS-Skalierung, die funktionale Route eine exakte integrierte L2-Geometrie. Gleiche nominelle Grenzen bedeuten keine identischen Mengen geclippter Funktionen. Modell-, Clipping- und Freigabefehler sind getrennt in summary.csv enthalten; sie sind keine additive Fehlerzerlegung.",
    "Die DP-Routen verwenden denselben nominellen Patienten-Schutzparameter, erzeugen aber unterschiedliche modellierte Zielgrößen. Ihre Fehler werden zusätzlich am selben latenten Kohortenmittel gemessen. Unprotected-Zeilen sind Nutzenreferenzen ohne Schutz.",
    "Ereignisvergleiche behalten den vollständigen Eingangsroster. Beide Schutzverfahren bestehen denselben vollständigen positiven Teilfolgen-/Attributtest. Der konservative Pfadvergleich unterdrückt ganze unsichere Pfade und fällt erforderlichenfalls auf vollständige Ereignisunterdrückung zurück; er ist kein optimiertes Konkurrenzpaket.",
    "Der Anteil ohne Ereignisse und der Verlust von Ereignislast/Übergängen bleiben sichtbar. Zeitbinnung allein liefert keine Schutzgarantie. Fehlende Ereignisse oder externe Merkmale sind außerhalb des Angreifermodells.",
    "Synthese wird gegen Resampling modellierter Kurven mit gleich vielen Ziehungen verglichen. Beide sind ungeschützt. Ein kleinerer Mittelwertfehler ist kein Nachweis erhaltener seltener Pfade, eines Besuchsprozesses oder gültiger Inferenz.",
    "Augmentation wird über eine feste AR(1)-Regression geprüft. Ganze Testpatienten bleiben unabhängig. Das Ergebnis gilt weder für andere Vorhersagemodelle noch als Beleg für Anonymität.",
    "Die Ergebnisse tragen weder einen universellen Methodenrang noch einen neuen mathematischen Neuheitsanspruch. Weitere Datensätze und unabhängige Implementierungen sind für eine JSS-Einreichung nötig.","",
    "Artefakte: cohort-metrics.csv, runs.csv, summary.csv, paired-comparisons.csv, settings.txt, session-info.txt und curves.pdf.")
  writeLines(text,file.path(output_dir,"REPORT.md"))
  caller_device <- grDevices::dev.cur()
  grDevices::pdf(file.path(output_dir,"curves.pdf"),width=10,height=7)
  pdf_device <- grDevices::dev.cur()
  on.exit({
    grDevices::dev.off(pdf_device)
    if (caller_device > 1L) grDevices::dev.set(caller_device)
  }, add = TRUE)
  previous_par <- graphics::par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  on.exit(graphics::par(previous_par), add = TRUE, after = FALSE)
  for(domain in c("irregular","regular")) for(scenario in c("smooth","sharp","informative")) {
    labels <- names(examples)[startsWith(names(examples),paste(domain,scenario,sep="/"))]
    z <- examples[[labels[1]]]
    plot(z$time,z$target,type="l",lwd=2,xlab="Time",ylab="Mean",main=paste(domain,scenario),
      ylim=range(unlist(lapply(examples[labels],function(x) c(x$target,x$estimate)))))
    for(j in seq_along(labels)) lines(z$time,examples[[labels[j]]]$estimate,col=j+1,lty=j)
    legend("topright",legend=c("latent cohort",sub(".*/","",labels)),
      col=c(1,seq_along(labels)+1),lty=c(1,seq_along(labels)),cex=.5,bty="n")
  }
}
