#' Calibrate attack scores on independent nonmembers
#' @param member Scores for evaluated members, larger means more likely member.
#' @param nonmember Scores for independent evaluated nonmembers.
#' @param calibration Scores for a separate auxiliary nonmember cohort.
#' @param fpr Nominal false positive rate in (0,1).
#' @return Private AUC, TPR, achieved FPR and expected randomized tie threshold.
#' @export
calibrate_temporal_attack <- function(member,nonmember,calibration,fpr=.05) {
  scalar(fpr,"fpr");if(fpr>=1) stop("fpr must be below one.")
  if(any(!is.finite(c(member,nonmember,calibration)))||!length(member)||!length(nonmember)||!length(calibration)) stop("Nonempty finite score vectors required.")
  boundary<-sort(calibration,decreasing=TRUE)[ceiling(length(calibration)*fpr)]
  rho<-(length(calibration)*fpr-sum(calibration>boundary))/sum(calibration==boundary)
  rate<-function(x) mean((x>boundary)+rho*(x==boundary))
  c(auc=la_attack_auc(member,nonmember),tpr=rate(member),fpr=rate(nonmember),
    calibration_fpr=rate(calibration),boundary=boundary,tie_probability=rho)
}

#' Fit a learned membership attacker on development data only
#' @param features Finite numeric matrix of prespecified attack features.
#' @param member Binary development membership labels.
#' @param trees Number of random forest trees.
#' @param seed Reproducible study seed; do not publish real-release randomness.
#' @return Private learned attack object. Freeze it before validation.
#' @export
fit_temporal_attack <- function(features,member,trees=150L,seed=1L) {
  if(!requireNamespace("ranger",quietly=TRUE)) stop("Install ranger for learned membership attacks.")
  features<-as.matrix(features);scalar(trees,"trees",1,TRUE,FALSE);scalar(seed,"seed",0,TRUE,FALSE)
  if(!is.numeric(features)||any(!is.finite(features))||nrow(features)!=length(member)||
     !all(member %in% c(0,1))||length(unique(member))!=2||!ncol(features)) stop("Finite features and both membership classes required.")
  if(is.null(colnames(features))) colnames(features)<-paste0("f",seq_len(ncol(features)))
  fit<-ranger::ranger(x=as.data.frame(features),y=factor(member,levels=0:1),probability=TRUE,
    num.trees=trees,min.node.size=10,num.threads=1,seed=as.integer(seed))
  structure(list(fit=fit,features=colnames(features),scope="PRIVATE development-only attack model; person-disjoint validation and calibration required."),class="la_temporal_attack")
}

#' Score a frozen learned temporal membership attack
#' @param object Private fit_temporal_attack object.
#' @param features Matrix/data frame with the same prespecified feature names.
#' @return Private membership scores; calibrate using independent auxiliaries.
#' @export
score_temporal_attack <- function(object,features) {
  if(!requireNamespace("ranger",quietly=TRUE)) stop("Install ranger to score the saved attack model.")
  features<-as.data.frame(features)
  if(!inherits(object,"la_temporal_attack")||!identical(names(features),object$features)||any(!is.finite(as.matrix(features)))) stop("Attack feature schema mismatch.")
  as.numeric(stats::predict(object$fit,data=features,num.threads=1)$predictions[,"1"])
}

la_known_history <- function(p,knowledge,spread,value_quantum=0,time_quantum=0) {
  n<-min(knowledge,nrow(p))
  index<-if(spread=="prefix") seq_len(n) else unique(as.integer(round(seq(1,nrow(p),length.out=n))))
  q<-p[index,,drop=FALSE]
  if(is.numeric(q$value)&&value_quantum>0) q$value<-round(q$value/value_quantum)*value_quantum
  if(time_quantum>0) q$time<-round(q$time/time_quantum)*time_quantum
  q
}

#' Audit origin-set linkage under scattered and imprecise temporal knowledge
#'
#' Provenance must be a PRIVATE named list, one set of original person IDs per
#' emitted record. Group-origin hits are not individual reidentification.
#' Uniform-person success additionally assumes uniform guessing within each
#' compatible origin set; it is reported as an assumption-dependent diagnostic.
#' @param original Original query la_data.
#' @param auxiliary Independent population reference for time/value scales and rarity.
#' @param released Compatible point-record individual release.
#' @param origins Private named list of source-person sets keyed by released ID.
#' @param knowledge Number of known observations.
#' @param spread Prefix or spread across the observed window.
#' @param value_quantum,time_quantum Nonnegative known-measurement rounding units.
#' @return PRIVATE person diagnostics with expected tie-randomized origin hits.
#' @export
audit_temporal_linkage <- function(original,auxiliary,released,origins,knowledge=4L,
    spread=c("prefix","spread"),value_quantum=0,time_quantum=0) {
  original<-assert_data(original);auxiliary<-assert_data(auxiliary)
  r<-la_individual_audit_release(released);scalar(knowledge,"knowledge",1,TRUE,FALSE)
  scalar(value_quantum,"value_quantum",0,strict=FALSE);scalar(time_quantum,"time_quantum",0,strict=FALSE)
  spread<-match.arg(spread)
  if(is_aggregate_release(r)||length(unique(vapply(list(original,auxiliary,r),function(x) x$type=="events",logical(1))))!=1) stop("Require compatible individual point histories.")
  la_attack_independence(list(original,auxiliary))
  targets<-la_attack_parts(r);setup<-la_attack_setup(auxiliary,"absolute")
  if(!is.list(origins)||is.null(names(origins))||anyDuplicated(names(origins))||!setequal(names(origins),names(targets))||
     any(!lengths(origins))||anyNA(unlist(origins))) stop("Complete private origin sets required; synthesis has no record provenance.")
  if(any(!unlist(origins) %in% original$data$id)) stop("Origin sets must refer to original people.")
  do.call(rbind,lapply(la_attack_parts(original),function(p) {
    q<-la_known_history(p,knowledge,spread,value_quantum,time_quantum)
    distance<-vapply(targets,function(t) la_history_distance(q,t,setup),numeric(1))
    if(!length(distance)) stop("No emitted histories; linkage is not evaluable.")
    best<-which(abs(distance-min(distance))<1e-12)
    sets<-lapply(names(targets)[best],function(id) unique(as.character(origins[[id]])))
    hit<-vapply(sets,function(s) p$id[1] %in% s,logical(1))
    aux_distance<-vapply(la_attack_parts(auxiliary),function(a) la_history_distance(q,a,setup),numeric(1))
    data.frame(id=p$id[1],known=nrow(q),span=diff(range(q$time)),ties=length(best),
      origin_set_hit=mean(hit),uniform_person_hit=mean(hit/lengths(sets)),
      nearest_aux_distance=min(aux_distance),minimum_release_distance=min(distance),
      scope="PRIVATE: origin-set hits; uniform-person hit assumes uniform guessing inside sets")
  }))
}

#' Audit intersection of origin candidates across multiple releases
#'
#' Intersects original-person candidate sets after mapping compatible emitted
#' histories through PRIVATE provenance. Emitted pseudonyms are not intersected.
#' @param original Original query la_data.
#' @param auxiliary Independent scale-reference la_data.
#' @param releases Nonempty list of point-record individual releases.
#' @param origins Parallel list of private origin-set lists keyed by emitted IDs.
#' @param knowledge Number of prefix observations.
#' @param tolerance Nonnegative maximum normalized temporal matching discrepancy.
#' @return PRIVATE per-person candidate counts and whether the true person remains.
#' @export
audit_release_composition <- function(original,auxiliary,releases,origins,knowledge=4L,tolerance=0) {
  original<-assert_data(original);auxiliary<-assert_data(auxiliary)
  scalar(knowledge,"knowledge",1,TRUE,FALSE);scalar(tolerance,"tolerance",0,strict=FALSE)
  if(!is.list(releases)||!length(releases)||length(releases)!=length(origins)) stop("Parallel nonempty release/provenance lists required.")
  la_attack_independence(list(original,auxiliary));setup<-la_attack_setup(auxiliary,"absolute")
  releases<-lapply(releases,la_individual_audit_release)
  for(j in seq_along(releases)) {
    r<-releases[[j]];o<-origins[[j]];ids<-unique(r$data$id)
    if(is_aggregate_release(r)||(r$type=="events")!=(original$type=="events")||!is.list(o)||
       is.null(names(o))||anyDuplicated(names(o))||!setequal(names(o),ids)||any(!lengths(o))||
       anyNA(unlist(o))||any(!unlist(o) %in% original$data$id)) stop("Valid point histories and complete private source-person sets required.")
  }
  do.call(rbind,lapply(la_attack_parts(original),function(p) {
    q<-utils::head(p,knowledge);candidate<-unique(original$data$id);out<-list()
    for(j in seq_along(releases)) {
      parts<-la_attack_parts(releases[[j]])
      compatible<-names(parts)[vapply(parts,function(t) la_history_distance(q,t,setup)<=tolerance+1e-12,logical(1))]
      current<-unique(unlist(origins[[j]][compatible],use.names=FALSE));candidate<-intersect(candidate,current)
      out[[j]]<-data.frame(id=p$id[1],releases=j,candidates=length(candidate),
        true_retained=p$id[1] %in% candidate,
        uniform_candidate_success=if(length(candidate)) as.numeric(p$id[1] %in% candidate)/length(candidate) else 0)
    }
    do.call(rbind,out)
  }))
}

#' Infer hidden observations or sensitive labels from arbitrary known positions
#'
#' Uses auxiliary-only versus auxiliary-plus-release nearest-known-history
#' predictors. Target positions cannot appear among known positions. Optional
#' named person attributes must themselves be legitimate emitted attributes;
#' this function cannot certify how those attributes were protected.
#' @param queries,auxiliary Original query and independent auxiliary la_data.
#' @param released Individual point-history release.
#' @param known Positive known visit positions.
#' @param target Positive hidden visit positions, disjoint from known.
#' @param attributes Optional list queries,auxiliary,released of named scalar
#'   person attributes. If supplied, predicts attributes instead of hidden visits.
#' @return PRIVATE losses, predictions and exclusion counts, without privacy certification.
#' @export
audit_temporal_inference <- function(queries,auxiliary,released,known,target=NULL,attributes=NULL) {
  queries<-assert_data(queries);auxiliary<-assert_data(auxiliary);r<-la_individual_audit_release(released)
  la_attack_independence(list(queries,auxiliary))
  valid<-function(v) is.numeric(v)&&length(v)>0&&all(is.finite(v))&&all(v>=1&v==floor(v))&&!anyDuplicated(v)
  if(!valid(known)||(!is.null(target)&&!valid(target))||length(intersect(known,target))) stop("Declare disjoint positive integer known and target positions.")
  if(is.null(attributes)&&is.null(target)) stop("Declare hidden target positions or named attributes.")
  if(is_aggregate_release(r)||length(unique(vapply(list(queries,auxiliary,r),function(x) x$type=="events",logical(1))))!=1) stop("Require compatible point histories.")
  setup<-la_attack_setup(auxiliary,"absolute");needed<-max(c(known,target))
  allq<-la_attack_parts(queries);pool<-list(la_attack_parts(auxiliary),la_attack_parts(r))
  eligible<-function(p) nrow(p)>=needed
  q<-Filter(eligible,allq);pool<-lapply(pool,function(p) Filter(eligible,p))
  if(!length(q)||!length(pool[[1]])) stop("No eligible queries or auxiliary baseline.")
  if(!is.null(attributes)) {
    if(!is.list(attributes)||!all(c("queries","auxiliary","released") %in% names(attributes))) stop("Provide all named attribute vectors.")
    required<-list(queries=names(q),auxiliary=names(pool[[1]]),released=names(pool[[2]]))
    for(role in names(required)) {
      v<-attributes[[role]]
      if(is.null(names(v))||anyDuplicated(names(v))||anyNA(v)||!all(required[[role]] %in% names(v))) stop("Attribute schema/coverage mismatch.")
    }
    numeric_target<-all(vapply(attributes,is.numeric,logical(1)))
    if(numeric_target&&any(!is.finite(unlist(attributes)))) stop("Finite numeric attributes required.")
  } else numeric_target<-queries$type!="events"
  rows<-lapply(names(q),function(id) {
    p<-q[[id]];truth<-if(is.null(attributes)) p$value[target] else unname(attributes$queries[id])
    predict<-function(include_release) {
      candidates<-c(pool[[1]],if(include_release) pool[[2]] else list())
      distance<-vapply(candidates,function(t) la_history_distance(p[sort(known),,drop=FALSE],t[sort(known),,drop=FALSE],setup),numeric(1))
      at<-which.min(distance);donor<-candidates[[at]]
      if(is.null(attributes)) donor$value[target] else if(at<=length(pool[[1]]))
        unname(attributes$auxiliary[donor$id[1]]) else unname(attributes$released[donor$id[1]])
    }
    a<-predict(FALSE);b<-predict(TRUE)
    data.frame(id=id,target=if(is.null(attributes)) target else "attribute",truth=truth,baseline=a,assisted=b)
  });predictions<-do.call(rbind,rows)
  loss<-function(v) if(numeric_target) sqrt(mean((v-predictions$truth)^2)) else mean(as.character(v)!=as.character(predictions$truth))
  a<-loss(predictions$baseline);b<-loss(predictions$assisted)
  list(metric=if(numeric_target) "rmse" else "misclassification_rate",baseline_loss=a,assisted_loss=b,
    improvement=a-b,total_queries=length(allq),eligible_queries=length(q),excluded_queries=length(allq)-length(q),
    eligible_release_histories=length(pool[[2]]),predictions=predictions,
    scope="PRIVATE arbitrary-hidden-observation or named-attribute inference; positional targets are not fixed elapsed-time horizons.")
}
