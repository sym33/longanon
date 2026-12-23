#' Inspect domain-specific references and experimental candidates
#'
#' Purpose-based selection, not a bibliometric ranking. Older portfolio entries
#' remain research options with their individual limitations. Same-grid numerical
#' observations, hierarchy-coded irregular histories and ordered event knowledge
#' require different input/protection contracts.
#' @param framework workflow (default) is the supported common entry menu.
#'   clinical, native and coded retain the qualified historical/specialist maps.
#' @return Data frame with method, API, domain and protection scope.
#'   The native framework also reports an explicit qualification column; this
#'   registry is not a recommendation or a deployment certificate.
#' @export
core_methods <- function(framework=c("workflow","coded","native","clinical")) {
  framework<-match.arg(framework)
  if(framework=='workflow')return(anonymize_options())
  if(framework=="clinical") return(data.frame(
    method=c("TLKC event projection","Task-constrained exact activity suppression","Adaptive temporal intervals","Complete asynchronous clinical record"),
    api=c("clinical_event_cohort() then anonymize_tlkc()","clinical_event_cohort() then anonymize_tlkc_optimal()","anonymize_temporal_events(); audit_temporal_events()","anonymize(x); audit_anonymized(); analyse_anon()"),
    domain=c("One episode per declared case/person unit; recorded label/time convention","Same event projection with public hard activity constraints","Same event projection; original relative clock and documentary order","Native typed measurements, episodes, event attributes and missingness"),
    scope=c("Bounded positive pattern support/posterior; excluded clinical payload not protected","Same limited contract; exact global activity-deletion objective; may be infeasible","Disjoint interval containment for length-one/two positive point/label knowledge; case support and posterior","One shared unit block across typed measurements, events, attributes, episodes and static metadata; positive compatibility"),
    qualification=c("Specialist formal-contract implementation; explicit tie/attribute projection required","Specialist task-constrained optimizer, not the published greedy algorithm; no membership/DP claim","Specialist bounded-point reference; no joint optimum, membership or DP claim","Supported canonical joint-set workflow; optional cells and declared scalar-task bounds, not reconstructed histories or DP"),stringsAsFactors=FALSE))
  if(framework=="native") return(data.frame(
    method=c("STS microaggregation","Native irregular prototypes (experimental)","TLKC"),
    api=c('anonymize_trajectories(distance="sts")','anonymize_irregular_prototypes()','anonymize_tlkc()'),
    domain=c("Numeric trajectories on one common grid","Native univariate irregular numeric histories","Ordered label or relative-time/label event knowledge"),
    scope=c("Complete emitted-history k only","Observed exemplar history replicated within group; k only; exemplar membership can leak","Bounded positive knowledge under declared mode and L; no DP"),
    qualification=c("Reference: generic MDAV on derivative features; no unique algorithmic advantage","Experimental negative control; not a recommended release method","Contract-specific reference; membership/time protection requires separate evidence"),stringsAsFactors=FALSE))
  data.frame(method=c("STS microaggregation","LDA / A-GS","TLKC"),
    api=c('anonymize_trajectories(distance="sts")','anonymize_lda()',
      'anonymize_tlkc(knowledge="relative")'),
    domain=c("Numeric trajectories on identical regular/uneven grids",
      "Two hierarchy-coded longitudinal QIDs; patient-specific visit counts/times",
      "Ordered label or relative-time/label event knowledge"),
    scope=c("Complete emitted numeric trajectory k multiplicity; no attribute/DP guarantee",
      "Complete emitted QID-history k, including empty histories; no attribute/DP guarantee",
      "Bounded positive pattern k support and declared attribute-confidence ceiling; no DP"),
    stringsAsFactors=FALSE)
}
