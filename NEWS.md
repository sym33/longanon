# longanon 0.29.10

* Add method references to the package description and document the return
  values of the analysis-release and clinical-history print methods.
* Scope explicit simulation seeds and random streams with established RNG
  utilities. Restore graphics parameters in the synthetic workflow.

# longanon 0.29.9

* The README, package help and first guide explain what the package constructs,
  what its audit checks, and how simulation and synthesis fit into the workflow.

# longanon 0.29.8

* The first guide compares two event releases on a concrete timing question,
  then opens the saved file and answers a question about event order.

# longanon 0.29.6

* Round interval endpoints and gap calculations outward in
  `temporal_patterns()`. This keeps possible matches at floating-point
  boundaries and prevents rounded gaps from certifying a definite match.

# longanon 0.29.5

* List Murat Sariyar as first author and maintainer and Marko Miletic as
  second author.

# longanon 0.29.4

* Credit the PRETSA copyright holders in the acknowledgments and the installed
  copyright notice.

# longanon 0.29.3

* Consolidate package documentation into seven workflow guides.
* Explain supported input and question combinations, when tasks are declared,
  and how to interpret protection, intervals and denominators in the help pages.

# longanon 0.29.2

* Run PRETSA with Python bytecode writes disabled. Pass the optional local
  dependency directory directly to the adapter so it works with the Windows
  system2() interface as well.
* Credit the copyright holders of the bundled PRETSA source.

# longanon 0.29.1

* Declare rpart as an optional dependency for the flexsynth CART test.
  The test runs when both packages and the supported flexsynth version are available.
* Update the flexsynth CRAN link and the utility reference in the evaluation vignette.

# longanon 0.29.0

* Add recipient-selected threshold fractions to analyse_anon() and compare_anon().
  The bounds use existing published task extrema and eligible counts. Saved
  measurement-set releases can answer several cutoffs without reconstruction
  or republishing the object.
* Extend the PBC walkthrough with new recipient questions and a fixed-count
  comparison on the same observed cohort.

# longanon 0.28.1

* Report the applied category construction routes separately from the selected
  policy. The public readout distinguishes capacity allocation, fallback
  merging and a disabled category ceiling. Earlier objects remain readable.
* Add a source-to-recipient walkthrough comparing an sdcMicro MDAV centroid
  table with longanon sets on matched groups of mixed follow-up records.

# longanon 0.28.0

* Replace repeated per-level/per-person scans with indexed numeric summaries and
  exact dense/sparse category coordinates. Native grouping needs neither an
  N-by-level dense table nor an all-pairs distance matrix. Dense/centroid oracles
  verify the default standardized-count geometry; no labels are hashed/dropped.
* Add native Hellinger grouping for category/event compositions while retaining
  recording intensity and missing-status features. Actual sdcMicro MDAV remains
  an explicit dense, standardized-count backend with a checked raw-table budget.
* Add constraint-aware fixed-k native grouping when integer category capacities
  permit it, with feasible-first merging otherwise. Public metadata identifies
  the grouping policy. Reference merge policies remain explicit controls.
* Add a fully specified mixed-history generator, a mixed-data guide, and separate
  18-cohort/288-product evidence with independent source calculations and paired
  question-level intervals. Preserve both diagnostic studies and their amendments.
  Numeric and categorical utility can move in opposite directions; achieved
  support, category shares and exact-endpoint exposure are reported separately.
* Add measured cardinality scaling against 0.27.0 and updated installed-package
  acceptance. Computational isolation does not establish human usability.

# longanon 0.27.0

* Native anonymize() now retains numeric/categorical measurements, events,
  event attributes, episodes and static/episode metadata as joint possible sets
  on the same unit blocks. Categorical-only, event-only and empty native inputs
  are supported. Existing numeric measurement output remains available through
  payload="measurements"; auto promotes mixed/event input without discarding it.
* Saved category_fraction and record_count tasks use public attained-extrema
  bounds with explicit eligibility. Mixed/categorical cross-sectional tables and
  explicit NA cells also use joint sets; complete numeric tables retain centroids.
* prepare_longitudinal() maps optional native events/attributes, retains native
  roster/episode metadata and accepts NULL measurement data. Already declared
  native simulation/example containers can enter anonymize() directly.
* core_methods() now defaults to the supported workflow menu. Historical coded,
  native and clinical maps remain explicit options. Specialist/research catalogues
  carry role/evidence labels and do not imply equal original-method conformance.
* Complete-data and source-free recipient examples accompany installed-package
  acceptance for all ten full packaged datasets. Human usability is not inferred
  from these process-isolation checks. Recorded scientific studies remain pinned.

# longanon 0.26.0

* `prepare_longitudinal()` maps user-defined columns for complete regular curves,
  native irregular measurements and timed events. It validates explicit rosters,
  episode bounds, clocks, dictionaries and statuses through the existing native
  constructors. A private preparation report records row counts, maps and
  excluded columns. Empty native units and replicated measurements are retained;
  tied events require explicitly mapped chronological documentary positions.
* A complete own-data example and vignette cover all three input families and
  common validation repairs. `help("longanon-workflows")` groups entry points by
  import, supported public analyses, protection checks and private evaluation.
* Existing transformation algorithms, statistical readers and study results are
  unchanged. No dependency or GUI is added; existing explicit constructors work.

# longanon 0.25.2

* Typed inputs select their declared route in anonymize(); explicit type remains supported. No time unit, sensitive category or privacy setting is guessed.
* Compact method-choice printing retains the complete machine-readable table.
* Public profiles explain widths, eligible denominators and matching support.
* Missing queries, missing declared tasks and private bundles give actionable guidance.
* A Start here vignette, shorter README and runnable three-domain example define the primary path. Transformation and statistical algorithms are unchanged.

# longanon 0.25.1

* The common regular-history entry defaults to Euclidean grouping, matching
  `anonymize_trajectories()`. Explicit `method="sts"` retains its slope-based
  grouping. The method-choice guide explains the level/derivative geometry.
* `anonymize_options()` exposes the same choices/defaults used by the router.
* Public analysis and comparison report actual method and grouping geometry.
* A constructive level-shift example reports dispersion and achieved support;
  the existing 12-cohort study retains all numerical source/answer outcomes.
* The manuscript centres on what the software computes from public releases
  and makes the analyst's declarations and package responsibilities explicit.

# longanon 0.25.0

* One `anonymize()` entry now covers typed regular curves, native irregular
  measurements and event cohorts, using the established constructions.
* `analyse_anon()` reports public point statistics or identification bounds
  with their actual protection coordinates; `compare_anon()` displays observed
  question-level profiles. Producer options are checked explicitly.
* All four principal guides and the quick start follow the same workflow.
* A fixed 12-cohort artificial-data demonstration records regular and irregular
  outputs; the paper maps each study to its evidence role and leads with the
  reusable longitudinal workflow.
* The package description and README state the supported products and models
  directly. Earlier APIs and empirical source records remain available.

# longanon 0.24.1

* Report temporal utility as a descriptive profile: answers and widths per query,
  exact-answer counts and width ranges. Reference values are optional annotations.
* Remove the joint primary-question verdict from the public utility profile.
  Descriptive roles and per-query compatibility annotations remain available.
* Present the customer, simulation and event-log results as observed trade-offs
  between achieved protection, retained context and analysis resolution.
* Align the four workflows, current paper and replication scripts with this
  observational analysis. Recorded numerical evidence and anonymisers are unchanged.

# longanon 0.24.0

* Add public temporal workload assessment with explicit per-query precision
  tolerances, primary/reuse roles and unresolved threshold decisions.
* Add fixed-workload temporal count releases through actual OpenDP integer
  components, complete-unit replacement and audited mechanism-error bands.
  No universal privacy certificate or common k/epsilon risk scale is implied.
* Add an independent 948-account, 8061-invoice nonclinical application with
  prespecified questions, full preservation, actual-output/source checks and
  retained infeasible configurations. A 30-day product answers six of eight questions exactly;
  the four-query DP workload has 4.49-point mechanism-error widths.
* Add an artificial customer-history teaching dataset and executable API
  controls. All 88 pre-existing R files and the 0.23.2 archive are unchanged.

# longanon 0.23.1

* Freeze the 0.23 methods, findings and qualified scientific scope.
* Replace the chronological README with short numeric/interval/save workflows,
  links to the four principal guides and a runnable installed quick-start.
* Unify public product summaries: product type, method, achieved/requested
  support/category ceiling and the next compatible operation remain readable.
  Programmatic summary fields remain accessible.
* Improve facade errors with column roles/names, missing-value counts and
  infeasible-cohort context. No automatic imputation, unit conversion or
  protection relaxation is introduced. Valid-input release values are unchanged.

# longanon 0.22.0

- Freeze all 83 pre-existing scientific R files and retain the earlier archives,
  protocols, favorable cases and failed gates. No anonymizer is retuned.
- Add a deduplicated overlap synopsis with an independent actual-content
  signature audit; dictionary identifiers are never trusted as privacy groups.
- Add public-only batch analysis of overlap, repeated-wave conjunctions,
  recorded endpoint times and lags. Full products intersect valid box/envelope
  bounds; compact products use duration/support constraints. Preserve full
  predicate denominators and separate recorded endpoint mean eligibility.
- Audit the previous threshold-equivalence limitation and add structural
  binary-duration collapse and compact-information-loss witnesses.
- Add two fixed continuous/regime source laws, substantive new questions,
  unsupported-input controls and a 24-cohort frozen-method validation with actual
  sdcMicro/OpenDP alternatives and distinct uncertainty/protection labels.
- Extend principal tutorials, product-choice guidance and the structured paper.
  A public-only endpoint arithmetic refinement is recorded separately and
  rechecks existing candidates without new source cohorts or privacy draws.

# longanon 0.21.0

- Add complete-profile recurrent overlap envelopes with independent full-payload
  signature audits. Use actual sdcMicro or native grouping on all subset/wave
  overlap indicators; retain every observed paired interval and original unit.
- Bound source overlap durations and their time support on public outward grids.
  Sum conservative window-specific bounds only under checked disjoint ordinal
  waves. Reject unsupported unbalanced/empty histories and overlapping waves.
- Add a two-recurrence artificial example, generation recipe, public-only case
  driver and principal-vignette analysis requiring both recurrences.
- Preserve the 0.20 negative study and evaluate the targeted addition on six
  fresh fixed source seeds. The box-only/enriched readouts use identical groups.
  This is a focused exploratory follow-up, not confirmatory clinical validation,
  a new original SOA algorithm, DP or membership protection.

# longanon 0.20.0

- Add bounded repeated timed-subsequence queries with original-roster bounds
  and a selected-label dictionary index that preserves supported answers.
- Add common-grid recurrent event generalisation: retain all events, re-audit
  joint singleton/pair point knowledge after each finite budgeted merge.
  Qualify greedy search and retain negative timed-query utility findings.
- Add private observed paired-interval cohorts, whole-profile generalisation,
  independent complete-signature audits and conservative overlap-duration bounds.
- Add finite linked-publication diagnostics requiring an explicit stable-key
  policy, common roster/clock and immutable sensitive categories.
- Include two own-law artificial datasets, installed source laws, independent
  source checkers and separate public-only analysis scripts.
- Run a fixed 24-cohort pilot and a documented 12-cohort post-pilot extension,
  retaining all 240 method attempts and strong actual sdcMicro/OpenDP references.
  Four initial cohort seeds overlap development; the extension uses fresh seeds.
  Preserve an interrupted checker attempt and its canonical-row correction.
- Show a positive one-recurrence paired-interval regime, loss of precision at
  two recurrences, and an explicit linked-file rejection. No universal superiority,
  clinical calibration, optimal DP frontier or serial privacy service is claimed.
- Expand the third principal vignette and structured software manuscript.
  Replace the obsolete master driver with isolated current-manuscript replay
  and an explicit actual-noise study mode. Preserve the 77 earlier R files,
  prior archives, manuscripts, outcomes and initial input seals.

# longanon 0.19.0

- Add public-only temporal_indicators() for hard-preserved original first-target
  means, type-1 quantiles and strict-before fractions with both original-roster
  and recorded-target denominators. Reject incompatible clocks and private bundles.
- Complete an installed standalone application with a 160-unit own-law example
  and a full 1050-case external event log. Retain four fixed configurations,
  infeasibility, actual adapted sdcMicro MDAV, achieved risk and context costs.
- Run a separate public-only analyst for each successful candidate. Independently
  census every declared singleton/pair and verify complete source correspondence,
  sensitive mapping, original targets and all indicator bounds.
- Make this application the primary software-paper case and expand the event
  tutorial. Bundle only own-law public rows and attributed aggregate case results.
- Preserve previous method sources and studies. The reused external source is
  not a new independent confirmation; limited positive knowledge is not membership
  privacy, and identification intervals are not sampling confidence intervals.

# longanon 0.18.0

- Organise the software contribution around native longitudinal data, qualified
  methods, independently checked outputs and analysis compatibility.
- Add four detailed, executable principal vignettes: regular trajectories,
  irregular histories, event histories, and risk-utility experiments.
- Document actual whole-curve sdcMicro adapters separately from MDAV grouping
  inside the common measurement-set pipeline. Record method-source status and
  distinguish an invariant fixture from full published-result reproduction.
- Include portable summaries of the unchanged 0.16/0.17 studies, with explicit
  provenance and workload/protection boundaries.
- Add a structured software manuscript and primary-source comparisons with
  sdcMicro, synthpop, simPop, simstudy, flexsynth and riskutility.
- This is a software/documentation consolidation. Scientific R algorithms and
  prior benchmark outcomes are unchanged; no new superiority claim is made.

# longanon 0.17.0

- Separate individual-history outputs from selected analysis-result releases.
- Add bounded observed changes, known-design irregular means and full-roster
  completion bounds retaining incomplete follow-up as unknown.
- Use actual relation-checked OpenDP integer mechanisms with explicit contrib
  opt-in, complete-unit replacement sensitivity and all-component composition.
- Combine centered public-count group contrasts before noise; retain separate
  group outputs as an explicitly richer alternative.
- Combine public quantization guards, mechanism tails and independent-unit
  sampling bounds; retain partial identification instead of inventing censoring
  corrections. No fitted-intensity, arbitrary-MNAR or membership-add/remove claim.
- Add source-free public-design Bernstein confidence refinement using known
  sequential observation probabilities; no source variance or new privacy spend.
- Include three own-law analysis examples (3200/3200/800 units), regeneration
  recipes and an executable three-structure analysis vignette.
- Add source-free sharp block-extrema analysis and an independent membership
  probe exploiting published exact statistic endpoints. Low two-point attack
  performance is not treated as evidence of general membership privacy.
- Preserve the 0.16.0 study and its source archive with their original scope.

# longanon 0.16.0

- Add domain-independent native-history and explicit person-clock event APIs.
- Generate regular, irregular and event histories from separate public model
  mechanisms, with full rosters, episodes, statuses, repeats and evaluator-only
  truth. Include three small artificial datasets, recipes and explicit provenance;
  no real records, fitted summaries or copied observation plans are bundled.
- Add whole-unit measurement-set generalisation for multichannel numeric data,
  actual MDAV/summary/temporal feature references and common attribute repair.
  Optional possible cells are not presented as invented observed microdata.
- Add task declarations and original-target evaluation. Numeric task bounds use
  public block eligibility counts, not private subset selection or midpoint CIs.
  Event paths distinguish source targets and retained-history diagnostics.
- Provide shared-cohort benchmarking, stable RNG, explicit failure states,
  independent-cohort Monte Carlo uncertainty and contract-gated comparisons.
- Probe membership with observed partial histories and independent test/calibration
  cohorts; report empirical rates separately from exact compatibility-model bounds.
- Retain qualified earlier methods and clinical workflows. Local time-event
  releases now carry declared units when provided by the general bridge.

# longanon 0.15.0

- Add disjoint adaptive elapsed-time intervals, a case-based singleton partition
  dynamic program and exact interval-token suppression conditional on that
  partition, with hard activity preservation and finite precision budgets.
- Audit joint event and exact-time point knowledge of length one or two using
  an independent case census. Reject overlapping activity intervals rather than
  confusing interval equality with containment-based linkage.
- Add an actual optional sdcMicro MDAV pipeline with truthful time envelopes,
  common repair and the same final contract; its adaptation is explicit.
- Evaluate original first-target retention using separate private correspondence,
  timing identification intervals, threshold fractions, quantiles and full-roster
  path frequencies. Suppressing the first target cannot be hidden by a later one.
- Require nondecreasing lower and upper interval endpoints within released cases,
  closing extra point inference from unqueried neighbouring events. Keep earlier
  token-only development outputs unqualified for the final point contract.
- Add local event suppression with exact per-case endpoint-chain and pattern-cut
  subproblems, repeated full pattern mining and no global optimum claim. Rare
  reversed orders need not trigger removal of a frequent token in every case.
- Keep raw clocks, source identifiers, correspondence and optimisation diagnostics
  out of the public temporal release. No joint partition/suppression optimum,
  membership protection or full clinical-record guarantee is claimed.

# longanon 0.14.0

- Add a native private clinical-history schema for episodes, asynchronous typed
  measurements, replicates, explicit observation status and tied events with
  sparse attributes. Whole-unit subsets retain empty histories and episodes.
- Import complete local PhysioNet 2012 and Sepsis-style XES records without
  silently imputing, jittering, deduplicating or discarding source attributes.
- Make clinical event/numeric projections explicit and qualify excluded payload.
  A clinical method registry distinguishes supported projections from the still
  unsupported full asynchronous clinical-record protection problem.
- Add shared-landmark clinical forecasting with past-only multivariate features,
  complete unit denominators and equally weighted unit losses. Legacy pair-window
  forecasts require an explicit policy for unsupported test gaps.
- Calibrate whole-unit observation designs for controlled factor/OU simulations
  with native clocks and a declared treatment policy; no confidential-data
  anonymising synthesiser or validated clinical causal model is claimed.
- Add exact task-constrained global activity suppression with HiGHS, public hard
  preservation constraints, zero requested MIP gaps and independent final privacy
  checking. It is a separate alternative to the published greedy TLKC algorithm.
- Correct relative-clock alignment when event row order differs from roster order.
  Preserve prior archives and report real-source and post-result extension evidence
  separately. Package check success alone does not qualify scientific tasks.

# longanon 0.13.0

- Execute metric controls for identity, equivalent information and declared
  temporal damage; failed or warning-producing controls are rejected explicitly.
- Screen supplied probability risk bounds under a common population/adversary;
  retain uncertain, incomplete and over-budget profiles without inventing ranks.
- Canonicalise exact temporal rectangle unions and explicit vertical hulls;
  retain isolated points and remove harmless redundant subdivisions.
- Add a local three-domain foundation study, independent original/identity
  forecast checks and actual PRETSA-author/sdcMicro execution fixtures. Inadequate
  metrics and unestablished forecast sensitivity remain in the recorded results.
- Update the manuscript to withdraw the earlier clinical GLOVE method judgment.
  Full source reproduction and a qualified risk-matched ranking remain open.

# longanon 0.12.0

- Public isolating controls hold conditional variance, marginal visiting law, or
  event counts/clocks fixed while changing a declared mechanism.
- Actual sdcMicro feature references group on values, centered values, slopes
  or publicly smoothed slopes and emit complete original-curve group centroids.
- A new qualified-design preflight separates original inferential calibration,
  independent-person forecast/latent diagnostics and nonvacuous event protection.
  Research barycentric irregular decoding is not promoted to a public method.

# longanon 0.11.1

- Qualify the native method registry after an independent methodological audit:
  STS is a derivative-feature MDAV reference; observed prototypes are an
  experimental negative control; TLKC retains its bounded-knowledge contract.
- Withdraw the broad interpretation of five original positive energy-loss
  comparisons. Generic derivative-feature MDAV is exactly equivalent under the
  same conventions, and an actual sdcMicro derivative baseline obtains nearly
  the same result. Original algorithms, results and archives remain unchanged.
- Documentation distinguishes noise-dominated observed energy from latent
  recovery and removes prototypes from the recommended application path.

# longanon 0.11.0

- `simulate_longitudinal_challenge()` exposes three rich generator families
  with optional evaluation truth and explicit numerical approximation limits.
- Native irregular prototype microaggregation retains observed time/value
  histories without interpolation, with separately private origin groups and an
  independent complete-history multiplicity check. Exemplar membership leakage
  and the limited k contract are explicitly documented.
- TLKC skips unbounded utility mining when no violating pattern exists, preserving
  its output and verification while avoiding unnecessary exponential work.
- Local rich-structure study adds coupled numerical refinement, independently
  calibrated observable-process targets and finite risk–utility comparisons.

# longanon 0.10.0

- Common centred/scaled-time REML with nlminb/BFGS candidates, independently
  checked covariance score and explicit boundary/Hessian/optimizer diagnostics.
- `assess_longitudinal_requirements()` evaluates explicitly declared simulation
  requirements using cohort intervals, Wilson proportions and family adjustment;
  reports met, failed or inconclusive with missing-value denominators.
- Decision-oriented study distinguishes row-wise protection, full-person
  representation and temporal models; original 0.9.0 results remain retained.

# longanon 0.9.0

- Add actual-time dependence bins with pair/person counts, nonlinear trajectory
  features, observation-process associations, state residence and first-passage
  analyses, and retained generalized-log residence extrema.
- Add private provenance options for STS and actual sdcMicro; default outputs
  remain free of original-person origin maps. Linkage and repeated-release
  intersection distinguish origin groups from individual identities.
- Add arbitrary hidden-section/person-attribute inference, development-trained
  random-forest membership scoring, independent score calibration, public
  temporal feature extraction and release-trained independent forecast utility.
- Extend the local comparison with actual sdcMicro and flexsynth, proper multiple
  synthesis, regular/irregular/event scenarios and separate development/validation.
- Add a focused temporal evaluation vignette and independent mathematical fixtures.

# longanon 0.8.0

- Select ten qualified constructions with distinct operational principles via
  `longitudinal_methods()`; retain the three-method paper core and historical
  research catalogue. Existing constructions are consolidated, not claimed new.
- Register three risk and four utility dimensions with explicit output contracts.
- Add calibrated fixed temporal-prefix membership, auxiliary-baseline next-visit
  attribute inference and dimension-labelled longitudinal utility evaluation.
- Vectorise temporal distance over target observations; independently verify
  equivalence against exhaustive matching/deletion paths.
- Add a 16-person/64-visit row-level versus full-history counterexample,
  executable all-ten-method example and three-scenario vignette.
- Add a separate development manuscript; preserve older archives and raw results.

# longanon 0.5.0

* Fit native irregular-time penalised B-spline functions with exact basis Gram
  geometry, explicit support/extrapolation policy and independent numerical oracles.
* Add functional L2 microaggregation and jointly clipped Gaussian mean release.
* Add exact bounded arbitrary event-subsequence/sensitive-attribute verification,
  fail-closed greedy suppression and typed event problems with empty histories.
* Add shrinkage Gaussian functional synthesis and shared-phase multichannel
  augmentation, explicitly without an anonymity guarantee; add membership attacks.
* Integrate actual optional sdcMicro comparators and a local OpenDP backend with
  explicit component/contrib status and distinct pure-DP coordinate contract.
* Add private process-local release reservations and RNG isolation; add independent
  outer-cohort research streams and standard functional/release S3 methods.
* Remove original suppression counts from public release metadata; derive these
  privately using evaluation against original input.
* Add JSS development manuscript, standalone local replication, independent
  holdout experiments, real external comparisons and measured process memory.
  General superiority, informative-sampling robustness and hardened privacy
  remain unproven; negative results are retained.

# longanon 0.4.0

* Add declared conservative DP composition across repeated supported releases.
* Add aligned regular multichannel trajectories, joint profile microaggregation,
  and a Gaussian mean with one joint clipping bound/privacy budget.
* Add joint-signature audit and explicitly directed lagged cross-correlations.
* Extend method benchmarks and nested studies to multichannel data.
* Add marginal-preservation/joint-destruction counterexamples and mechanism tests.

# longanon 0.3.0

* Add explicit single right-censored endpoint histories and validation.
* Add Kaplan-Meier point curves and exact fixed-horizon RMST integration using
  the optional survival package, without silently rounding time points.
* Add known-truth endpoint simulations and a qualified public first-event case.
* Record cohort and observation counts in nested-study run logs.

# longanon 0.2.0

* Require an explicit fixed public grid for Gaussian mean releases.
* Add nested simulation studies with bias, interval coverage, Monte Carlo
  uncertainty and explicit generator/method/estimator failure denominators.
* Add patient-level slope estimation and stratified event-time microaggregation.
* Preserve analysis and method warnings in audit tables.
* Remove repeated whole-dataset scans from trajectory matrix construction;
  vectorise curve release assembly and stabilise distances and DP clipping.
* Add published-data examples and scaling/inference benchmark scripts.

# longanon 0.1.0

* Initial regular, irregular and event data contracts.
* Whole-curve microaggregation, projected Gaussian mean, sequence generalisation.
* Temporal audits, scalar analysis callbacks and repeated-method comparisons.
# longanon 0.23.0

* Add `anonymize()`, `audit_anonymized()` and `extract_anon()` for numeric
  cross-sections and observed interval frames/native cohorts. Default public
  products exclude source IDs/maps; optional private bundles are explicit.
* Add continuous endpoint/overlap/lag range grouping with exact eligible-profile
  preservation and composition repair. Keep the old binary construction and its
  negative validation unchanged. This is a heuristic without optimality claims.
* Add fresh-cohort confirmation with held-out question definitions and a
  same-endpoint-partition enrichment ablation. Independent source checks and
  separate source-free analysts retain the prior uncertainty interpretation.
* Add reverse-domain recipes using actual sdcMicro testdata/testdata2, native
  MDAV and matched category-repaired outputs. Report regression, variance,
  correlation and threshold utility alongside attained protection coordinates.
  No temporal or household advantage is claimed for numeric cross-sections.

# longanon 0.23.2

* Keep all 88 R source files byte-unchanged. Add the missing same-range,
  same-output endpoints-only versus explicit overlap/lag feature comparison.
* Complete the paired control on all 16 preserved cohorts and confirm with
  eight fresh N=960 cohorts from the two fixed source laws. Report cohort-level
  paired uncertainty, every question family and losses on raw clock/lag tasks.
* Establish a conditional primary overlap/recurrence precision benefit under
  both examined laws. Derived features add no observations; the metric changes.
  Practical precision and arbitrary-domain utility remain limited.
* Preserve all old releases, raw outcomes and the original failed usefulness
  gates. Add installed recipes, aggregate tables, guide interpretation and the
  qualified feature-attribution evidence to the manuscript.
