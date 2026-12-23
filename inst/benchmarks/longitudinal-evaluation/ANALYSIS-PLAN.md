# Analysis plan for the extended comparison

Recorded before numeric validation begins; event validation is in progress but
its numerical outcomes have not been inspected. This is not a prospective
registration of the entire project. Initial performance runs and smoke checks
are retained. Computational batching was verified against scalar implementations
for every profile within 1e-12; cohort-level parallelisation changes no seeds.

After development started, utility reporting gained ONLY observation-count and
pair-count columns, before numeric validation workers started. This is additive
reporting, not a change to any existing metric, method, attacker or selection.
The earlier helper is retained for a common-column equivalence check. Development
cohorts lack the added reporting columns; validation supplies them. Lock manifests
and their amendments are retained separately.

## Primary and secondary numeric endpoints

Primary scientific utility: mean squared error of the treatment-by-time estimate
against the generative .35 effect. Irregular observation is informative and the
working linear mixed model is misspecified: original-data bias/coverage and
paired differences are essential, not an assumption that the original is unbiased.

Secondary: REML random-slope variance, empirical 95% interval coverage, model
failure fraction, actual-time semivariograms/correlations, observation process,
nonlinear features, .5-year and 1.5-year forecast RMSE and hidden-section inference.
For irregular data, the generative .2025 slope-variance component is reported
separately from paired distortion relative to the original working model.

Development selection uses four independent cohorts, not the four used to train
attackers. Among a family's measured strengths with maximum mean TPR <= each
budget .10/.20/.30, choose lowest treatment-effect MSE; ties favour lower risk,
then deterministic config name. Freeze that choice, assess it on 64 new cohorts.
Report all configurations as discrete points regardless of selection success.

The strength-matched claims concern ONLY the measured attack suite. Maximum
TPR is the maximum individual attack mean, not a union-attack TPR at a shared
5% overall FPR. For selection validation, approximate one-sided t upper bounds
use Bonferroni .05/(3 families * 3 budgets * 40 attack settings) per numeric
scenario. Zero empirical SD gives upper bound one. Separately use the same
correction for achieved-FPR bounds, flagging upper >.10 as unresolved calibration.
Rare-tail results retain their own actual FPR and population counts and are not
interpreted as thresholds calibrated to the tail. No privacy certification.

Paired cohort MSE differences, random-variance distortion and prediction losses
use ordinary t Monte-Carlo intervals; they describe this fixed comparison, not
simultaneous guarantees for every exploratory secondary endpoint. Report numbers
of attempted/valid pairs and analysis failures. Do not silently drop failed
models when describing coverage; provide both conditional coverage and coverage
with failed/non-estimable analyses counted as failures.

## Events

For LDA and TLKC retained/generalized histories, first-passage event times cannot
be recovered after suppression. Do not replace interval nodes by midpoints or
interpret the first retained M as the original uncensored event. These Cox
endpoints are explicitly not identifiable from the retained output.

For original and actual synthetic exact-time histories, report first-passage
point estimates and failures. Linked flexsynth pooling is unsupported; raw
averaged per-draw intervals are retained as diagnostics but must NOT be labelled
pooled inferential coverage. Confirmation tables mark pooled linked coverage NA.

Ordered and <=2-year progression use definite/possible released-log bounds.
Primary compatible event utility for selection: worst-case absolute deviation
of that released interval from the original exact two-year progression fraction,
max(abs(lower-original),abs(upper-original)); no midpoint imputation. Count-only
sdcMicro is compared on count endpoints only. It has no fabricated event-history
risk or residence score. Residence bounds describe the retained-log state-process
interpretation, not identification bounds for suppressed original transitions.

Use four development selection cohorts and 64 fresh validation cohorts; learned
attackers train on the earlier four only. Event risk correction uses 16 common
attack settings and two primary families (LDA/TLKC), three budgets; native TLKC
confidence is a separate declared-contract verification. Original positive
controls and the input/time coarsening reference accompany interpretation.

## Explicit post-processing clarifications

These clarifications were made during execution and are not represented as a
preregistered protocol. They change no simulated data, mechanism, attacker or
scientific parameter:

- Exact-time original and synthetic references use exact progression as a
  singleton interval. Their utility must not be artificially reduced by the
  one-year coding needed for LDA. The original coded bounds remain in raw data
  as a separate coarsening diagnostic. This does not change the event strength
  selection, which compares only the generalized LDA/TLKC configurations.
- Numeric utility differences below 1e-12 are numerical ties. Same-grid
  arithmetic microaggregation preserves the mean contrast; roundoff must not
  choose a strength or become a statistically significant MSE difference.
- Each displayed maximum mean TPR is paired with the achieved FPR of THAT
  attack setting. The maximum FPR over all settings remains a separate
  calibration diagnostic and guard.
- Execution optimisations omit unused cross-public-stratum matrices and batch
  row-independent frozen probability-forest predictions. Equivalence tests
  retain feature agreement within 1e-12 and bit-identical model predictions.
  Memory cleanup and atomic cohort claims change no random seeds.
- Choice rules use development rows only, even though the final selection
  tables are computed after all configurations have been evaluated. No
  individual configuration-choice file was timestamped before validation.
