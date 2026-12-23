# Decision study: fixed operating requirements, not universal safety thresholds

This study follows the 0.9.0 exploratory results. All choices below are informed
by that development history; they are locked before new confirmation outcomes.
The earlier study, including its 58 mixed-model errors, remains unchanged.

## Analysis repair

One centred/scaled-time REML specification for every numeric method, with both
nlminb and BFGS attempted. Among warning-free converged fits prefer maximum
likelihood, requiring an independent finite-difference covariance score per
person <=1e-3. Log optimizer attempts, near-boundary fits, and covariance-Hessian
eigenvalues. Boundary/nonpositive-Hessian fits do not count as regular valid
inference in the decision gate. No silent independence or slope-only model
replacement. The covariance score uses the exact Woodbury REML objective;
independent dense-matrix and time-unit invariance fixtures verify it.
The old failed fits are replayed retrospectively for diagnosis, not confirmation.

## New inputs and comparison

Six numeric cells: regular 16/64 visits crossed with AR(1) measurement errors
rho=0/0.8, and irregular 64 candidate visits with exogenous/informative visits.
96 people, balanced public treatment, six years, beta interaction .35,
random-intercept SD1 and random-slope SD.45/correlation .25; stationary error
SD.3. Irregular exogenous visits retain probability .65 and early end with
probability .3; informative visits use the old value/latent-state-associated
rule. Both irregular cells have quadratic random component SD.06 and jitter.
No causal missingness claims. The LME is a common working model, so AR and
irregular scenarios need original-model calibration.

108 cohorts per numeric cell: eight development plus 100 independent validation.
Generation seed 6100000 + cell*10000 + cohort; release seed 7100000 +
cell*100000 + cohort*100 + configuration. No overlap with earlier seeds.
Configurations: original and unprotected projection controls, actual rowwise
sdcMicro k4, actual patient-vector MDAV and STS k2/4/8, actual proper CART
flexsynth minbucket20 with three draws. All share public treatment. Both vector
methods share irregular projection with explicit model extrapolation. Controls
cannot be selected as protective strategies.

Membership: fixed level/shape distances, q=2/8, prefix/spread, value rounding
0/.2, auxiliary quantile calibration nominal FPR .05 per treatment stratum.
No training of a validation attacker; no reversal selected on validation AUC.
128 auxiliary and 128 independent test people. All synthetic draws enter risk
as a union. Hidden-middle/future inference uses auxiliaries with/without access
to releases; report relative RMSE gain and eligibility. Provenance linkage is a
separate conditional diagnostic, unavailable rather than invented for synthesis.
Dependence uses actual time bins (0,.11,.3,.6,1.2,2.5,6).

Events: 108 new cohorts (eight development, 100 validation), 48 members, 96
auxiliary and 96 test people, 16-year cyclic process as the earlier study.
Generation seed8100000+cohort; release seed9100000+cohort*100+config.
Original, LDA k2/4, relative TLKC k2/4 and order TLKC k4; actual linked flexsynth
three draws remains an external reference. Common state/set/interval matching;
knowledge: order only, nearest-year times, exact times; q2/4 prefix/spread.
This is a paired change in attacker knowledge on the same cohort/releases,
not three independent datasets. Do not fit Cox to suppressed original endpoints.

## Requirements and uncertainty

Illustrative operating requirements, not clinical or legal acceptability:
- Maximum individual-setting mean membership TPR <=.20; achieved FPR <=.10.
- Incremental hidden-section RMSE gain / auxiliary RMSE <=.20, where evaluated.
- Numeric mean absolute treatment-effect change from original <=.05;
  coverage of generative .35 >=.85; analysis failure <=.05. Original coverage is
  reported, and a method does not fix misspecification by passing another metric.
- Heterogeneity/dependence objective additionally requires mean relative absolute
  slope-variance distortion <=.20 and actual-time variogram relative L2 <=.20.
- Observation-process objective additionally requires relative visit-count change
  <=.10 and absolute early-end-fraction change <=.10.
- Event untimed progression absolute change <=.15. Timed progression worst-case
  error over retained-log bounds is evaluated at both .15 and .30 tolerance;
  .30 allows a large 30-percentage-point loss and cannot be called high fidelity.
  First-original-transition inference is a separate nonidentified/unsupported
  output rather than another implicitly substituted endpoint.

A bounded cohort endpoint uses empirical mean +/- t MC intervals, clipped to
its support; proportions (coverage/failure) use Wilson intervals. Simultaneous
attack bounds use Bonferroni within a configuration (16 numeric settings, four
per event knowledge class). These are approximate simulation intervals, not
formal privacy bounds. 100 validation cohorts bound worst-case binomial MC SE
by .05 (individual 95% halfwidth about .10; near .95 about .043). Borderline
or multiplicity-limited decisions remain inconclusive; no adaptive enlargement.

Per endpoint: requirement met only if the appropriate bound passes, failed only
if the opposite bound excludes it, otherwise inconclusive. Overall classification
uses intersection of the relevant requirements; failures remain denominators.
Selection uses development rows only: for each cell/task choose the lowest
utility-loss config with development mean risk and inference meeting the stated
requirements, tie by lower TPR then config name. Validate that choice separately;
show all configurations. This is not a claim of matched multidimensional risk.
No automatic switching recommendation when no alternative demonstrably suffices.
