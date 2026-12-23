# Locked extension and comparison protocol — 18 November 2026

This is a new study, not a relabelling of the retained exploratory pilots. Freeze
code hashes after smoke tests and before the main development/validation run.
Run locally only; preserve older archives and raw results.

## Claims and representations

Primary methods remain STS, LDA and TLKC, with actual sdcMicro and flexsynth
references only on compatible endpoints. No universal superiority is assumed.
Numeric contrasts: original, row-wise actual sdcMicro MDAV k=4 (weak baseline),
patient-vector actual sdcMicro MDAV and STS at k=2/4/8, actual flexsynth proper
CART minbucket 5/20 with three synthetic draws. Treatment group is public for
ALL methods and attackers. No private sensitive label is appended after release.
Patient-specific irregular data are functionally projected on a declared public
basis/grid before vector MDAV or STS; both use exactly the same projection.
Original irregular observations are retained for reference analyses and attacks.
The projection itself is reported as a separate unprotected reference so that
projection and protection loss can be distinguished.

Regular and irregular cohorts: 4 attack-training, 4 strength-selection development and 64 independent
validation cohorts per scenario; 96 members, 256 auxiliaries, 256 independent
test people, 64 candidate times over six years. Person random-intercept SD=1,
random-slope SD=.45 and correlation=.25; treatment-by-time effect=.35.
Regular data follow a linear Gaussian random-effects model. Irregular data have
state-associated visit selection and early end plus an explicitly nonlinear
random component: the working mixed model is intentionally misspecified there.
Original-data calibration must accompany protected-data results. Random-slope
variance .2025 is the generative component, not asserted to be the pseudo-true
variance of the misspecified irregular working model.

Events: 8 development and 64 validation cohorts; complete 48-person roster,
public group, up to 16 years follow-up, ordered state changes with first L->M
hazard multiplied by exp(log(1.5)*group). LDA uses public state/year hierarchies;
TLKC relative-time/sequence uses the same cohort. flexsynth linked synthesis is
an actual external reference. sdcMicro event-count aggregation is a reference
ONLY for count-rate analysis; it does not emit event histories and therefore
has no invented event-sequence risk, progression or residence score.

## Risk

Known observations q=2,4,8,16; prefix/spread; exact or rounded known values
(quantum .2 in the original numeric unit). Same level, change and learned
attack features for all numeric methods. Scales and thresholds use auxiliaries;
learned random forests fit the first FOUR development-cohort labels only, frozen for all validation.
Report AUC, TPR at nominal 5% FPR, achieved independent-test FPR, and rare-tail
TPR/FPR under the same overall threshold. Rarity is defined against auxiliaries,
not by selecting a favourable released subset. No distance alone is called privacy.

Partial linkage with explicit private provenance distinguishes group-origin
success from assumption-dependent within-group person guessing. Repeated
release intersection is evaluated through ORIGINAL origin sets, not emitted IDs.
Synthesis has no invented source-person mapping. Attribute inference compares
auxiliary-only with auxiliary-plus-release for hidden observations, middle blocks
and future values; sensitive threshold classification uses the same public cutoff.
Native generalized-history membership/matching and TLKC confidence checks retain
set/interval semantics. Their weaker attack families are not used as proof that
generalization is more private than synthesis.

## Utility and inference

Actual-time semivariograms and centred pair correlations over public time bins;
nonlinear per-person features; count/value, next-gap/value and early-end/value
associations; state residence/transition rates and first passage; treatment-by-time
estimate/interval, random-slope variance, bias/RMSE and 95% interval coverage.
Predictive utility is release-trained, independent-original tested at multiple
elapsed-time horizons with original-trained baseline. Timing imputation and
midpoint replacement of generalized states/times are forbidden.

All three proper flexsynth draws are released for risk evaluation (a union, not
a favourable single draw). Scientific point/variance inference uses the native
Track A pooling rule where supported and explicitly labels unsupported linked
pooling. Naive transformed-data intervals are calibration diagnostics, not
endorsed inference. Failures, non-estimable models and incomplete outputs remain
in attempted denominators with messages, never silently dropped.

## Selection and uncertainty

Choose method strength using the next FOUR development cohorts only, independently of attacker training. Risk budgets .10/.20/.30
are illustrative attack-specific gates, not safe-release thresholds. Evaluate
frozen choices on 64 new validation cohorts. Use paired outer-cohort differences
for utility and Monte-Carlo uncertainty. For each scenario, report simultaneous
approximate t upper bounds for selected risk settings using Bonferroni over
method/budget/attack comparisons; separately assess held-out FPR upper bounds
against .10. Zero-variance upper bounds are conservatively one. No interpolation
between privacy contracts; no claim that same k is equal empirical risk.
