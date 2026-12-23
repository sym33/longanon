# Method assumptions and guarantees

## Whole-curve microaggregation

Every input subject belongs to exactly one group, each with size >= k. The output
contains one copy of the group's mean curve for each member. Therefore the full
released (time,value) signature appears at least k times; accidentally identical
groups only increase this frequency. This statement concerns released attributes
only. It is not a protection against inference of the common sensitive values,
composition with other releases, or an attacker knowing all other records.
The greedy distance heuristic does not optimise a global distortion criterion.

For irregular functional data, the same argument applies after deterministic
public-grid interpolation. This changes the estimand and discards observation
patterns. Interpolation cannot be justified by a privacy theorem.

## Generalisation and suppression

A deterministic mapping replaces times and numeric measurements by fixed-bin
midpoints, or categories by public generalisation labels. Complete mapped
signatures are counted using binary serialization. Entire records from classes
of size < k are omitted. Every retained signature therefore appears >= k times.
Sequence length and order are part of the signature. Nothing here establishes
sensitive-attribute diversity or the (k,beta)^L model in the FCLA paper.

## Projected Gaussian mean

Let B have orthonormal columns on a public grid. Compute a_i = B' x_i and
c_i = a_i min(1,C/||a_i||_2), with c_i = 0 for a_i = 0. Fixed-size replacement of
one complete trajectory changes mean(c_i) by at most
||c_i-c_i'||_2/n <= (||c_i||_2+||c_i'||_2)/n <= 2C/n.
Adding independent Gaussian noise with the documented sufficient scale yields
the classical (epsilon,delta) Gaussian mechanism in exact arithmetic, under
0 < epsilon < 1. Multiplying by B is postprocessing. Bias from clipping and
projection is part of the target definition, not privacy noise.

The proof requires fixed public n, grid, C and basis dimension. Non-DP tuning,
clipping frequencies, input validation messages, private audits and repeated
releases are outside a single release's guarantee. R floating-point calculations
and standard RNGs do not provide an audited finite-computer privacy service.

## Randomised categorical states

For public r categories and T public slots, let e = epsilon/T. At one slot,
P(y|x) equals exp(e)/(exp(e)+r-1) if y=x and 1/(exp(e)+r-1) otherwise.
For any two slot inputs, the ratio for each possible output is at most exp(e).
Independent draws across slots give a product ratio <= exp(T*e), regardless of
correlation in the original states. Thus the entire trajectory satisfies
 epsilon-local DP in the mathematical mechanism. Fixed cohort size and grid are
public; it is not membership privacy. R RNG/numerical limitations also apply.

The implemented mixture chooses truth with probability
(1-exp(-e))/(1+(r-1)*exp(-e)), otherwise samples uniformly from all r labels.
This is algebraically the same channel, avoiding exponential overflow.

A private deterministic event-to-state encoding may precede the channel. It must
use a public grid, initial label and label universe. Intermediate events may be
lost. Compare scientific results on both the raw histories and their state
representation before interpreting preservation under the subsequent mechanism.

## Evaluation

All original-versus-release audits are private. KS and total variation distances
are empirical descriptive distances; no p-values or calibration are implied.
KS can reach one after an arbitrarily small shift of a point mass. Replicated
microaggregate records are not independent scientific replicates. Scalar callback
outputs and a rolling AR baseline do not establish confidence interval coverage.
Prefix-subsequence candidate counts are one specified attacker experiment, not
universal reidentification probabilities.

## Stratified event-time microaggregation

Stratification uses the complete ordered label vector, including repeated
labels. Strata smaller than k are suppressed. Each remaining time-vector group
has at least k members, all assigned its identical average time vector and label
vector. Therefore complete released signatures repeat at least k times. In real
arithmetic, the mean of strictly increasing time vectors is strictly increasing;
the implementation rejects floating-point collapse. Event counts and their
conditional mean times are preserved in retained strata, not necessarily in the
original cohort when rare strata are removed. Sensitive labels remain visible.

## Nested inference studies

An estimator is evaluated on independent outer datasets and on nested release
draws. Summaries first average within each dataset, then across available outer
datasets. Bias MCSE is the sample SD of dataset-mean errors divided by sqrt of
available dataset count. Coverage MCSE uses dataset-mean coverage indicators in
the same way; it does not treat repeated releases as independent. Coverage is
conditional on returned valid intervals. Estimate, interval, warning and failure
counts must be inspected to detect selection. Repeated deterministic releases
have zero conditional SD and do not provide extra independent information.

## Single right-censored endpoints

The endpoint representation contains entry at elapsed time zero and exactly one
strictly positive event/censor outcome per subject. It is not a recurrent-event,
left-truncated, interval-censored or competing-risk data structure. The encoded
logical event indicator prevents ambiguity from 1/2 status conventions.

KM point estimation delegates to survival::survfit with timefix=FALSE,
se.fit=FALSE and conf.type="none". Requested times beyond the last observation
are rejected if estimated survival remains positive; a zero tail remains zero.
RMST is the exact sum of each step width times its left-endpoint survival over
[0,tau]. Comparisons use a fixed common tau, not data-dependent last event times.
Joint-curve evaluation uses the union of both sets of breakpoints, so it detects
loss even when a coarse plotting grid or the total RMST agrees.

Independent subjects and noninformative censoring are scientific assumptions.
Time microaggregation groups by complete label sequence, which preserves status
for retained subjects but moves event and censor times; it need not preserve
those assumptions. No KM confidence intervals or competing-risk probability
claims are made. A working right-censor interpretation of bladder status zero
(which also includes death) is explicitly not a cumulative-incidence analysis.

## Joint regular multichannel profiles

Microaggregation concatenates all channel-time coordinates before grouping.
A single group assignment and mean profile are copied >= k times. Hence the
complete joint signature repeats >= k times. Per-channel signature frequencies
alone would not establish this, as crossed pairings can have marginal k=2 but
joint k=1. Public scaling changes distances, not the signature argument.

For Gaussian means, divide channels by public scales, project each on a public
orthonormal cosine basis, concatenate coefficients, then clip the whole vector
to one L2 ball of radius C. Complete-patient replacement changes its fixed-n
mean by at most 2C/n. Independent Gaussian coordinate noise is applied once to
that vector, and basis reconstruction/scaling are postprocessing. The target is
a jointly clipped projected mean, not independent channel clipping. The usual
finite-computer and public-parameter caveats still apply.

Lag h compares a(t) with b(t+h) inside each subject, using only overlapping times.
Subjectwise correlations are averaged with explicit valid-subject counts;
constant profiles are undefined. Mean-curve correlations are separate and do
not establish preservation of the distribution of patient-level coupling.

## Declared repeated-release accounting

Basic sequential composition adds epsilon and delta for mechanisms that are DP
conditional on previous outputs (Dwork and Roth, Theorem 3.16 and Appendix B).
Local DP of a whole categorical trajectory implies a replace-one central bound
for that fixed public cohort. The account uses that common whole-patient-values
unit and makes no inferred parallel-composition savings. It trusts metadata and
conditional validity; it cannot inspect RNG independence, omitted publications,
private audit disclosure, private tuning, or membership leakage. k-signature
claims cannot enter an epsilon/delta account. Delta sums >=1 are trivial bounds.
This metadata calculator does not enforce an operational publication protocol.
