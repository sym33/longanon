# Locked three-core evaluation, 18 November 2026

Primary scientific hypothesis: shape-based STS preserves observed between-person
slope variability better than level-dominated Euclidean MDAV when random
intercepts dominate. Both numeric releases must satisfy complete-curve k=4.
AUC variability and roughness expose the competing loss of level information;
there is no universal best method claim. Actual flexsynth is a separate,
unprotected standard-synthesis reference, five proper draws.

64 independent numeric cohorts, n=96, six equally spaced times on [0,1], normal
intercept SD1.2, slope SD.4, measurement SD.2. Population observed OLS-slope
variance is .4^2+.2^2/sum((t-mean(t))^2). Exact chi-square original variance
intervals are assessed naively after microaggregation, not recommended there.
No unsupported pooled variance CI is invented for standard synthesis. No test
against zero variance is performed. Seed20261201. The latent slope variance .16
is distinct from the observed primary target; no hidden noise subtraction.

32 dense and 32 sparse independent event cohorts, n=96, fixed five-year window,
10% wholly event-free people retained in the roster. L->M waiting Exp(.35),
M->H additional Exp(.4), monotone progression, endpoints0/5 observed for active
people, internal Poisson visits at1.5/.5 per year. Public bins L/M/H, years0:15,
fixed hierarchy; no post-result bins. True observed ordered L-before-H prevalence
is .9 * P(sum of waiting times<=5), independent of internal visit intensity.
Two-year progression is additionally compared against exact raw observed
histories; it is NOT claimed to have that same population truth.

Arms original, actual original-LM LDA (k4), TLKC sequence and relative modes
(k4,L2,confidence.8,theta.1), and actual linked flexsynth (five proper draws).
Full-history k and bounded label/time knowledge are distinct contracts. Released
state/time uncertainty is evaluated with definite/possible progression and a
two-year gap. Root categories remain sets; time nodes remain intervals. Bounds
are for RELEASED histories, not certified recovery of suppressed source events.
No generalized category midpoint, no fabricated post-release standard error.

Public cases: all27 Orthodont children, all6 Indometh subjects, all312 pbcseq
subjects and1945 irregular measurements. No outcome-based subject selection.
Missing observation rows and zero-event rosters explicitly reported. Illustration
bins (<2,2-<5,>=5 bilirubin) are public analysis bins, not clinical recommendations.
Original published teaching data are descriptive reference targets, not known
clinical population parameters. No causal conclusions.

Run a separate technical smoke with2 numeric cohorts and2 per event scenario;
repair code errors only. Main outcomes are not used to retune algorithms, k,
privacy parameters, public bins, endpoints or simulations. Every failure/warning
and attempt remains in the result files. Case-level checkpoints and session
versions retained. Code: inst/benchmarks/three-core.R. All work stays local.

## Technical repairs before the main run

The first smoke exposed rpart's categorical-singleton error inside flexsynth CART
(initial state is deterministically L). The external engine is not replaced:
a named registry adapter `cart_singleton_guard` performs the same one proper
bootstrap, returns the sole category for a constant response, and delegates
nonconstant fits/draws to the actual original CART implementation. The default
unmodified call's errors are preserved in the initial smoke. No outcome-based
hyperparameter tuning or weaker marginal replacement is used. Adapter provenance
and nondegenerate parity are independently tested. Results explicitly identify
this configuration; it is not presented as an untouched default-package call.

LDA precomputes public LCA/loss tables on observed nodes and their ancestors;
the denominator still uses the FULL public leaf domain. The resulting numeric
DP is tested against exhaustive edit paths and the simple reference recurrence.
This is an implementation optimization, not a change in objective or weights.

The public technical run additionally exposed an unnecessarily regular-only
sdcMicro adapter restriction and synthesis of a public fixed measurement time as
if it were random. The sdcMicro adapter now explicitly validates any shared grid
and calls the same actual vector algorithm without interpolation. Numeric
synthesis uses visit as the structural index and attaches its deterministic
public measurement schedule; it never synthesizes a duplicate measurement time
or appends source values. This applies uniformly to numeric simulations and both
public numeric cases. Initial technical failures remain in their own folders.
