# Native clinical and task-suppression contracts (0.15.0)

`clinical_history()` is a PRIVATE data/evaluation representation, not a release.
It preserves complete declared unit/episode rosters, typed asynchronous cells,
explicit observation status, native units, repeated/tied records and sparse event
attributes. Case identifiers do not establish distinct people across admissions.
Absent rows do not prove planned examinations. `subset_clinical()` keeps whole
units. Source readers preserve raw strings and clocks alongside typed views.

A method bridge is a projection with a private loss ledger. The current event
bridge requires one episode per declared unit. Excluding measurements/attributes
is explicit; they are not appended to a protected event log. Documentary order
at tied times requires an explicit source-order convention and does not establish
biological precedence. The numeric legacy view is explicitly one variable and
reports empty units, missing rows and combined replicate counts.

## Exact global-activity suppression

Let `S_i` be a source case's positive token sequence. Tokens are labels, or
(label, relative-time-bin) pairs anchored to the original first time. Let `B`
contain all positive patterns of length at most L that violate support k or the
sensitive-posterior ceiling C. Let `A(p)` be a pattern's set of activity labels.
Deleting an activity globally deletes every corresponding token in every case.
For any pattern whose labels survive, `p` is a subsequence of the transformed
`S_i` exactly when it was a subsequence of the original `S_i`: all its witnessing
tokens remain, while deleting other tokens creates no new noncontiguous positive
subsequence. Its original case support and sensitive posterior are unchanged.
Relative clocks must therefore be anchored before deletion and never reset.

Consequently a set of globally deleted activities satisfies the declared model
if and only if it intersects `A(p)` for every original violating pattern p.
The binary model minimizes sum_j w_j * n_j * z_j subject to sum_{j in A(p)} z_j
>= 1 and z_j=0 for all public preserved activities. Here n_j is source event
count and w_j is public positive per-instance cost. Violating singletons force
their activity to be removed; all longer constraints containing it are already
hit and can be omitted before further enumeration without approximation.

This is exact ONLY within global whole-activity deletion under this finite
knowledge contract and cost. It is a separate variant, not the original greedy
PG/(UL+1) TLKC algorithm. HiGHS must return optimal status with requested absolute
and relative MIP gaps zero; numerical tolerances still apply. Binary feasibility
and the full resulting bounded-pattern contract are checked independently.
A small instance is also checked against an independent exhaustive oracle.
Infeasible preservation, enumeration limits or lack of proven optimality return
no release. Source-dependent cost/certificate information is private and kept
separate from public mechanism parameters.

Label-only protection does not protect precise clocks, membership, absence,
external attributes or repeated releases. Relative mode addresses only its
specified positive label/bin patterns. Keeping all clinical activities and
precise times can be infeasible even if label-only support protection succeeds.
The complete asynchronous EHR problem is explicitly unsupported as a single
protected output by this bridge. There is no DP or universal anonymity claim.

## Disjoint temporal intervals and conditional token suppression

For each activity, a public grid defines occupied base cells. A DP considers
every contiguous segment of occupied cells. Its endpoints are the lower bound
of the first and upper bound of the last cell, including intervening gaps.
Support is the union of DISTINCT cases in those cells, not the number of events.
An admissible segment meets the singleton support/posterior and width budget.
Its cost is event-instance count times width. The recurrence is
`D[j] = min_i D[i-1] + n(i,j)*(upper[j]-lower[i])` over admissible segments.
Every partition has a final segment and an optimal prefix, establishing the DP
optimum within this finite family. Public `partition_support >= k` explores
coarser candidates (capped per activity but never below risk k). It does not
ensure safe combinations. An unpartitionable preserved activity causes failure;
another activity can be removed entirely and is counted as utility loss.

For a fixed partition, tokens are complete (label,lower,upper) triples. Global
token deletion preserves the witness-case set of every surviving positive
subsequence, by the same argument as above. A sparse weighted hitting set over
all violations therefore gives necessary and sufficient joint support/posterior
constraints, conditional on the partition. Public preserved labels forbid
deleting any of their tokens. Joint partition/deletion optimality is NOT claimed.
A conflict only establishes failure in the selected partition/family.

`audit_temporal_events()` independently builds singleton/pair case counts rather
than reusing optimisation clauses. For each activity, distinct emitted intervals
must be disjoint and half-open. BOTH endpoint sequences must also be
nondecreasing in each released case. Otherwise unqueried neighbouring events
can tighten an interval and invalidate simple point containment. Every ordered
endpoint-inverting token pair adds a hitting-set deletion clause. The auditor
rejects nonmonotone bounds independently. Under these sufficient conditions,
every contained chronological point query extends to a monotone realisation of
the entire emitted path: preceding lower bounds and following upper bounds
cannot exclude it. Every possible exact-time point belongs to at most one token
interval; hence each feasible ordered one/two-point query has the case set of
its token query. Optimisation is restricted to this structural family, not all
safe releases. Overlapping intervals, uncertain time ranges
covering multiple intervals, known absence, path length, membership, external
covariates and repeated releases are not covered by an equality-token argument.
Overlaps are rejected rather than silently accepted. The source clock is anchored
before deletion, and documentary order (including ties) is retained.

The adapted actual sdcMicro MDAV pipeline groups event times within activities,
replaces each group by its truthful public-grid envelope, coalesces overlaps,
then applies the same singleton repair without splitting a group and the same
joint token suppression. Publishing MDAV means instead would be a different
payload. Event-group multiplicity is not distinct-case support. These additional
operations are explicit adaptations, not sdcMicro's own longitudinal guarantee.

Only the release object is the protected payload. Private source/case mappings,
solver costs and pattern censuses are separate. Fixed-target utility validates
that map, label identity, truthful time containment, source order and unchanged
sensitive categories. It checks the ORIGINAL first target, reports its full
denominator, and suppresses full-target timing estimates if a first target was
lost. Mean/quantile/CDF bounds are identification intervals, not sampling CIs.

## Local event-suppression alternative

Global tokens can be too restrictive: a rare reversed order can force removal
of a common activity/time token everywhere. Local repair can edit individual
events in the affected cases. A maximum-weight chain of nondecreasing endpoint
pairs is found through every mandatory preserved event in each case; a DAG
longest path with forbidden jumps over required positions is exact for this
case-wise order repair. Subsequent event deletion preserves monotone endpoints.

The method mines all one/two-token privacy violations, ordered by length then
support. Before editing, it rechecks the pattern's current case membership and
category proportions. A still-unsafe pattern is eliminated from its witnessing
cases by exact per-case edits. Singletons lose all occurrences; a repeated pair
keeps at most one; a distinct-token pair is removed by a minimum-cost cut with
remaining second tokens before remaining first tokens. Preserved events may
not be removed. Exhaustive small oracles validate both case subproblems.

Local edits can make previously safe patterns unsafe, so complete mining repeats
until no violation remains. Deleting events creates no new positive subsequence;
every nonfinal round strictly reduces event count, giving finite termination or
an explicit budget/preservation failure. The overall sequence of edits is greedy,
NOT a globally optimal mechanism. The independent final point audit and fixed
original target correspondence checks are unchanged. Local and global outputs
have the same payload, population and threat model; utility differences are
therefore interpretable after checking achieved risks, unlike cross-scope means.

## Clinical forecasting and calibrated simulation

Shared landmarks define the same extraction rule for original/candidate/test.
Features use only history available at origin; independent test responses are
first observed values in a declared future window. Source replicates are averaged
only inside this analysis. Baselines and complete-unit exclusion denominators
are reported. Multiple episodes/landmarks do not multiply a unit's loss weight.
Original-model scientific adequacy remains separate from identity equivalence.

Design calibration retains empirical whole-unit schedules, panels and statuses,
plus source-dependent link-scale marginal summaries. It remains private. A
public-reference workflow draws new marks under a declared factor/OU/treatment
law. This is neither a validated causal health model nor an anonymous
confidential-data synthesiser. Exact schedules can themselves be identifying.
