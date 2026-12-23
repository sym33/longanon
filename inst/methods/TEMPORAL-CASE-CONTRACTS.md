# Qualified temporal case methods, version 0.20

## Recurrent point events

`anonymize_recurrent_events()` performs greedy adjacent-cell generalisation on
a common time partition for all labels. Each step checks the actual complete
positive singleton/pair exact-point compatibility census. It preserves every
event, its source order and the original first-record clock. It checks the
coarsest partition before attempting finer repair. For B initial cells it can
merge at most B-1 times, subject to explicit time, pattern and merge budgets.
Among boundaries touching the first violating pattern (ordered
by increasing support, decreasing sensitive proportion, token indices), it
minimises added event-weighted width. Ties follow public grid order.

The protection contract remains the documented L<=2 positive point model.
Sensitive proportions are rechecked rather than assumed monotone. This is a
qualified greedy adaptation, not a reproduction of a named state-of-the-art
algorithm, global width optimum, DP, membership guarantee or serial certificate.
Its independent finite-cohort case checks use literal source containment and a
separate pattern census. Timed queries of length three are analysis requests;
their existence does not extend privacy to length-three attacker knowledge.

## Observed paired intervals

`anonymize_intervals()` stratifies COMPLETE units by label counts, groups complete
endpoint profiles or their summary features using native farthest grouping or
actual sdcMicro MDAV, merges unsafe sensitive-category groups, then encloses
every matched pair of start/end endpoints with outward grid boxes. Every member
of a group receives an identical complete paired profile. Empty units remain.
An ineligible count stratum fails; no denominator-changing deletion is used.

An independent audit verifies complete public profile signatures. Every
signature has multiplicity >= k and sensitive-category fraction <= C.
Any compatible union of these disjoint signature groups inherits the two bounds.
This conditional finite-roster compatibility model is not DP or population
membership privacy, and does not cover arbitrary sensitive external priors.

For one interval, [start_upper,end_lower] is a guaranteed core when nonempty;
[start_lower,end_upper] is a possible extent. Per-label unions and across-label
intersections yield conservative observed overlap-duration bounds. Pairing,
ties, recurrence, overlapping intervals and empty roster units are retained.
The bounds are identification bounds, not confidence intervals or inferred
latent clinical states between irregular observations.

## Linked-publication boundary

`audit_temporal_history()` requires explicit stable_keys=TRUE, a common complete
alias roster, clock, time unit, protection unit and unchanged public sensitive
category. It intersects candidates for finite positive point probes using only
the linked public files. Passing those probes does not certify future releases.
The shipped witness deliberately changes the normal fresh-alias policy; it is
not an attack claimed against releases with unrelated aliases.
