# Independent customer-history application — fixed before source outcomes

Date: 22 November 2026. This follows the manuscript review, not the earlier
simulated feature confirmation. No customer-history source has been analysed
in this project. Existing method code and the 0.23.2 archive are sealed in
method-freeze.json. This is one independent nonclinical application, not a new
random sample of independent study datasets or clinical validation.

## Source, clock and population

Chen (2015), UCI Online Retail, DOI 10.24432/C5BW33, official UCI archive.
Published source window: 1 December 2010 to 9 December 2011. CC BY 4.0 with
attribution. Preserve the original downloaded file and its SHA-256 locally.

Use customer accounts, not invoice lines, as the protection unit. Accounts can
belong to wholesalers; an account is not asserted to equal one natural person.
Exclude missing CustomerID and invalid InvoiceDate records with explicit counts.
One event is a distinct (CustomerID, InvoiceNo) invoice. Its event time is the earliest recorded line timestamp
of that invoice; this is first recorded posting, not certified creation time. Numeric invoice codes denote purchase records; C-prefixed numeric
codes denote recorded cancellations. Unsupported code families are excluded
from the declared two-label projection, counted and documented. No amounts,
products, countries, source identifiers or invoice identifiers enter a release.
Cancellations are not treated as confirmed physical product returns.

The cohort includes every account whose first supported recorded invoice is
in [2010-12-01, 2011-01-01). Keep its complete supported invoice sequence in
elapsed days [0,300) from that original first record, including accounts with
one event. This fixed entry cohort avoids systematically shorter observation
windows for later entrants. Recording refers only to this retailer's extract;
there is no claim about purchases elsewhere, true churn or future behaviour.
Ties follow first invoice-row occurrence in the source workbook and have only
documentary-order meaning. Do not split accounts or sample windows as people.

## Protection and candidate files

Bounded positive activity/exact-time knowledge L=2, requested k=5 and k=10.
No confidential attribute is assessed: use a constant placeholder and C=1.
This explicitly provides no attribute-diversity guarantee. The model excludes
known absence, arbitrary trace length, known correspondence, membership and
external attributes. Do not call it differential privacy or universal privacy.

All purchase AND cancellation events must be preserved in every candidate.
The original roster, original elapsed clock and documentary order remain.
Compare the following fixed existing constructions, without parameter tuning:

1. Joint recurrent common-grid merging, initial boundaries 0:300.
2. Activity-adaptive singleton partitions plus the existing joint verification,
   initial boundaries 0:300, local suppression but both labels hard-preserved.
3. Actual MDAV-adapted partitions with the same initial grid and preservation.
4. Fixed 30-day cells, same joint model and hard preservation.

Use a 180-second method budget where supported and max_patterns=100000.
Retain infeasibility, resource limits and errors as separate outcomes. Do not
reduce k, remove difficult customers or delete protected context to get success.
Negative control: the unprotected 1-day grid, audited under the same model.
Candidate files are alternatives and have no jointly protected-publication claim.

## Prespecified substantive queries

All rates use the complete account roster. Queries concern observed invoices,
not survival, causal effects or inferred missing events. P=purchase, C=cancellation.
Windows are half-open; gaps are nonnegative elapsed days. Matches are ordered
noncontiguous subsequences using distinct invoice events.

| Role | Name | Question |
|---|---|---|
| Primary | repeat90 | At least two purchase invoices in [0,90) |
| Primary | late_activity | Any purchase invoice in [180,270) |
| Primary | burst14 | Three purchases in [0,300), each selected consecutive gap <=14 |
| Primary | recovery_order | A cancellation followed by a later purchase in [0,300), allowing intervening events |
| Reuse | repeat30 | At least two purchases in [0,30) |
| Reuse | quarter2_activity | Any purchase invoice in [90,180) |
| Reuse | cancellation30 | A purchase followed by a cancellation with selected gap <=30 in [0,300) |
| Reuse | triple90 | At least three purchases in [0,90) |

No query list enters the existing producer. The four reuse definitions are
fixed now, withheld from the producer and evaluated only after files are saved.
This tests query-free postprocessing within the supported grammar; it does not
claim genuinely unforeseen user research or require history sharing for every task.

## Practical tolerances and interpretation

The primary operational scenario is account-volume planning: accept a rate
only when its recorded-cohort identification width is <=0.05. This bounds the
uncertain allocation to five per cent of the actual account roster. It is a
declared illustrative planning tolerance, not an elicited industry consensus.
An interpretable secondary decision checks whether a rate is below or above a
fixed 20% allocation threshold; label intervals crossing it unresolved. Neither
threshold may be changed after seeing source or release outcomes.

A successful multipurpose file must pass the complete independent protection
audit, retain 100% of projected source invoices and enclose every original
query truth. It must meet the five-point tolerance for ALL four primary queries.
Report how many of the four reuse questions also meet it; disclose every width,
failure and unresolved decision. Do not pool queries as independent replications.
Provide cohort/event/count and follow-up distributions, not only a successful rate.

## Direct DP alternative and verification

If the configured actual OpenDP backend is available, release the four primary
counts and all eight counts as SEPARATE epsilon=1 alternatives, whole-account
replacement at fixed public roster size. Use checked integer components, explicit
contrib opt-in, basic composition and 95% simultaneous mechanism-error bands.
The eight-query DP alternative knows all reuse questions. Do not infer a common
risk scale, an optimal DP frontier, or that later queries cannot be budgeted under DP.
DP is an honest fixed-workload alternative even if it is more precise.

Run public analysts in fresh R processes receiving only the public artifact
and fixed query definitions. Independently check all source-to-output event
correspondence, original clock, full preservation, literal source predicate
truth, public bounds and the full singleton/pair point-knowledge census.
Small exhaustive fixtures test timed-pattern semantics. Real rows and maps stay
local; package teaching examples are independently specified artificial histories.
Record source, protocol, method, query, producer and analyst hashes before execution.
Implementation corrections remain documented; no post-outcome success retuning.


## Pre-outcome import amendment 1

The initial structural import rejected invoices with multiple recorded line
 timestamps. The failed extract and original protocol/seal are retained.
Before any source predicate rate or candidate outcome was computed, the event
 time was clarified as the earliest recorded line timestamp for each account/
 invoice, with source-row order breaking exact ties. This records an observed
 first posting; no midpoint, invented timestamp or unit exclusion is used.
Questions, cohort rule, horizons, methods, k values and tolerances are unchanged.
Unzoned source timestamp differences are recorded-calendar days; physical
elapsed time across timezone/daylight-saving changes is not asserted.


## Pre-outcome import amendment 2

The simple event_cohort constructor rejects tied subject/time pairs. The source
has genuinely tied invoice times. Before any source predicate rates or release
outcomes, import was switched to the existing native longitudinal_history /
longitudinal_events bridge with explicit ties="source_order". It retains every
projected invoice and original timestamp without jitter. No original method
code, event definition, cohort, query or requirement was changed. The failed
constructor attempt and original preparation script are retained.
