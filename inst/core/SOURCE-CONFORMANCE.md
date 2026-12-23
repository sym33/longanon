# Source conformance and declared conventions

## STS / Nin–Torra

The divided-difference Euclidean metric and component arithmetic mean follow
Section2.3/3. Require the actual same time grid, not merely the same number of
visits. The printed MDAV-generic tail condition is ambiguous/inconsistent at
small remainders; use explicitly documented minimum-k terminal handling and
roster-order tie breaks. Exhaustive remainder tests preserve n, mean curve and
full-signature k. This is not a literal claim for the printed tail pseudocode.

## LDA / Tamersoy et al.

Definitions4–8 use number of FULL public-domain leaves N, not N−1. Algorithm2
uses the sequential representative's LM without multiplying by represented
cluster size. The original weighted-cluster variant remains separately named.
The new `anonymize_lda` implements this objective, Algorithms3/4 clustering,
and two public QID hierarchies, without appending sensitive payload.

Resolve printed index/traceback ambiguities by ordinary edit-path transitions:
match(i,j), delete X(i), delete Y(j). Ties: match, X-delete, Y-delete; stable
roster order for cluster ties. Precomputed LCA/cost tables preserve the exact
recurrence and FULL denominator, even when only observed nodes/ancestors are
materialized. Test against exhaustive paths and a separate simple recurrence,
including roots. Independently check full QID histories including empty people.
No bitwise author-executable equivalence is asserted (no such executable used).

## TLKC / Rafiei et al.

Implement Definitions6–10 for positive sequence / relative label-time knowledge
and Algorithm1's PG/(UL+1) global suppression. MVT search is bounded by L; MFT
search prunes infrequent prefixes but still considers frequent traces longer
than L. Relative preprocessing follows Definition7, anchored to original first
event, before suppression. Never re-anchor after removing that event.

**Published worked-example inconsistency:** Table4 has (HO,4) in cases1,3,5;
the sensitive labels are Cancer, Poisoning, Poisoning. Table7 retains all three,
although its caption states C=50%. Thus the posterior for Poisoning is2/3>1/2.
Moreover, a violating HO singleton makes RE/HO non-minimal, whereas Figure1
lists RE/HO as MVT. The implementation follows the formal privacy definition and
independently verifies it; it intentionally does not reproduce that unsafe
reported output. The regression test reconstructs the example, checks the
counterexample independently, and verifies the model-compliant suppression.
This is a finite source-example countercheck, not a claim every paper result is
wrong. Source: https://www.vdaalst.com/publications/p1153.pdf , Tables4/7.

Implementation limitations: no set/multiset modes; integer/calendar handling is
an explicit continuous-time bin convention. Known absence, entire history length,
unmodelled extra attributes, repeated releases and more precise times remain
outside the bounded positive-knowledge claim. No differential privacy assertion.

## External synthesis reference

The explicit CART singleton guard uses the extension registry, one proper
bootstrap and the original nonconstant CART fit/draw functions. Nondegenerate
numeric and factor draws match the unmodified reference under the same seed.
Constant initial states otherwise trigger a reproducible rpart error. This is a
labelled adapter configuration; never call it the untouched package default.
Numeric fixed schedules are public structural design, not newly synthesized
variables. No source measurements are appended to synthetic values.
