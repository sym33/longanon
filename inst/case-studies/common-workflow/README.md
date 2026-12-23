# One public workflow across longitudinal data types

`anonymize()`, `audit_anonymized()` and `analyse_anon()` carry regular curves,
native irregular measurements and event histories through the same calls.
`compare_anon()` reports each product and question with its actual protection
coordinates. The typed products define the interpretation of their answers.

The accompanying fixed demonstration grid covers six independent 96-unit
cohorts per numeric domain, four configurations per cohort and 48 public
products. `PROTOCOL.md` specifies the design before execution.

Run with an installed package:

    Rscript reproduce.R --output NEW_DIRECTORY

The `recorded/` tables give every run and question-level result. Regular results
describe released point statistics and their private source differences.
Irregular results are public finite-cohort identification bounds, checked
against original observed statistics. Each task retains its natural units.

The event-domain evidence is in the customer-history and event-indicator
recipes. The interval-feature experiment isolates a representation effect.
`workflows/evidence-map.csv` records the purpose of each source of evidence.
