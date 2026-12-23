# Reporting implementation notes

The numeric smoke attempt 01-999 initially sourced all temporal API functions in
the global environment, where package-private validators were unavailable. Ten
utility calls therefore failed; the attempt is retained. The study helper now
loads the new analysis function in an environment inheriting the installed
package namespace, leaving other exported temporal APIs intact. Corrected smoke
01-998 passed. This was fixed before the main numeric lock and first cohort.
Event smoke 999 passed. These are three engineering cohorts, not study cohorts.

The supplementary switching interpretation checks the original analysis's
coverage/failure requirements before attributing a failure to protection. Its
requirement-specific decisions remain unchanged. This is an interpretation
safeguard, not a revised method or tolerance. The reporting implementation was
written during execution, before inspecting new decision outcomes. Simultaneous
bounds are within the declared attack families, not global across all cells,
endpoints and comparisons. Outcomes are conditional on the fixed attack suite.

The earlier 58 failed analyses are retrospective numerical diagnostics: all 122
constituent synthetic/original fits recover under the two-optimizer/score rule.
Warnings from reference synthesis in that replay were not promoted to optimizer
failures; new study module logs capture warnings individually.

A switching interpretation requires every tested vector configuration and the
row-wise configuration to fail, not merely one unfortunate development choice.
A selected temporal alternative must meet the joint requirements. This guard
was implemented before reading the new outcome tables. It only supports a
switch among tested configurations, never necessity across all general methods.

An additive reporting control compares event-progression error against reporting
zero progression without emitted events. Paired cohort improvement intervals
distinguish useful information from merely passing a large tolerance. This
control does not change primary criteria or selection and was specified before
reading new outcome tables. A timed .30 criterion alone can be vacuous.
