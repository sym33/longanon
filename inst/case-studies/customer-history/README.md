# Customer-history release, public reuse and precision assessment

Source: Chen, D. (2015), [UCI Online Retail](https://doi.org/10.24432/C5BW33),
CC BY 4.0. Obtain the original workbook separately. Python pandas/openpyxl and
an installed longanon with actual sdcMicro are needed for candidate execution.
Actual DP additionally needs a local OpenDP module and explicit contrib opt-in.
No network download or real source rows are hidden in the package.

## Reproduce the fixed application

From this installed recipe directory (or use absolute script paths):

    python3 extract-source.py --input 'Online Retail.xlsx' --output NEW_EXTRACT
    Rscript --vanilla prepare.R NEW_EXTRACT NEW_PREPARED
    python3 reproduce.py --prepared NEW_PREPARED --census PATH_TO_INDEPENDENT_CHECKS_R --output NEW_RESULTS --opendp LOCAL_OPENDP_MODULE_PATH --allow-contrib yes

The independent census script is the installed
`case-studies/event-indicators/independent-checks.R`. Set R_LIBS to expose local
package/dependency libraries as appropriate. All output directories must be new.
Original rows, source/alias correspondence and literal source scores are PRIVATE.
Directories named public are local analyst inputs, not permission to publish.

One event is the first recorded posting of a customer/invoice, with documentary
source order for equal times. Thirty-one invoice groups in the complete source
have line timestamps differing by one minute. Earliest recorded posting avoids
inventing creation times. Ties are retained through the native history bridge,
without jitter. Source timestamps have no timezone; differences are recorded
calendar days. Cancellations are not identified physical goods returns.

The full entry cohort has 948 accounts first observed in December 2010 and
8061 supported invoice events in elapsed [0,300). Missing customer IDs and
unsupported invoice families are explicitly counted outside the projection.
All accounts, including single-event accounts, remain. An account need not be
a natural person; many source customers are wholesalers.

## Observing temporal risk–utility trade-offs

The eight questions in `definitions.R` cover repetition, later activity,
documentary order and short time gaps. They are evaluated from the same saved
file after production. `assess_temporal_release()` reports bounds and widths
for each question, exact-answer counts and width ranges. Optional references
annotate individual analyses.

The 30-day file preserves every invoice and identifies six of eight questions
exactly. Its achieved minimum point-knowledge support is 15. The joint grid at
k=5 narrows the 14-day burst width from 36.08 to 21.52 percentage points, while
some window-based answers become wider. The family summaries expose these
trade-offs directly. `recorded/temporal-utility.csv` and
`recorded/question-utility.csv` provide the numerical profiles.

Four-query and eight-query DP workloads at epsilon=1 have simultaneous
mechanism-error widths of 4.49 and 9.95 points. Their protection model is
whole-account replacement at fixed public N. History files use bounded positive
activity/exact-point knowledge with L=2, and C=1 sets an unrestricted category
ceiling. Each product carries its model and uncertainty meaning.

All configured methods, including the selected partitions with preservation
conflicts, remain in `recorded/runs.csv`. Recorded original query ordering and
reference annotations remain with the source execution materials. The current
observational framework is described in OBSERVATIONAL-EVALUATION.md.

The independently specified customer_histories teaching fixture demonstrates
the same interface with four artificial schedules. The UCI application supplies
the empirical transaction results. Both use the complete declared roster and
original recorded clock.
