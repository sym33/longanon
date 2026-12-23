# Continuous grouping repair and cross-sectional reverse-domain check

Requires longanon >=0.23 and actual optional sdcMicro. Run locally into NEW
directories (existing evidence is never overwritten):

```sh
Rscript longitudinal.R NEW_LONGITUDINAL_DIRECTORY
Rscript cross-sectional.R NEW_CROSS_SECTIONAL_DIRECTORY
```

These commands run installed recipes and save public candidates separately
from PRIVATE original rows/correspondence. Never distribute private folders.
The study protocol and recorded summaries are in the source repository's
validation/grouping-repair-0.23 directory, outside the installed package.

Longitudinal confirmation uses 16 fresh cohorts from the two previously examined
laws, six additional held-out definitions, and four products at k=5,C=.8. The
endpoint-MDAV enriched arm uses exactly the existing baseline's partition,
so representation and grouping are not confused. Complete emitted signatures,
every source interval and all per-unit bounds are independently checked. Public
analysts run in separate R processes without source rows. These laws require
balanced disjoint waves; they do not establish arbitrary irregular-data utility.

Cross-sectional checks use all rows of installed sdcMicro testdata/testdata2,
four numeric columns and sex as the sensitive category. The unit is one PERSON;
household IDs, weights and other quasi-identifiers are excluded. No household
protection or survey inference follows. The repository stores aggregate results;
the installed package does not duplicate third-party data.

Native MDAV is a k-only baseline. For a category ceiling, report whether it
actually meets that ceiling; the facade's MDAV arm additionally repairs unsafe
groups. The native C=1 and facade MDAV values must agree up to floating arithmetic.
Mean preservation is a construction property, not evidence of analysis utility.
Variance/correlation, threshold and regression changes are reported separately.
No result is presented as differential privacy or a universal method ranking.
