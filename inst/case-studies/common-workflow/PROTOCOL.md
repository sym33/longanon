# Common public workflow: demonstration grid

Defined on 23 November 2026 before executing the grid. The scientific object is
the observed question-level profile for regular curves and native irregular
measurements. Existing event and paired-interval studies supply separate evidence.

Six independent cohorts per domain contain 96 complete units. Seeds are
830001–830006 (regular) and 840001–840006 (irregular). Both use the existing
`longitudinal_design` law with one episode of length one, OU node memory .25,
coupling .5, regime strength .4, rare motif .05, noise .15 and trend effect .3.
Regular data have 24 points, no missing/repeated observations or empty units.
Only the explicitly selected signal1 common-grid projection is protected.
Irregular data have 32 latent nodes, visit rate 10, informative visiting .8,
dropout .15, missing .08, repeats .1, shared clock probability .3 and empty-unit
probability .05. All native measurement channels, statuses and units remain input.

Each source cohort is used at k=4 and k=8. Regular grouping uses Euclidean and
STS distances within the same native whole-curve MDAV construction. Irregular
grouping uses summary and temporal features within the same farthest-point
measurement-set construction, category ceiling 1, no public strata, .1 time
cells, .25 value cells and feature window [0,1]. This gives 48 products.
Method seeds are 850000 + 100*domain + 10*cohort + configuration index.

Regular readouts are the mean, standard deviation and fraction above zero of
unit changes from [0,.5) to [.5,1.01), plus the mean observed full-window slope.
They describe the released point histories. Their differences from independently
calculated source statistics are private evaluation quantities.

Irregular readouts are equal-unit observed mean, full-window slope and early/late
change for signal1, with the same windows. The producer declares these tasks;
public readouts use exact task extrema and eligible counts. Private source
statistics independently check every returned cohort-level enclosure.

Record every product's status, complete roster, achieved support, category
share, public record count, query result and source comparison. Preserve errors
as rows. Summaries use the six source cohorts per domain and configuration;
each task retains its units. Point error and identification width are separate
columns. The comparison observes configurations, with no aggregate winner or
required utility threshold. This grid demonstrates the common software path
under two declared artificial laws.
