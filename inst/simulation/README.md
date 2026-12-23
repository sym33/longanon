# Bundled artificial data and rights

`long_regular`, `long_irregular` and `long_events` are generated exclusively by
the package's own public mathematical laws. They contain no clinical source
records, empirical parameter fits, resampled people or copied measurement plans.
Both the generator code and these newly generated examples are provided under
the package GPL-3 licence. Reference datasets retain their separate licences;
none is bundled here.

Each object contains `data` (the native longitudinal history) and `metadata`
(the full design, seed, namespace, model version and provenance). The data tables
are subjects, episodes, measurements, events, dictionary and event attributes.
Time and value units are `model_time` and `model_value`. Variables `signal1`
and `signal2` are artificial marks; `group` is a balanced assigned exposure and
`sensitive` an artificial case attribute. Event labels are `begin`, `activity_A`,
`activity_B`, `target`, `close`. They have no medical interpretation.

Latent truth is deliberately absent. Recreate it with the recorded design/seed
and `simulate_longitudinal(...,return_truth=TRUE,id_prefix=metadata$id_prefix)`;
give only the data tables to methods and attackers. The node-based latent law
is a linear interpolant of OU Gaussian nodes, not an exact continuous OU path.
Its coefficient is not automatically an observed-data regression estimand.

`generate-examples.R` recreates all three examples in a chosen output directory.
It never downloads data or writes into an installed package. The manifest records
exact seeds and model version. The repository maintainer wrapper is
`data-raw/generate.R`. These examples illustrate structure; their presence does
not establish clinical realism or anonymisation of confidential source data.
