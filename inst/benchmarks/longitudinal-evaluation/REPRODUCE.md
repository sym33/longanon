# Reproduce the extended local comparison

These are the exact study scripts, bundled without private outputs or generated
forests. They use simulated data only and actual installed sdcMicro, flexsynth,
ranger, nlme and survival. Install longanon 0.9.0 and its suggested dependencies.

From the unpacked SOURCE archive root (containing DESCRIPTION, R and inst):

```sh
mkdir -p validation/longitudinal-evaluation
cp inst/benchmarks/longitudinal-evaluation/*.R validation/longitudinal-evaluation/
cp inst/benchmarks/longitudinal-evaluation/*.md validation/longitudinal-evaluation/
LE_SCENARIO=regular Rscript validation/longitudinal-evaluation/run-numeric.R validation/longitudinal-evaluation/development-regular 0
LE_SCENARIO=irregular Rscript validation/longitudinal-evaluation/run-numeric.R validation/longitudinal-evaluation/development-irregular 0
Rscript validation/longitudinal-evaluation/run-parallel-validation.R
Rscript validation/longitudinal-evaluation/run-events.R validation/longitudinal-evaluation/events 64
Rscript validation/longitudinal-evaluation/summarize.R
Rscript validation/longitudinal-evaluation/input-diagnostics.R
```

The two development processes and event study can run concurrently. Numeric
validation uses four local workers after BOTH development series finish; fixed
per-cohort/per-method seeds preserve input cohorts. The scripts refuse to
replace a nonempty destination. Use fresh output paths or a fresh source tree
for another run. Substantial local runtime and memory are expected. Keep the four-worker limit on a 16 GB laptop; increasing workers can increase paging rather than throughput. The final execution uses compact public-stratum caches, batched probability-forest scoring, explicit temporary cleanup and atomic per-cohort claims, without changing scientific parameters. This is not
an installation test or an automatically executed example.

No event history is manufactured for the sdcMicro count-only comparator.
Generalized first-passage times remain nonidentified, and linked synthetic
pooling is not endorsed. See PROTOCOL.md and ANALYSIS-PLAN.md before interpreting
risk budgets, rare-tail results, proper multiple synthesis or coverage.
