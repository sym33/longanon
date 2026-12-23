# Choose a geometry, then inspect its public analysis profile

`anonymize_options()` lists the supported typed routes, their default methods,
public products and protection models. The routing code reads this same table.
`analyse_anon()` and `compare_anon()` report the actual method and grouping
geometry from the audited public object, including after saving and reopening.

## Regular curves

The common default is `method="euclidean"`, matching the native
`anonymize_trajectories()` default. It compares complete curve values. For
T-point curves x and y, its distance is proportional to

    sqrt(sum((x - y)^2)).

For a constant shift y=x+c, this is sqrt(T)*abs(c). The value-space geometry
therefore retains level differences as a grouping consideration.

`method="sts"` explicitly emphasises slopes:

    sqrt(sum(((diff(x)-diff(y))/diff(time))^2)).

A constant shift contributes zero. Choose this geometry when adjacent changes
are the intended grouping emphasis. The public profile then shows the resulting
level, change and dispersion summaries at the actual achieved support.

The executable `examples/method-choice.R` illustrates this distinction with
eight artificial shifted curves. It reports achieved supports two and eight
alongside their different remaining dispersion. The recorded six-cohort grid
also shows Euclidean/STS change-SD errors of .101/.397 at k=4 under its declared
law. These observations accompany the metric definitions.

For a whole-curve sdcMicro grouping backend, choose `method="mdav"`.

## Native irregular measurements

The default method is `farthest`, with temporal features. The analyst declares
the observed-statistic tasks and public time window. `control=list(features=
"summary")` changes the grouping representation; `"temporal"` adds time-related
features. In the recorded grid, temporal features tighten slope/change bounds
and widen observed-mean bounds. Inspect the questions relevant to the intended
use, with their eligible counts and units. `method="mdav"` selects the actual
sdcMicro grouping backend within this same measurement-set construction.

## Event histories

The default `recurrent` method coarsens a common public time grid and retains
every recorded event. `fixed`, `adaptive` and `mdav` select other partition
routes with explicit preservation controls and common actual-content audits.
The analyst declares the clock, public grid, protection coordinates and labels
to preserve. The public profile reveals window, gap and order resolution.

## Responsibilities in the workflow

The analyst supplies the substantive unit, observed projection, protection
model and analysis questions. The package constructs the typed product,
checks its emitted content, retains clock/denominator metadata and computes the
supported public readout. `compare_anon()` keeps those decisions and observed
coordinates visible for each candidate and question.
