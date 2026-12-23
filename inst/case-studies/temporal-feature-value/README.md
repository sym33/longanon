# Incremental value of explicit overlap/lag features

Use the SAME range constructor with grouping=endpoints versus continuous,
the same full enriched output, k=5,C=.8 and .1 endpoint/duration grids. No method
or weight is fitted to outcomes. Endpoints already contain time; the extra
features are deterministic transformations that change the metric geometry.

Fresh confirmation (eight own-law cohorts at N=960):

```sh
Rscript reproduce.R NEW_DIRECTORY confirm
```

Retrospective missing-control completion (all 16 preserved 0.23 cohorts):

```sh
Rscript reproduce.R NEW_DIRECTORY retrospective OLD_0.23_LONGITUDINAL_DIRECTORY
```

The old directory must contain its public/private RDS artifacts and design.csv.
All old continuous candidates and answers are reused exactly. New directories
must not exist. Public candidates/answers are separate from PRIVATE source and
correspondence. Candidate arms are alternative releases, without a joint-release
guarantee. Independent cohort workers write separate folders. Execution is
locally validated on macOS; no other-platform validation is asserted.

Primary and secondary query definitions are unchanged from 0.23, never inputs
to grouping. Cohort-level effects, separate law/family outcomes, all failures,
source prevalence and the old absolute precision gate remain visible. Fresh
seeds under known laws provide limited confirmation, not clinical validation.
The source-repository protocol and script seals precede main outcomes.
