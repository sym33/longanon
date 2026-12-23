# Three-method core: implementation and acceptance plan

Date: 2026-11-18. Selection is purpose-driven, not a claim of bibliometric rank.
Keep frozen 0.6.0 and earlier archives/results. Experimental portfolio remains
available but is not the advertised core. No new method families.

1. **STS microaggregation (Nin/Torra 2006):** same-grid numeric trajectories,
   temporal slope distance, arithmetic representatives, explicit MDAV tail/ties.
   Source: https://www.iiia.csic.es/media/filer_public/22/79/2279d3d9-0662-427a-8b84-60693109ef8a/iiia-2006-1368.pdf
2. **LDA (Tamersoy et al. 2012):** original leaf-domain denominator, original
   representative-based A-GS objective (not cluster-size-weighted surrogate),
   two hierarchy-coded QIs, sequential clustering and independently checked
   complete histories INCLUDING empty histories. No unprotected SA appended.
   Source: https://acartamersoy.github.io/papers/tamersoy_titb12.pdf
3. **TLKC (Rafiei et al. 2020):** actual sequence and relative-time knowledge
   modes, MVT/MFT privacy-gain/utility-loss suppression, support-pruned frequent
   mining and length-bounded violation search. Separate independent audit.
   Source: https://www.vdaalst.com/publications/p1153.pdf

Source conformance is an acceptance gate, not inferred from a package check.
Printed pseudocode ambiguities, deterministic ties, continuous-time adaptations,
and limitations must be specified. Neither k nor confidence is equivalent to DP.

## Data locked before evaluation

- nlme::Orthodont: all 27 children, four common ages. Descriptive age trajectories;
  no causal interpretation or invented known population truth.
- datasets::Indometh: six people, eleven matched unevenly-spaced PK measurements.
  AUC, terminal slope and variability; k=2 feasible, small illustrative example.
- survival::pbcseq: public repeated clinical measurements with actual irregular
  observation times. Full subject roster, missing-row handling reported. Fixed
  illustrative bilirubin bins (<2, 2–<5, >=5) and one-year time bins; these are
  declared public analysis bins, NOT clinical recommendations. LDA protects both
  declared QIs; TLKC protects declared sequence/relative-time knowledge only.
- Simulations: regular random-slope curves and ordered low/middle/high state
  sequences with an explicit latent progression mechanism, null/alternative
  effects, sparse follow-up. Distinct calibration/validation seeds; no tuning
  after observing main outcomes. Complete zero-event rosters remain included.

## Endpoints

Numeric: group slope contrast, between-person slope variance (known truth after
measurement-error correction in simulation), curve roughness, AUC distribution,
failures and naive-interval calibration. A mean-only endpoint is insufficient.
Events: proportion with ordered low-before-high progression, transition structure,
sequence retention, temporal-bin uncertainty. Generalized labels stay sets;
report definite/possible released-history progression, not fabricated midpoints
or certified bounds on missing original events. Suppression-induced changes are
measured against the original target. No invented post-generalization CI.

Comparators: actual sdcMicro MDAV on the same numeric representation; actual
flexsynth standard nested/linked engine. Person-DP is a separately labelled arm
only where analysis/budget is supported. Equal privacy is NOT presumed. Compute
bounded-knowledge empirical linkage diagnostics separately from utility.

## Acceptance order

A. Independent small oracles and paper equations; fail-closed resource budgets.
B. Executable public-data cases with raw-data provenance and explicit exclusions.
C. Technical smoke, then locked independent simulation; all failures retained.
D. Core user vignette, reference/result report and updated development manuscript.
E. Build archive and complete local R CMD check. No cloud/CI/publication.

Success means correct, usable methods with reproducible task-specific evidence.
No superiority threshold is imposed; unsupported utility claims are rejected.
