# Three temporal application kernels, longanon 0.20

The installed source-free analyses are temporal_query(), temporal_patterns(),
temporal_index(), interval_overlap(), and audit_temporal_history().
interval_cohort()/anonymize_intervals()/audit_intervals() provide the distinct
paired-profile family. None of these extends the old event L<=2 guarantee to
arbitrary intervals or arbitrary joint release plans.
anonymize_recurrent_events() adds a qualified common-grid no-deletion method
that rechecks joint patterns after every adjacent-cell merge. It is finite
and explicitly budgeted; no global optimality or successful utility is implied.

generate.R specifies the own laws and public query pool. The two bundled
examples use 128 units: temporal_recurrence uses seed 200100 and the coupled
event law; temporal_overlaps uses seed 200101 with one interval per label.
All units, clocks, labels and paired intervals are artificial. There are no real
rows, fitted clinical parameters, copied source schedules or hidden evaluator
truth in the examples. Times are model hours, not clinical treatment rules.
The data-raw recipe regenerates these objects.

The event law has four semi-Markov return cycles, gamma(shape=3,scale=.35*speed)
gaps and context at the first-gap midpoint. Branches are B/C. In the coupled
design branch persistence is .8 before an independent balanced redraw, and
speed=exp(N(0,.35^2)-.35^2/2). The independent design has unit speed and independent
balanced branches. The observation window is [0,24), with a source anchor at zero.
This is a specified explanatory law, not a validated clinical process.

The interval law uses three states A/B/C per recurrence, starting in an
early/late phase at .25+8*(recurrence-1)+4*bit plus uniform(-.1,.1) jitter.
The three bits are sampled uniformly from even-parity words with probability
.65 and odd-parity words otherwise. Duration is 2+uniform(-.1,.1).
Consequently one-/two-bit laws agree across parity components; their triple
early coupling differs. Recurrences are independent given the specified law.

## Portable finite pilot

Install longanon 0.20.0, sdcMicro and jsonlite, plus Python OpenDP. Set
LONGANON_OPENDP_PATH to the local OpenDP module directory and explicitly run:

    Rscript --vanilla reproduce.R --output NEW_DIRECTORY --n 240 --repetitions 6 --allow-contrib yes

The original pilot records 156 attempts in 24 cohorts. After its preservation
failures, extension.R compares the added joint-grid method and six references
on twelve NEW event cohorts (seeds 300001..300006,301001..301006):

    Rscript --vanilla extension.R --output ANOTHER_NEW_DIRECTORY --n 240 --repetitions 6 --allow-contrib yes

This is a post-pilot extension, not a concealed original prespecified success.
Four initial replicate-1 seeds also appeared in the n=40 development smoke
check; the extension seeds are disjoint. Its 84 attempts do not add another
interval study. The corrected checker indexes private source maps in explicit
roster-canonical order, matching the event validator's documented convention.

The independent fixed linked-publication witness runs without OpenDP/sdcMicro:

    Rscript --vanilla linkage.R YET_ANOTHER_NEW_DIRECTORY

It deliberately changes to stable public keys, verifies each output separately,
then checks a joint positive probe in a separate public R process. It is a
boundary diagnostic, not a general serial anonymizer or a fresh-alias attack.

There are two designs per source family, six independent cohorts per design,
and a fixed public pool of eight query definitions per family. This is a small
feasibility pilot, not powered confirmation or a universal complexity cutoff.
Both DP references are alternative releases with epsilon=1: one prespecified
primary query and the full finite workload. Actual checked integer OpenDP
components use basic composition across all protected casewise binary counts.
No seeded R-noise substitute is used. Fixed cohort size is public and the
relation is whole-unit replacement, not add/remove membership.
Contrib opt-in and complete-pipeline caveats from the existing backend apply.

The full workload is known to ALL products. Choosing a different pool member
after release uses no new source query. No utility for queries outside that
pool is claimed for the DP workload output. The dictionary index additionally
supports the documented timed-pattern grammar on its retained labels.
The actual MDAV query-feature reference preserves full-cohort means by
construction and has only its complete-feature-signature k contract, rather
than the event model's sensitive-category bound or DP.

Every successful artifact is evaluated by public-analysis.R in a separate
Rscript process. Only the public artifact pathname enters. PRIVATE original
cohorts, actual predicate scores and correspondences remain under private/.
checks.R supplies independent literal source estimators and correspondence/
signature tests. The independent event census comes from the earlier installed
complete event case. No real-source access or network download is needed.

Known-constraint, resource and execution failures stay in runs.csv.
Identification bounds and DP mechanism-error intervals are labelled separately.
The pilot records useful width <=.10 as an illustrative feasibility threshold,
not a clinical standard. The confidence statement is for the entire finite
DP workload, not population sampling.

Index projection is postprocessing of its parent protected artifact.
It is not an independent algorithm or a replication of a published fast index.
Recorded DP draws must be replayed for exact numerical reproduction; rerunning
the actual mechanism produces new private noise.
