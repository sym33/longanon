# Repeated observed overlap, longanon 0.21

Run `Rscript reproduce.R NEW_DIRECTORY` after installing longanon and optional
sdcMicro. It uses six fixed fresh seeds 410001..410006, 240 units, three labels
and TWO observed intervals per label, all from the existing artificial source
law. It makes no internet request and uses no real records. For exact recorded
results replay saved CSVs; the sources and fixed method inputs are documented.

The four primary questions ask total simultaneous duration >=3 over [0,16)
for AB, AC, BC, ABC. One interval lasts <=2.1, requiring both recurrences.
Secondary thresholds are 1; decoder-check thresholds 2.75 and 3.25 are not
passed to the anonymizer. Grouping uses ALL nonempty label subsets and each
wave with public pivot .5, not the displayed thresholds. Every original
endpoint pair remains in the output with source containment checked privately.

There are three alternative readouts: original endpoint MDAV; new overlap-
feature MDAV with endpoint boxes only; and the SAME latter artifact interpreted
with its joint duration/support envelopes. Thus the latter two are a decoder
ablation at identical grouping and full-payload risk, not independent releases.
The boxes-only analyst deliberately ignores the additional public constraints.
The separate public process receives only a serialized candidate and public
query definitions. Independent source-grid integration and complete enriched-
signature checks verify all its results. Private bundles never enter that
process or a public candidate.

Each complete enriched profile must have at least k=5 compatible aliases and
maximum sensitive-category proportion C=.8. This is conditional finite-roster
compatibility, not DP, membership privacy or arbitrary auxiliary-prior/serial
protection. Both time and duration envelopes use outward .1 grids; no exact
source statistic extrema are added. The kernel supports balanced ordinal waves
with disjoint source spans and rejects incompatible inputs. A new window or
threshold needs no source access but can produce broad bounds.

The dataset temporal_repeated_overlaps uses a DIFFERENT seed, 410100. It is
an executable example, not one of the six efficacy cohorts or real clinical data.

For the explicit post-pilot sample-size extension, run:

    Rscript reproduce.R ANOTHER_NEW_DIRECTORY 960 4 420000

This retains the same source law, TWO recurrences, methods, pivot, questions
and gate, using four new source seeds. The six N=240 outcomes remain separate;
their original gate failure is not reclassified after seeing the larger sample.
