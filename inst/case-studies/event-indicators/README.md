# Complete event-history indicator application

The portable entry point uses the installed longanon package:

    Rscript reproduce.R --mode simulated --output NEW_DIRECTORY
    Rscript reproduce.R --mode sepsis --input LOCAL_SOURCE.xes.gz --output NEW_DIRECTORY

The own-law route uses the existing event simulator with 160 complete units.
The external route accepts an independently obtained Sepsis source and imports
all 1050 cases/15214 events, explicitly excluding other attributes from the
protected projection. Neither original nor transformed real rows are bundled.
Original source rights remain separate from the GPL-3 software.

The target is a RECORDED first event from the original first-record clock.
Case-level protection does not imply natural-person protection across multiple
unlinked cases. Descriptive thresholds are not clinical treatment standards.

Files under output/public contain only actual public candidates and source-free
derived indicators. Files under output/private contain source correspondences
and private checks. These two trees must remain separate for real releases.
The comparison/verification report uses original source statistics privately;
do not append them to a confidential-data publication.

The public analyst can run separately:

    Rscript analyse-public.R PUBLIC_RELEASE.rds NEW_ANALYSIS_DIRECTORY

It receives no original or audit. All target occurrences must have been
preserved. temporal_indicators() reports finite-cohort identification bounds,
not sampling CIs, causal effects or a latent completion probability.
The limited positive exact-point/activity contract excludes membership,
known absence, extra covariates and repeated-release claims.

Reference arms include actual sdcMicro MDAV inside the same temporal interval
and case-repair pipeline. This is an adapted reference. Achieved protection,
failure, precision and context retention are reported together.
independent-checks.R contains a separate base-R case census and literal source
containment checks; it does not use the production token miner or summary code.
