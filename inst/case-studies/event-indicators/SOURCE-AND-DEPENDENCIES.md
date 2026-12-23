# Source, dependencies and reproduction

Install longanon 0.19.0 and optional sdcMicro before executing the complete
four-configuration comparison. The external route additionally needs xml2.
Use an R library discoverable by the same Rscript used for reproduction.
The public-only analyst needs longanon; it never needs sdcMicro, xml2, the
original source or a private bundle.

Find the installed directory with:

    system.file("case-studies", "event-indicators", package="longanon")

Run its reproduce.R with --mode simulated --output NEW_DIRECTORY. The directory
must not already exist. The result separates public candidates/analyses from
private source maps and validation. The own-law public-example.rds can also be
read directly by temporal_indicators(). Its seed and model are documented by
the reproduction script and generated source record.

For external reproduction, independently obtain:

Felix Mannhardt (2016), Sepsis Cases - Event Log, 4TU.ResearchData.
https://doi.org/10.4121/uuid:915d2bfb-7e84-49ad-a286-dc35f063a460

Creator/source metadata:
https://research.tue.nl/en/datasets/sepsis-cases-event-log/

The source describes randomized absolute timestamps with unchanged within-case
gaps. This application uses original first-record elapsed hours, not admission
or sepsis onset. It protects recorded cases, not unverified linked natural
persons. It excludes 63313 event-attribute values, raw timestamps and original
identifiers from its protected projection.

Run reproduce.R with --mode sepsis --input LOCAL_SOURCE.xes.gz --output
NEW_DIRECTORY. The source hash is recorded with the actual run. The full data
contain 1050 cases, 15214 events, sixteen activity labels and 823 recorded
IV Antibiotics target cases/occurrences in this import.

Public availability does not establish redistribution rights. No original or
transformed external rows are bundled. The package includes attributed aggregate
scientific comparisons only. Software GPL-3 does not license the external data.
The external source was previously explored; the completed application is not
an independent confirmation study or a clinical validation.
