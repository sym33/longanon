# Decision-oriented study for longanon 0.10.0

[Fixed operating protocol](PROTOCOL.md) · [reporting notes](REPORTING-NOTES.md)

This is a local simulation study separating row-wise protection, complete-person
representation and explicitly temporal models. The 0.9.0 comparison remains
exploratory evidence. Raw cohort directories, module errors and source locks
remain alongside final results. Technical smoke cohorts are excluded.

From the project root:

```sh
Rscript validation/decision-study/run-local.R
Rscript validation/decision-study/run-event-local.R
Rscript validation/decision-study/summarize.R
python3 validation/decision-study/render.py
```

The event controller can also start concurrently and waits for numeric completion
before taking local CPU slots. Each controller uses at most four local processes.
Do not edit locked analysis/helper scripts during execution. Workers preserve
incomplete evidence rather than silently overwrite it. Do not merge repeated
attempts into independent sample counts.

The source package bundles the scripts under `inst/benchmarks/decision-study/`.
From an unpacked source root, with longanon and the stated dependencies already
installed, `Rscript inst/benchmarks/decision-study/reproduce.R` materializes the
validation source layout and runs both studies plus the CSV summaries. It does
not download dependencies. Graphics require Python/matplotlib; the manuscript
and its older exploratory sections are project artifacts, outside the installed
R package. Retrospective failure-replay summaries are retained metadata from the
0.9.0 project; reproducing those old releases requires its preserved inputs/code.
