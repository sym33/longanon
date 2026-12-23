# longanon

R tools for disclosure control and statistical analysis of longitudinal data.
Create candidate releases for trajectories, irregular measurements and timed
events. Audit which histories are compatible with stated background
knowledge, then compare what each release can answer exactly or bound.

## Installation from GitHub

```r
install.packages("remotes")
remotes::install_github("sym33/longanon")
```

## First example

```r
source(system.file("examples/choose-release.R", package = "longanon"))
vignette("start-here", package = "longanon")
```

The example uses artificial customer histories to compare a release's support
for repeat-purchase questions and its disclosure audit.

## Paper

Miletic and Sariyar (2026). [longanon: Statistical Analysis of
Disclosure-Controlled Longitudinal Data Releases in R](https://arxiv.org/abs/2612.34965).
