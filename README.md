\# augRCBDmet



<!-- badges: start -->

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25638248.svg)](https://doi.org/10.5281/zenodo.25638248)
\[!\[R-CMD-check](https://github.com/deepaknarikot/augRCBDmet/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/deepaknarikot/augRCBDmet/actions/workflows/R-CMD-check.yaml)

<!-- badges: end -->



\*\*augRCBDmet\*\* is a modern, dependency-lean R package for \*\*single-environment\*\*

and \*\*multi-environment (MET)\*\* augmented randomized complete block design

(RCBD) trials in plant breeding and germplasm evaluation.



\## Key Features



\- \*\*Messy-data ingestion (`read\_aug()`, `as\_aug\_data()`):\*\* Imports CSV, TSV,

&#x20; tibbles, and single- or multi-sheet Excel workbooks; auto-maps common breeder

&#x20; column headers; scrubs summary rows and dirty NA tokens; auto-detects checks.

\- \*\*Preflight trial diagnostics (`diagnose\_trial()`):\*\* Flags disconnected

&#x20; blocks, incomplete check plots, duplicated test entries, insufficient error

&#x20; degrees of freedom, high skewness, and extreme outliers before analysis.

\- \*\*Single-environment Federer (1956) core (`fit\_aug\_single()`):\*\* Computes

&#x20; Treatment-Adjusted and Block-Adjusted ANOVAs, adjusted means (falling back

&#x20; smoothly to connected OLS BLUEs when check plots are missing), 4-way SED/CD,

&#x20; and genetic variability parameters (GCV, PCV, ECV, broad-sense heritability,

&#x20; GA, and GAM).

\- \*\*Multi-environment MET engine (`fit\_aug\_met()`, `get\_means()`):\*\* Runs

&#x20; inverse-variance weighted two-stage analysis (with Bartlett's error-variance

&#x20; heterogeneity test) or single-stage plot-level `'lme4'` mixed models,

&#x20; returning BLUEs, BLUPs, variance components, and Cullis generalized

&#x20; heritability.

\- \*\*Stability \& GGE / HA-GGE biplots (`analyze\_stability()`, `plot\_gge()`):\*\*

&#x20; Computes Finlay-Wilkinson, Eberhart-Russell, and Wricke's ecovalence metrics

&#x20; plus publication-ready Mean vs. Stability and Which-Won-Where biplots.

\- \*\*Auto-manuscript \& subfolder reporting (`write\_methods()`, `export\_report()`):\*\*

&#x20; Drafts Materials \& Methods and Results paragraphs and bundles CSVs, formatted

&#x20; Excel (`.xlsx`), Word (`.docx`), and high-DPI PNG or 600 DPI TIFF figures.



\## Installation



Install the development version from GitHub:



```

r

\# install.packages("remotes")

remotes::install\_github("deepaknarikot/augRCBDmet")





\## Quick Start



r

library(augRCBDmet)

data("pulse\_met")



\# 1. Standardize and audit the trial

aug <- as\_aug\_data(pulse\_met)

diagnose\_trial(aug)



\# 2. Single-environment Federer (1956) analysis

fit1 <- fit\_aug\_single(aug, env = "Env1")

summary(fit1, trait = "EY")



\# 3. Multi-environment weighted two-stage MET analysis

fit\_met <- fit\_aug\_met(aug, traits = c("EY", "HSW"))

summary(fit\_met, trait = "EY")



\# 4. Stability metrics and HA-GGE biplot

st <- analyze\_stability(fit\_met, trait = "EY", scaling = "ha\_gge")

plot\_gge(st, type = "mean\_stability", label\_top = 8)


## Citation

If you use `augRCBDmet` in your research, please cite it as:

> Deepak Babu N (2026). *augRCBDmet: Augmented RCBD Multi-Environment Trial Analysis and GGE Biplots* (v0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25638248
