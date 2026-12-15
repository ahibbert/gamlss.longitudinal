# gamlss.longitudinal

Fit longitudinal GAMLSS models with first-order copula dependence. Covariates
can enter the predictors for the marginal distributions and for within-subject
dependence.

The package is under active development.

## Install

```r
remotes::install_github("ahibbert/gamlss.longitudinal")
library(gamlss.longitudinal)
```

## Start here

For a full overview of available support articles / vignettes: [Article guide](https://gamlsslongitudinal.aydins-workbench.com/articles/site-guide.html)

After installation, run the package new-user smoke test to check its basic
workflow. This is separate from the paper workflow's `smoke`, `paper` and `full`
profiles:

```r
source(system.file("smoke-tests", "new-user-smoke.R", package = "gamlss.longitudinal"))
```

Two workflow examples to get started:

- [Minimal workflow](https://gamlsslongitudinal.aydins-workbench.com/articles/standard-workflow.html)
- [Detailed worked example](https://gamlsslongitudinal.aydins-workbench.com/articles/native-simulation-workflow.html)

Reference guides for specific parts of the workflow:

- [Inference](https://gamlsslongitudinal.aydins-workbench.com/articles/inference-uncertainty.html)
- [Diagnostics](https://gamlsslongitudinal.aydins-workbench.com/articles/diagnostics-decisions.html)
- [Simulator usage](https://gamlsslongitudinal.aydins-workbench.com/articles/simulator-usage.html)

## Review and reproducibility

For package review, see [REVIEW.md](REVIEW.md). For the paper, open
[START-HERE.md](https://github.com/ahibbert/gamlss.longitudinal/releases/download/paper-replication-v17/START-HERE.md)
and choose the appropriate asset from the [v17 release](https://github.com/ahibbert/gamlss.longitudinal/releases/tag/paper-replication-v17).

| Task | Release asset |
| --- | --- |
| Inspect the pinned code without running Python | `gamlss-longitudinal-v17-matched-source.zip` |
| Run the replication profiles | `gamlss-longitudinal-reviewer-v17.tar.gz` |
| Stage the 42 verified manuscript files | `gamlss-longitudinal-v17-publication-replay.zip` |

## References

The marginal modelling framework follows GAMLSS, as described by Stasinopoulos and colleagues (2024). The dependence layer uses bivariate copulas, following standard copula references, e.g. Nelsen (2006).

The motivating bivariate-methods comparison is:
Sareff-Hibbert, A. *A comparison between copula-based, mixed model, and
estimating equation methods for regression of bivariate correlated data*.
<https://arxiv.org/abs/2410.11892>
