# compcore

<!-- badges: start -->
[![R-CMD-check](https://github.com/alexis-catherine/compcore/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/alexis-catherine/compcore/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Log-ratio transforms and summaries for compositional traits, shared by
[compQG](https://alexisgarretson.com/compQG/) (animal models) and qtl2comp
(QTL scans with R/qtl2).

## Installation

```r
# install.packages("remotes")
remotes::install_github("alexis-catherine/compcore")
```

## Example

```r
library(compcore)
Y <- rbind(c(0.5, 0.3, 0.2), c(0.6, 0.4, 0))
Y <- comp_replace_zeros(Y, delta = 1e-3)
Z <- comp_ilr(Y)
comp_ilr_inv(Z)
```

See `vignette("compcore")`.

## Possible future additions

- A helper that repeats an analysis across a grid of `delta` values.
