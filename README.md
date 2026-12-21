# compcore

<!-- badges: start -->
[![R-CMD-check](https://github.com/alexis-catherine/compcore/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/alexis-catherine/compcore/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Log-ratio transforms and summaries for compositional traits, shared by
[compQG](https://alexisgarretson.com/compQG/) (animal models) and
[qtl2comp](https://alexisgarretson.com/qtl2comp/) (QTL scans with R/qtl2).

Documentation: <https://alexisgarretson.com/compcore/>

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

See [Get started](https://alexisgarretson.com/compcore/articles/compcore.html)
and, for closure, log-ratios, bases and zeros, the
[compositional data primer](https://alexisgarretson.com/compcore/articles/compositional-primer.html).

## Possible future additions

- A helper that repeats an analysis across a grid of `delta` values.

## Related packages

Sibling packages: [compQG](https://alexisgarretson.com/compQG/) (animal
models of compositions), [qtl2comp](https://alexisgarretson.com/qtl2comp/)
(QTL mapping of compositions with R/qtl2) and
[rrQG](https://alexisgarretson.com/rrQG/) (random regression for
non-compositional traits).

## Citation

`citation("compcore")` gives the reference to cite. If you use compcore
through compQG or qtl2comp, cite that package instead.

## Getting help

Report bugs and ask questions at
<https://github.com/alexis-catherine/compcore/issues>, with a small
reproducible example.
