# Covariances on the proportion scale

Maps ilr-scale covariance matrices to heritabilities and genetic
correlations of the proportions themselves.

## Usage

``` r
comp_to_proportion(
  mu,
  VA,
  VR,
  basis,
  method = c("exact", "delta"),
  n_mc = 1e+05,
  fixed_variance = c("exclude", "include"),
  seed = NULL
)
```

## Arguments

- mu:

  Mean on the ilr scale: a vector of length `D-1`, or a matrix with
  `D-1` columns and one row per individual.

- VA, VR:

  Additive genetic and residual covariance matrices on the ilr scale.
  Add any other random-effect variances to `VR`.

- basis:

  The basis that `mu`, `VA` and `VR` are expressed in.

- method:

  `"exact"` or `"delta"`.

- n_mc:

  Monte Carlo sample size for `"exact"`.

- fixed_variance:

  `"exclude"` or `"include"`; see Details.

- seed:

  Random seed for `"exact"`. With a seed, the session's random numbers
  are left unchanged and the seed is stored in the result. With `NULL`,
  `"exact"` draws from the session's random number stream, so call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) first for a result
  you can reproduce.

## Value

A list with `VA` and `VP` (proportion-scale covariance matrices), `h2`,
`rG`, `mean` (mean composition), `J` (the mean Jacobian) and, when
given, `seed`.

## Details

- `"exact"`: `V_A,y = E[J] V_A,z E[J]'`, where `J` is the Jacobian of
  the inverse ilr transform
  ([`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md))
  and the expectation is over the phenotypic distribution, by Monte
  Carlo. `V_P,y` is the variance of the proportions around their
  expected value given the fixed effects.

- `"delta"`: the Jacobian evaluated at the centre only. Fast, but can be
  far off for rare parts or large variances.

Both are invariant to the choice of ilr basis.

When the model has fixed effects, give `mu` as a matrix with one row per
individual. The `"exact"` method then averages over those rows, that is,
over the covariate values in the data, and `"delta"` uses their mean.
`fixed_variance` decides whether variance explained by the fixed effects
counts as phenotypic variance. `"exclude"` (default) gives the
conditional heritability, `V_A / (V_A + V_R)`. `"include"` adds the
variance of the fixed-effect predictions across records to the
denominator. The two agree when there are no covariates.

Proportion-scale covariance matrices have rows summing to zero, so
negative genetic correlations between proportions are partly forced by
closure. Log-ratio summaries
([`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md))
do not have this problem.

## See also

Other composition tools:
[`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md),
[`closure()`](https://alexisgarretson.com/compcore/reference/closure.md),
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.md),
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md),
[`fixed_effect_cov()`](https://alexisgarretson.com/compcore/reference/fixed_effect_cov.md),
[`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md),
[`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)

## Examples

``` r
B <- comp_ilr_basis(4, parts = c("a", "b", "c", "d"))
mu <- as.numeric(comp_ilr(rbind(c(0.5, 0.3, 0.195, 0.005)), B))
VA <- diag(0.5, 3)
VR <- diag(0.5, 3)
comp_to_proportion(mu, VA, VR, B, "exact", n_mc = 1e4, seed = 1)$h2
#>         a         b         c         d 
#> 0.4627977 0.4432949 0.4305619 0.2263711 
comp_to_proportion(mu, VA, VR, B, "delta")$h2
#>   a   b   c   d 
#> 0.5 0.5 0.5 0.5 
```
