# Covariance of fixed-effect predictions

The covariance, across records, of the fixed-effect predictions on the
ilr scale (divided by the number of records). It is zero when every
record has the same mean.
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
adds it to the phenotypic variance when `fixed_variance = "include"`.

## Usage

``` r
fixed_effect_cov(mu, k)
```

## Arguments

- mu:

  A vector of length `k`, or a matrix with `k` columns and one row per
  record.

- k:

  Number of ilr coordinates.

## Value

A `k x k` matrix.

## Details

This is experimental: its name and arguments may change.

## See also

Other composition tools:
[`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md),
[`closure()`](https://alexisgarretson.com/compcore/reference/closure.md),
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.md),
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md),
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md),
[`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md),
[`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)

## Examples

``` r
fixed_effect_cov(rbind(c(0, 1), c(1, 1), c(2, 1)), 2)
#>           [,1] [,2]
#> [1,] 0.6666667    0
#> [2,] 0.0000000    0
```
