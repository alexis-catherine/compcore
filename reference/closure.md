# Closure and centred log-ratio

`closure()` rescales each row to sum to 1. `clr()` gives the centred
log-ratio of each row, `log(y) - mean(log(y))`. Neither checks its
input; use
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md)
for checked transforms.

## Usage

``` r
closure(X)

clr(Y)
```

## Arguments

- X, Y:

  Numeric matrix with one row per individual. `Y` must be strictly
  positive.

## Value

A matrix of the same size.

## Details

These are experimental: their names and arguments may change.

## See also

Other composition tools:
[`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md),
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.md),
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md),
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md),
[`fixed_effect_cov()`](https://alexisgarretson.com/compcore/reference/fixed_effect_cov.md),
[`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md),
[`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)

## Examples

``` r
Y <- closure(rbind(c(5, 3, 2), c(1, 1, 8)))
Y
#>      [,1] [,2] [,3]
#> [1,]  0.5  0.3  0.2
#> [2,]  0.1  0.1  0.8
rowSums(clr(Y))   # zero
#> [1] 1.110223e-16 2.220446e-16
```
