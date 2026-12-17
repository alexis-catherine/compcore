# Jacobian of the inverse ilr transform

The `D x (D-1)` matrix `(diag(y) - y y') Psi`, the derivative of
[`comp_ilr_inv()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md)
at composition `y`. It maps ilr-scale covariances to first order on the
proportion scale, and its expectation over the phenotypic distribution
gives the exact map in
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md).

## Usage

``` r
ilr_jacobian(y, basis)
```

## Arguments

- y:

  A composition: a vector of proportions summing to 1.

- basis:

  The `D x (D-1)` ilr basis.

## Value

A `D x (D-1)` matrix.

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
[`fixed_effect_cov()`](https://alexisgarretson.com/compcore/reference/fixed_effect_cov.md),
[`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)

## Examples

``` r
B <- comp_ilr_basis(3)
ilr_jacobian(c(0.5, 0.3, 0.2), B)
#>              z1          z2
#> [1,]  0.3061862 -0.03535534
#> [2,] -0.1837117  0.19091883
#> [3,] -0.1224745 -0.15556349
```
