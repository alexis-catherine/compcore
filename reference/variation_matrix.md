# Variation matrix

The `D x D` matrix with `T[i, j] = Var(log(y_i / y_j))`, computed from a
covariance matrix `V` of ilr coordinates. It does not depend on the
basis, so the ratio of two variation matrices, such as additive genetic
over phenotypic, gives the heritability of every pairwise log-ratio.

## Usage

``` r
variation_matrix(V, basis)
```

## Arguments

- V:

  A `(D-1) x (D-1)` covariance matrix on the ilr scale.

- basis:

  The basis `V` is expressed in.

## Value

A symmetric `D x D` matrix with zero diagonal, named after the rows of
`basis`.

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
[`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md),
[`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md)

## Examples

``` r
B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
variation_matrix(diag(2), B)
#>   a b c
#> a 0 2 2
#> b 2 0 2
#> c 2 2 0
```
