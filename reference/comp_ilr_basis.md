# Orthonormal ilr basis

Builds the pivot (Hron et al.) basis, in which coordinate `j` contrasts
part `j` with parts `j+1, ..., D`. Any other orthonormal basis of the
same space is a rotation of this one; pass `rotation` to get it.

## Usage

``` r
comp_ilr_basis(D, rotation = NULL, parts = NULL)
```

## Arguments

- D:

  Number of parts (at least 2).

- rotation:

  Optional `(D-1) x (D-1)` orthogonal matrix. The returned basis is
  `pivot %*% rotation`.

- parts:

  Optional part names, used as row names.

## Value

A `D x (D-1)` matrix.

## Details

Heritabilities and genetic correlations of individual ilr coordinates
depend on the basis. Log-ratio and proportion-scale summaries do not.

## See also

Other composition tools:
[`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md),
[`closure()`](https://alexisgarretson.com/compcore/reference/closure.md),
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md),
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md),
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md),
[`fixed_effect_cov()`](https://alexisgarretson.com/compcore/reference/fixed_effect_cov.md),
[`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md),
[`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)

## Examples

``` r
Psi <- comp_ilr_basis(4)
round(crossprod(Psi), 10)   # identity: columns are orthonormal
#>    z1 z2 z3
#> z1  1  0  0
#> z2  0  1  0
#> z3  0  0  1
colSums(Psi)                # zero: columns are contrasts
#>            z1            z2            z3 
#> -1.665335e-16 -1.110223e-16  1.110223e-16 
```
