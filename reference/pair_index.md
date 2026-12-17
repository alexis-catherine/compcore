# Basis helpers

`pair_index()` lists all pairs of parts `i < j` as a two-column matrix,
the order used for pairwise log-ratios. `contrast_labels()` describes
each basis column as `"a+b / c"` when it is a balance (equal weights
within each side) and as `"zj"` otherwise. `match_basis()` puts the rows
of a named basis in the order of `parts`; names that do not match are an
error, and a basis without row names, or with row names `1, ..., D` as
from
[`compositions::ilrBase()`](https://rdrr.io/pkg/compositions/man/ilrBase.html),
is used by position.

## Usage

``` r
pair_index(D)

contrast_labels(basis)

match_basis(basis, parts)
```

## Arguments

- D:

  Number of parts.

- basis:

  A `D x (D-1)` ilr basis.

- parts:

  Part names, or `NULL`.

## Value

`pair_index()`: an integer matrix with two columns. `contrast_labels()`:
a character vector, one label per column. `match_basis()`: the basis,
reordered, with its `"contrasts"` attribute kept.

## Details

These are experimental: their names and arguments may change.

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
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)

## Examples

``` r
pair_index(3)
#>      [,1] [,2]
#> [1,]    1    2
#> [2,]    1    3
#> [3,]    2    3
B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
contrast_labels(B)
#> [1] "a / b+c" "b / c"  
match_basis(B, c("c", "a", "b"))
#>           z1         z2
#> c -0.4082483 -0.7071068
#> a  0.8164966  0.0000000
#> b -0.4082483  0.7071068
#> attr(,"contrasts")
#> [1] "a / b+c" "b / c"  
```
