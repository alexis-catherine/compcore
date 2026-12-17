# Check a composition or a basis

`check_composition()` returns `Y` as a numeric matrix with rows summing
to 1, or stops with a message that says how to fix the problem. Rows
summing to 100 are read as percentages, with a message; other rows that
do not sum to 1 are rescaled, with a warning that gives the range of row
sums. Unnamed parts are named `p1, p2, ...`. `check_basis()` stops
unless `basis` is a `D x (D-1)` matrix with orthonormal columns that sum
to zero.

## Usage

``` r
check_composition(Y, allow_zeros = FALSE, arg = "Y")

check_basis(basis, D)
```

## Arguments

- Y:

  Matrix or data frame of parts.

- allow_zeros:

  If `FALSE`, zeros are an error that names the parts and gives a line
  to replace them.

- arg:

  Name of the argument, used in messages.

- basis:

  Candidate basis.

- D:

  Number of parts.

## Value

`check_composition()`: the closed matrix. `check_basis()`: `TRUE`,
invisibly.

## Details

These are experimental: their names and arguments may change.

## See also

Other composition tools:
[`closure()`](https://alexisgarretson.com/compcore/reference/closure.md),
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
check_composition(rbind(c(a = 50, b = 30, c = 20)))
#> Rows of `Y` sum to 100; read as percentages.
#>        a   b   c
#> [1,] 0.5 0.3 0.2
check_basis(comp_ilr_basis(3), 3)
```
