# Replace zeros in a composition

Two methods are available.

## Usage

``` r
comp_replace_zeros(
  Y,
  delta = 0.001,
  method = c("multiplicative", "squeeze"),
  below_delta = FALSE
)
```

## Arguments

- Y:

  Matrix or data frame of parts (proportions, percentages or counts).
  Each row is first rescaled to sum to 1, with a warning when that
  changes anything. Rows that are all zero are an error.

- delta:

  Replacement value on the proportion scale, for
  `method = "multiplicative"`: a single number between 0 and 1.

- method:

  `"multiplicative"` or `"squeeze"`.

- below_delta:

  If `TRUE`, values below `delta` are replaced as zeros are, with
  `method = "multiplicative"`. See the section on near-zeros.

## Value

A matrix of proportions with no zeros.

## Details

- `"multiplicative"` (Martin-Fernandez et al. 2003): each zero becomes
  `delta`, and the non-zero parts in that row are shrunk so the row
  still sums to 1. Ratios among the non-zero parts are unchanged, and
  rows without zeros are left alone.

- `"squeeze"` (Smithson and Verkuilen 2006, the "lemon squeezer"): every
  row, with or without zeros, is moved slightly toward the equal
  composition, `y' = (y (N - 1) + 1/D) / N`, where `N` is the number of
  rows and `D` the number of parts. For two parts this is exactly their
  `(y (N - 1) + 1/2) / N`. It needs no tuning value, but it changes the
  ratios among non-zero parts, and the amount of change depends on how
  many rows are in `Y`, so the same individual gets a different value if
  the data set grows. Apply it once to the full data set.

Either choice affects log-ratios that involve the replaced parts, so it
is worth checking that conclusions are stable across methods and values
of `delta`.

For count data, a `delta` near 0.65 divided by a typical row's total
count places zeros just below one observed count (Martin-Fernandez et
al. 2003); much smaller values inflate log-ratio variance and lower
heritability estimates. The squeeze places zeros at `1 / (D N)` whatever
the counts, so in large data sets it behaves like a very small `delta`.
Zeros in estimated proportions, such as those from cell-type
deconvolution, reflect estimation error rather than a missing count, so
that rule of thumb does not carry over; check a grid of `delta` instead.

## Near-zeros and `below_delta`

Estimated proportions often have no exact zeros but many values far
below anything the method can resolve: BayesPrism, for example, returns
values near `1e-6` for cell types it finds absent. Literal replacement
leaves these alone, so they become extreme log-ratios that can dominate
a scan or a heritability estimate. With `below_delta = TRUE`, every
value below `delta` (after each row is closed to sum to 1) is treated as
a zero and set to `delta`, and the other parts are rescaled, keeping
their ratios, so the row sums to 1. `delta` acts as a detection limit.
In deconvolved cell-type proportions this choice can move a QTL peak a
long way (in one mouse liver data set, from `-log10 p` near 4 to above
7) while other loci do not move. Use it when a method's output has a
floor of tiny values, choose `delta` near the smallest proportion you
believe, and report results under both settings, keeping loci that hold
under both apart from those that do not.

Multiplicative replacement works one row at a time, so it gives the same
result whether data are subset before or after. The squeeze does not:
apply it once, to the full data set, before any subsetting.

Two warnings point at choices worth revisiting. A part that is zero in
every row becomes the same value everywhere, so log-ratios against it
only measure the other part; it is usually better dropped. And a `delta`
above the smallest observed value in a row puts a zero above an
observation.

## References

Martin-Fernandez JA, Barcelo-Vidal C, Pawlowsky-Glahn V (2003). Dealing
with zeros and missing values in compositional data sets using
nonparametric imputation. Mathematical Geology 35:253-278.
[doi:10.1023/A:1023866030544](https://doi.org/10.1023/A%3A1023866030544)

Smithson M, Verkuilen J (2006). A better lemon squeezer?
Maximum-likelihood regression with beta-distributed dependent variables.
Psychological Methods 11:54-71.
[doi:10.1037/1082-989X.11.1.54](https://doi.org/10.1037/1082-989X.11.1.54)

## See also

[`vignette("compcore")`](https://alexisgarretson.com/compcore/articles/compcore.md).

Other composition tools:
[`check_composition()`](https://alexisgarretson.com/compcore/reference/check_composition.md),
[`closure()`](https://alexisgarretson.com/compcore/reference/closure.md),
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md),
[`comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.md),
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md),
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md),
[`fixed_effect_cov()`](https://alexisgarretson.com/compcore/reference/fixed_effect_cov.md),
[`ilr_jacobian()`](https://alexisgarretson.com/compcore/reference/ilr_jacobian.md),
[`pair_index()`](https://alexisgarretson.com/compcore/reference/pair_index.md),
[`variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.md)

## Examples

``` r
Y <- rbind(c(0.6, 0.4, 0), c(0.2, 0.3, 0.5))
comp_replace_zeros(Y, delta = 1e-3)
#> Replacing 1 zeros in 1 rows (p3: 1).
#>          p1     p2    p3
#> [1,] 0.5994 0.3996 0.001
#> [2,] 0.2000 0.3000 0.500
comp_replace_zeros(Y, method = "squeeze")
#> Replacing 1 zeros in 1 rows (p3: 1).
#>             p1        p2        p3
#> [1,] 0.4666667 0.3666667 0.1666667
#> [2,] 0.2666667 0.3166667 0.4166667
# deconvolution output with a floor of tiny values
Y2 <- rbind(c(0.6, 0.399999, 1e-6), c(0.2, 0.3, 0.5))
comp_replace_zeros(Y2, delta = 1e-3, below_delta = TRUE)
#> Replacing 1 values below `delta` in 1 rows (p3: 1).
#>             p1        p2    p3
#> [1,] 0.5994006 0.3995994 0.001
#> [2,] 0.2000000 0.3000000 0.500
```
