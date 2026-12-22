# Named log-ratios as clr weights

Parses log-ratios written as `"num/den"` or `"a+b/c"` into a matrix of
clr weights. A `+` takes a geometric mean, so `"a+b/c"` is
`log(g(a, b) / c)`: weight `1/r` on each of the `r` numerator parts and
`-1/s` on each of the `s` denominator parts.

## Usage

``` r
parse_logratios(logratios, parts)
```

## Arguments

- logratios:

  Character vector such as `c("fat/water", "fat+prot/lcts")`. Spaces
  around part names are ignored. Part names may themselves contain
  spaces, `+` or `/`, as in `"CD4+ + CD8+ / B cell"`.

- parts:

  Part names.

## Value

A `D x m` matrix with rows named after `parts` and columns after the
log-ratios; each column sums to zero.

## Details

A log-contrast `c' clr(y)` equals `(B' c)' z` for ilr coordinates `z` in
basis `B`, so `crossprod(basis, W)` gives weights on the coordinates.

This is experimental: its name and arguments may change.

## See also

Other log-ratio summaries:
[`comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.md),
[`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md)

## Examples

``` r
parse_logratios(c("fat/water", "fat+prot / lcts"),
                     c("fat", "prot", "lcts", "water"))
#>       fat/water fat+prot/lcts
#> fat           1           0.5
#> prot          0           0.5
#> lcts          0          -1.0
#> water        -1           0.0
```
