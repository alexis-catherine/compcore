# Heritability and genetic correlation of log-ratios

`logratio_summaries()` gives the heritability of each log-ratio in
`weights` (from
[`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.md))
and the genetic correlation of each pair. These do not depend on the
basis. `coord_summaries()` does the same for the ilr coordinates
themselves, labelled by the contrast each represents; those depend on
the basis, so use a basis from
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md)
chosen for its meaning.

## Usage

``` r
logratio_summaries(VA, VP, basis, weights, skip_h2 = NULL)

coord_summaries(VA, VP, basis)

contrast_summaries(VA, VP, W, labels, what, skip_h2 = NULL)
```

## Arguments

- VA, VP:

  Additive genetic and phenotypic covariance matrices on the ilr scale.

- basis:

  The basis they are expressed in.

- weights:

  Clr weights from
  [`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.md),
  one column per log-ratio.

- skip_h2:

  Names of heritability rows to leave out, for example ones already
  reported elsewhere.

- W:

  Weights of log-contrasts on the ilr coordinates, one column each.

- labels:

  Labels for the columns of `W`.

- what:

  Word used in the row names, such as `"logratio"`.

## Value

A named numeric vector.

## Details

Row names follow `h2_logratio[a/b]` and `rG_logratio[a/b ~ c/d]` (or
`h2_coord[...]`, `rG_coord[...]`).

These are experimental: their names and arguments may change.

## See also

Other log-ratio summaries:
[`comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.md),
[`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.md)

## Examples

``` r
B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
VA <- matrix(c(0.4, 0.1, 0.1, 0.3), 2)
VP <- VA + diag(0.5, 2)
W <- parse_logratios(c("a/b", "a+b/c"), rownames(B))
logratio_summaries(VA, VP, B, W)
#>         h2_logratio[a/b]       h2_logratio[a+b/c] rG_logratio[a/b ~ a+b/c] 
#>                0.3658021                0.4515154                0.2708026 
```
