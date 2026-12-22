# Summaries of a genetic and residual covariance of a composition

The usual basis-free summaries of ilr-scale genetic (`VA`) and residual
(`VR`) covariance matrices, such as those from a multivariate mixed
model of the ilr coordinates:

## Usage

``` r
comp_vc_summary(
  VA,
  VR,
  basis,
  mu = NULL,
  method = c("exact", "delta"),
  n_mc = 1e+05,
  seed = NULL,
  gmax_ref = NULL
)
```

## Arguments

- VA, VR:

  Genetic and residual covariance matrices on the ilr scale, in `basis`.
  Add any other random-effect variances to `VR`.

- basis:

  The basis they are expressed in; its row names name the parts.

- mu:

  Optional mean on the ilr scale (a vector, or a matrix with one row per
  individual) for the proportion-scale summaries.

- method, n_mc, seed:

  Passed to
  [`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
  when `mu` is given.

- gmax_ref:

  Optional clr loadings; `gmax` is signed to agree with them, to compare
  directions across fits.

## Value

A named numeric vector.

## Details

- `h2_trace`: the trace heritability, `tr(VA) / tr(VA + VR)`. The trace
  of an ilr-scale covariance matrix is the sum of the clr variances, the
  total (Aitchison) variance of the composition, so `h2_trace` is the
  share of that total that is genetic. It is one number for the whole
  composition rather than the heritability of any one log-ratio, and it
  always lies between `h2_min` and `h2_max`. Every orthonormal basis
  gives the same value. (compQG's "total heritability" is a different
  quantity, direct plus maternal genetic variance.)

- `h2_min`, `h2_max`: the range of heritability over all log-contrasts,
  the eigenvalues of `VP^-1 VA` with `VP = VA + VR`.

- `gmax_share` and `gmax[part]`: the share of `tr(VA)` on g_max, the
  leading genetic direction, and g_max as clr loadings, signed so that
  the largest loading is positive (or to agree with `gmax_ref`).

- `h2_logratio[a/b]` and `rG_logratio[a/b ~ c/d]`: heritability of every
  pairwise log-ratio and the genetic correlations among them, from
  [`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md).

- With `mu`, `h2_prop[part]` and `rG_prop[a/b]`: heritability and
  genetic correlation of the proportions themselves, from
  [`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md).
  Negative `rG_prop` are partly forced by closure; the log-ratio
  summaries are free of that.

The names follow those of compQG, so tables from the two line up.

## Scale of `VA`

A heritability needs `VA` on the scale of the genetic variance among the
individuals measured. Mixed models parameterise it per unit of a
relationship matrix `A`, so the genetic variance in the sample is `VA`
times the mean of `diag(A)` minus the mean of the off-diagonal of `A`.
With a pedigree the second mean is often near zero, but with a
marker-based kinship it can be large. For example, qtl2comp's
`est_comp_vc()` uses `A = 2K` with qtl2's kinship `K`, as
`qtl2::est_herit()` does, and its
[`summary()`](https://rdrr.io/r/base/summary.html) method applies this
factor: about 1 in BXD strains, 1.75 in the CC, 0.9 in the DO and 0.4 to
0.5 in an F2.

These summaries are experimental: their names and arguments may change.

## See also

Other log-ratio summaries:
[`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.md),
[`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.md)

## Examples

``` r
B <- comp_ilr_basis(3, parts = c("a", "b", "c"))
VA <- matrix(c(0.4, 0.1, 0.1, 0.3), 2)
VR <- diag(0.5, 2)
comp_vc_summary(VA, VR, B)
#>               h2_trace                 h2_min                 h2_max 
#>              0.4117647              0.3226737              0.4801432 
#>             gmax_share                gmax[a]                gmax[b] 
#>              0.6597191             -0.6945535             -0.0244713 
#>                gmax[c]       h2_logratio[a/b]       h2_logratio[a/c] 
#>              0.7190248              0.3658021              0.4800347 
#>       h2_logratio[b/c] rG_logratio[a/b ~ a/c] rG_logratio[a/b ~ b/c] 
#>              0.3750000              0.6166698             -0.2155339 
#> rG_logratio[a/c ~ b/c] 
#>              0.6358061 
# with the proportion scale
mu <- as.numeric(comp_ilr(rbind(c(0.6, 0.3, 0.1)), B))
comp_vc_summary(VA, VR, B, mu = mu, n_mc = 1e4, seed = 1)
#>               h2_trace                 h2_min                 h2_max 
#>              0.4117647              0.3226737              0.4801432 
#>             gmax_share                gmax[a]                gmax[b] 
#>              0.6597191             -0.6945535             -0.0244713 
#>                gmax[c]       h2_logratio[a/b]       h2_logratio[a/c] 
#>              0.7190248              0.3658021              0.4800347 
#>       h2_logratio[b/c] rG_logratio[a/b ~ a/c] rG_logratio[a/b ~ b/c] 
#>              0.3750000              0.6166698             -0.2155339 
#> rG_logratio[a/c ~ b/c]             h2_prop[a]             h2_prop[b] 
#>              0.6358061              0.3828911              0.3107357 
#>             h2_prop[c]           rG_prop[a/b]           rG_prop[a/c] 
#>              0.3574651             -0.8392302             -0.6191587 
#>           rG_prop[b/c] 
#>              0.0926077 
```
