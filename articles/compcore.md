# Get started

compcore holds the pieces that compQG (animal models) and qtl2comp (QTL
scans) share: transforms between proportions and isometric log-ratio
(ilr) coordinates, zero replacement, and summaries of ilr-scale
covariance matrices. Keeping them in one small package means both
analyses represent a composition the same way.
[`vignette("compositional-primer")`](https://alexisgarretson.com/compcore/articles/compositional-primer.md)
explains why compositions are analysed on log-ratios and how to choose a
zero replacement.

``` r

library(compcore)
```

## Proportions to ilr coordinates

A composition has `D` parts that sum to one in each individual. Here are
four cell types in six samples, one of them with a zero.

``` r

Y <- rbind(
  c(0.55, 0.25, 0.15, 0.05),
  c(0.60, 0.20, 0.12, 0.08),
  c(0.48, 0.30, 0.20, 0.02),
  c(0.52, 0.28, 0.20, 0.00),
  c(0.58, 0.22, 0.14, 0.06),
  c(0.50, 0.26, 0.18, 0.06))
colnames(Y) <- c("CM", "Fib", "Endo", "Immune")
```

Log-ratios are undefined at zero, so
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md)
refuses it and says how to fix it.

``` r

comp_ilr(Y)
#> Error:
#> ! `Y` contains 1 zero(s): Immune (1). Replace them, for example with
#>   Y <- comp_replace_zeros(Y, delta = 1e-3)
```

Multiplicative replacement (Martin-Fernandez et al. 2003) sets each zero
to `delta` and shrinks the other parts of that row, so the ratios among
them are kept and rows without zeros are untouched. It works one row at
a time, so subsetting the data before or after gives the same result.
The alternative, `method = "squeeze"`, depends on the number of rows and
should be applied once to the full data. For counts, a `delta` near 0.65
divided by a typical row total places zeros just below one observed
count; see section 7 of
[`vignette("compositional-primer")`](https://alexisgarretson.com/compcore/articles/compositional-primer.md).
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md)
warns when `delta` is larger than an observed value in the same row,
since the replaced zero would then outrank a part that was seen, and
when a part is zero in every row, since log-ratios against it carry no
information about that part.

``` r

Y <- comp_replace_zeros(Y, delta = 1e-3)
#> Replacing 1 zeros in 1 rows (Immune: 1).
Y[4, ]
#>      CM     Fib    Endo  Immune 
#> 0.51948 0.27972 0.19980 0.00100
```

The default basis is the pivot basis: coordinate `j` contrasts part `j`
with the parts after it.

``` r

Z <- comp_ilr(Y)
round(Z, 3)
#>         z1    z2    z3
#> [1,] 1.295 0.866 0.777
#> [2,] 1.363 0.583 0.287
#> [3,] 1.306 1.271 1.628
#> [4,] 2.260 2.437 3.746
#> [5,] 1.345 0.715 0.599
#> [6,] 1.096 0.749 0.777
#> attr(,"basis")
#>                z1         z2         z3
#> CM      0.8660254  0.0000000  0.0000000
#> Fib    -0.2886751  0.8164966  0.0000000
#> Endo   -0.2886751 -0.4082483  0.7071068
#> Immune -0.2886751 -0.4082483 -0.7071068
#> attr(,"basis")attr(,"contrasts")
#> [1] "CM / Fib+Endo+Immune" "Fib / Endo+Immune"    "Endo / Immune"
attr(attr(Z, "basis"), "contrasts")
#> [1] "CM / Fib+Endo+Immune" "Fib / Endo+Immune"    "Endo / Immune"
```

Before fitting a model to the coordinates,
[`check_logratio_variance()`](https://alexisgarretson.com/compcore/reference/check_composition.md)
stops when every row has the same composition or two parts are in a
fixed ratio, since some log-ratio then has no variance to model. It
returns silently when the data are fine.

``` r

check_logratio_variance(Y)
```

For coordinates with a meaning of their own, build balances from a
sequential binary partition. Each column splits one group of parts into
two.

``` r

partition <- cbind(
  cm_vs_rest  = c(CM = 1, Fib = -1, Endo = -1, Immune = -1),
  stromal_vs_immune = c(0, 1, 1, -1),
  fib_vs_endo = c(0, 1, -1, 0))
rownames(partition) <- colnames(Y)
B <- comp_sbp_basis(partition)
attr(B, "contrasts")
#> [1] "CM / Fib+Endo+Immune" "Fib+Endo / Immune"    "Fib / Endo"
Zb <- comp_ilr(Y, B)
all.equal(comp_ilr_inv(Zb), Y, check.attributes = FALSE)
#> [1] TRUE
```

## What depends on the basis

Two orthonormal bases differ by a rotation, so any covariance matrix
transforms as `Q' V Q`. The heritability of one ilr coordinate changes
with the basis. The variation matrix, every log-ratio summary and every
proportion-scale summary do not.

``` r

VA <- diag(c(0.4, 0.2, 0.1))
VP <- VA + diag(3)
round(variation_matrix(VA, B) / variation_matrix(VP, B), 3)
#>           CM   Fib  Endo Immune
#> CM       NaN 0.236 0.236  0.250
#> Fib    0.236   NaN 0.091  0.149
#> Endo   0.236 0.091   NaN  0.149
#> Immune 0.250 0.149 0.149    NaN
W <- parse_logratios(c("CM/Immune", "Fib+Endo/Immune"), colnames(Y))
round(logratio_summaries(VA, VP, B, W), 3)
#>                   h2_logratio[CM/Immune] 
#>                                    0.250 
#>             h2_logratio[Fib+Endo/Immune] 
#>                                    0.167 
#> rG_logratio[CM/Immune ~ Fib+Endo/Immune] 
#>                                    0.447
```

## Back on the proportion scale

[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
maps ilr-scale covariance matrices to the proportions, for comparison
with work done on percentages. The exact method integrates over the
phenotypic distribution by Monte Carlo; the delta method uses the
Jacobian at the centre and overstates heritability of rare parts.

``` r

mu <- colMeans(Zb)
VA <- diag(0.3, 3)
VR <- diag(0.7, 3)
exact <- comp_to_proportion(mu, VA, VR, B, "exact", n_mc = 2e4, seed = 1)
delta <- comp_to_proportion(mu, VA, VR, B, "delta")
round(rbind(exact = exact$h2, delta = delta$h2), 3)
#>          CM   Fib  Endo Immune
#> exact 0.278 0.264 0.251  0.178
#> delta 0.300 0.300 0.300  0.300
```

`VA` and `VR` must be finite, symmetric and positive semi-definite, as
fitted covariance matrices are; anything else is an error, because it
would give heritabilities outside 0 to 1. A part with no phenotypic
variance gets an `NA` heritability, with a warning, and so do its
genetic correlations.

Proportion-scale genetic correlations are pulled negative by closure, so
report log-ratio correlations as the main result.
